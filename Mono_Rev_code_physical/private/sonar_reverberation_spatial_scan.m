function [chosen,converged,gate_err_db,time_err_db]=sonar_reverberation_spatial_scan( ...
        base_stem,rev_bty,scat_ext,rev_ssp,rev_env_depth,ship,opt,tx,rx,bearing,t,gate_times_unique,c_min,noise_floor_rel_db,calculate_radial)
% 功能  按脉宽和坡折生成混响环带，并对相邻两级径向积分做空间收敛比较。
% 输入  地形、声速和收发配置沿用径向求解接口，scat_ext 为散射半径（km），
%       gate_times_unique 为脉宽门起始时刻（s），noise_floor_rel_db 为比较用单位源噪声底。
% 输出  细化后的径向结果、收敛状态，以及目标脉宽门和时序的最大局部声级差（dB）。
% 逻辑  透过 calculate_radial 回调调用各自的径向内核，细分环带直至达到误差容差或预算。
    depths_m=[ship.depth_m,ship.receive_depth_m];
    clearance_km=min([depths_m,rev_bty(1,2)-depths_m])/1000;
    integration_span=opt.PulseDurationS;
    if isempty(gate_times_unique), integration_span=min(integration_span,opt.ReverberationTimeStepS); end
    [ranges_km,edges_km,grid_info]=sonar_reverberation_range_grid( ...
        rev_bty,scat_ext,opt.ReverberationRangeStepKm,integration_span,c_min, ...
        opt.ReverberationAdaptiveRangeGrid,[],clearance_km,opt.ReverberationBottomRoughness);
    % A narrow first arrival can lie entirely inside the first midpoint cell.
    % Align the direct-pair onset support independently of both midpoint grids.
    % Only two boundaries per interface are needed (O(1), also for long runs).
    is_flat_geometry=all(abs(rev_bty(:,2)-rev_bty(1,2))<=32*eps(rev_bty(1,2))) && ...
        all(abs(rev_ssp(2,:)-rev_ssp(2,1))<=32*eps(rev_ssp(2,1)));
    if opt.ReverberationAdaptiveRangeGrid && is_flat_geometry
        extra=first_arrival_edges(depths_m,rev_bty(1,2),rev_ssp(2,1),t(end),opt.ReverberationTimeStepS,scat_ext);
        candidate=unique([edges_km(:);extra(:)]).';
        candidate=candidate([true,diff(candidate)>128*eps(max(1,scat_ext))]);
        candidate(1)=0; candidate(end)=scat_ext;
        if numel(candidate)-1<=25000
            edges_km=candidate;
            ranges_km=(edges_km(1:end-1)+edges_km(2:end))/2;
        else
            grid_info.budget_limited=true;
        end
        grid_info.first_arrival_edges_km=extra;
        grid_info.cell_count=numel(ranges_km);
        grid_info.actual_max_width_km=max(diff(edges_km));
    end
    if isfield(opt,'ReverberationMode') && strcmp(opt.ReverberationMode,'balanced')
        if 2*numel(ranges_km)>25000
            error('mono:BalancedGridLimit','平衡计算二分后超过 25000 个距离环，请缩短计算范围或时窗。');
        end
        edges_km=bisect_edges(edges_km);
        ranges_km=0.5*(edges_km(1:end-1)+edges_km(2:end));
    end
    rev_opt=opt;
    rev_opt.ReverberationRangeEdgesKm=edges_km;
    rev_opt.ReverberationScatteringExtentKm=scat_ext;
    rev_opt.ReverberationTargetGateTimesS=gate_times_unique;

    if ~opt.ReverberationAdaptiveRangeGrid || opt.ReverberationMaxSpatialRefinements==0
        chosen=calculate_radial(base_stem,rev_bty,ranges_km,rev_ssp,rev_env_depth,ship,rev_opt,tx,rx,bearing,t);
        grid_info.final_cell_count=numel(ranges_km);
        grid_info.final_max_width_km=max(diff(edges_km));
        chosen.spatial_grid_info=grid_info;
        chosen.spatial_convergence=convergence_state(false,false,NaN,NaN,NaN(1,3),opt,gate_times_unique);
        converged=false; gate_err_db=NaN; time_err_db=NaN;
        return;
    end

    tol_db=opt.ReverberationBoundaryToleranceDb;
    prev=calculate_radial([base_stem '_s0'],rev_bty,ranges_km,rev_ssp,rev_env_depth,ship,rev_opt,tx,rx,bearing,t);
    prev_edges=edges_km;
    all_ray_files=prev.ray_files;
    converged=false;
    gate_err_db=NaN;
    time_err_db=NaN;
    chosen=prev;
    is_flat=strcmp(prev.path_quality.method,'flat_image_paths');
    component_err=NaN(1,3);
    compared=false;
    max_cells_budget=25000;

    for slevel=1:opt.ReverberationMaxSpatialRefinements
        if 2*(numel(prev_edges)-1)>max_cells_budget
            break;
        end
        next_edges=bisect_edges(prev_edges);
        next_ranges=0.5*(next_edges(1:end-1)+next_edges(2:end));
        next_opt=rev_opt;
        next_opt.ReverberationRangeEdgesKm=next_edges;
        curr=calculate_radial(sprintf('%s_s%d',base_stem,slevel),rev_bty,next_ranges, ...
            rev_ssp,rev_env_depth,ship,next_opt,tx,rx,bearing,t);
        if isfield(curr,'peak_batch_bytes')
            curr.peak_batch_bytes=max(curr.peak_batch_bytes,prev.peak_batch_bytes);
        end
        all_ray_files=[all_ray_files,curr.ray_files]; %#ok<AGROW>

        [gate_err_db,time_err_db,component_err]=radial_spatial_diff_db(prev,curr,t,opt,noise_floor_rel_db,gate_times_unique);
        compared=true;
        chosen=curr;
        prev=curr;
        prev_edges=next_edges;
        time_pass=time_err_db<=max(0.25,2*tol_db);
        gate_pass=isempty(gate_times_unique) || gate_err_db<=tol_db;
        if isempty(gate_times_unique) || is_flat
            converged=time_pass && gate_pass;
        else
            converged=gate_pass;
        end
        converged=converged && ~grid_info.budget_limited;
        % Two empty quadratures are not independent evidence of absence.
        % In a variable environment use the fastest-speed geometric lower
        % bound; a possible but unseen return must remain unverified.
        empty_unverified=empty_possible_components(curr,rev_bty,depths_m,max(rev_ssp(2,:)),t(end),opt);
        converged=converged && ~any(empty_unverified);
        if converged, break; end
    end

    chosen.ray_files=all_ray_files;
    chosen.spatial_grid_info=grid_info;
    chosen.spatial_grid_info.final_cell_count=numel(chosen.range_km);
    chosen.spatial_grid_info.final_max_width_km=max(diff(prev_edges));
    chosen.spatial_convergence=convergence_state(compared,converged,gate_err_db,time_err_db,component_err,opt,gate_times_unique);
    if isempty(gate_times_unique)
        chosen.spatial_convergence.criterion='surface_bottom_total_time_bins';
    elseif is_flat
        chosen.spatial_convergence.criterion='target_gates_and_time_bins';
    else
        chosen.spatial_convergence.criterion='target_gates';
    end
    chosen.spatial_convergence.resolution_budget_limited=grid_info.budget_limited;
    chosen.spatial_convergence.empty_support_unverified=empty_possible_components( ...
        chosen,rev_bty,depths_m,max(rev_ssp(2,:)),t(end),opt);
    if any(chosen.spatial_convergence.empty_support_unverified)
        names={'surface_time','bottom_time'};
        for k=find(chosen.spatial_convergence.empty_support_unverified)
            chosen.spatial_convergence.([names{k} '_converged'])=false;
        end
        chosen.spatial_convergence.gate_converged=false;
        chosen.spatial_convergence.total_time_converged=false;
    end
    if grid_info.budget_limited
        for name={'gate','surface_time','bottom_time','total_time'}
            chosen.spatial_convergence.([name{1} '_converged'])=false;
        end
    end

end

function edges=first_arrival_edges(depths,H,c,T,dt,extent)
    edges=[];
    for boundary=[0 H]
        h=abs(boundary-depths);
        onset=sum(h)/c;
        first=(floor(onset/dt)+1)*dt;
        for target=unique([min(T,first),T])
            if target<=onset, continue; end
            length=c*target;
            % Solve hypot(r,h1)+hypot(r,h2)=c*t without subtraction
            % of nearly equal squared lengths at onset.
            r=sqrt((length-sum(h))*(length+sum(h))* ...
                (length-abs(diff(h)))*(length+abs(diff(h))))/(2*length)/1000;
            if r>0 && r<extent, edges(end+1)=r; end %#ok<AGROW>
        end
    end
end

function unresolved=empty_possible_components(rad,bty,depths,cmax,T,opt)
    enabled=[isfinite(opt.ReverberationSurfaceMuDb), ...
        isfinite(opt.ReverberationBottomMuDb) || opt.ReverberationBottomRoughness>0];
    empty=[all(rad.surface_relative_db==-Inf),all(rad.bottom_relative_db==-Inf)];
    unresolved=false(1,2);
    if ~any(enabled & empty), return; end
    % Sum each leg's independent minimum distance to a terrain segment.
    % This is a lower bound even for unequal depths (their minima need not
    % coincide), so it cannot certify an actually reachable zero as absent.
    lower=[sum(depths),Inf];
    if enabled(2) && empty(2)
        p=bty(1:end-1,:); p(:,1)=1000*p(:,1);
        direction=diff(bty); direction(:,1)=1000*direction(:,1);
        leg=zeros(size(p,1),2);
        for k=1:2
            delta=[-p(:,1),depths(k)-p(:,2)];
            f=max(0,min(1,sum(delta.*direction,2)./sum(direction.^2,2)));
            nearest=p+f.*direction;
            leg(:,k)=hypot(nearest(:,1),nearest(:,2)-depths(k));
        end
        lower(2)=min(sum(leg,2));
    end
    unresolved=enabled & empty & lower/cmax<T-32*eps(T);
end

function [gate_err_db,time_err_db,component_err]=radial_spatial_diff_db(a,b,t,opt,noise_floor_rel_db,gate_times_unique)
    dt=opt.ReverberationTimeStepS;

    ga=radial_total_gate_db(a,dt,opt.PulseDurationS,gate_times_unique);
    gb=radial_total_gate_db(b,dt,opt.PulseDurationS,gate_times_unique);
    if isempty(gate_times_unique), gate_err_db=NaN;
    else, gate_err_db=local_db_error(ga,gb,noise_floor_rel_db); end

    ta=sum_levels_db([a.surface_relative_db;a.bottom_relative_db],1);
    tb=sum_levels_db([b.surface_relative_db;b.bottom_relative_db],1);
    % 对非空时序比较有意义时格的局地 dB 差异。
    % Report components separately, even when one is hidden by the other.
    component_err=[local_db_error(a.surface_relative_db,b.surface_relative_db,noise_floor_rel_db), ...
        local_db_error(a.bottom_relative_db,b.bottom_relative_db,noise_floor_rel_db), ...
        local_db_error(ta,tb,noise_floor_rel_db)];
    time_err_db=max(component_err);
    if isempty(t), time_err_db=0; end
end

function g_db=radial_total_gate_db(rad,dt,pulse_s,gate_times_unique)
    if isfield(rad,'surface_target_gate_relative_power') && isfield(rad,'bottom_target_gate_relative_power')
        p=max(0,double(rad.surface_target_gate_relative_power(:)))+ ...
          max(0,double(rad.bottom_target_gate_relative_power(:)));
        g_db=10*log10(p);
        return;
    end
    tot=sum_levels_db([rad.surface_relative_db;rad.bottom_relative_db],1);
    peak=max(tot);
    if ~isfinite(peak)
        g_db=-Inf(numel(gate_times_unique),1);
        return;
    end
    [avg_scaled,in_win]=sonar_reverberation_gate_average(10.^((tot-peak)/10),dt,gate_times_unique,pulse_s);
    g_db=peak+10*log10(avg_scaled(:));
    g_db(~in_win)=NaN;
end

function err=local_db_error(a,b,noise_floor_rel_db)
    a=double(a(:)); b=double(b(:));
    valid=~isnan(a) & ~isnan(b);
    if any(isnan(a)~=isnan(b)), err=Inf; return; end
    a=a(valid); b=b(valid);
    peak=max([a(isfinite(a));b(isfinite(b));-Inf]);
    if ~isfinite(peak), err=0; return; end
    % 有物理单位的绝对功率底限：取接收等效噪声底以下 30 dB 与曲线峰值以下 60 dB 之较高者。
    if isfinite(noise_floor_rel_db)
        floor_db=max(peak-60,noise_floor_rel_db);
    else
        floor_db=peak-60;
    end
    la=sum_levels_db([a,repmat(floor_db,size(a))],2);
    lb=sum_levels_db([b,repmat(floor_db,size(b))],2);
    err=max(abs(la-lb));
end

function refined=bisect_edges(edges)
    refined=zeros(1,2*numel(edges)-1);
    refined(1:2:end)=edges;
    refined(2:2:end)=0.5*(edges(1:end-1)+edges(2:end));
end

function state=convergence_state(checked,passed,gate_err,time_err,component_err,opt,gates)
    time_tol=max(0.25,2*opt.ReverberationBoundaryToleranceDb);
    state=struct('criterion','unchecked','resolution_budget_limited',false,'checked',checked,'converged',passed, ...
        'tolerance_db',opt.ReverberationBoundaryToleranceDb,'time_tolerance_db',time_tol, ...
        'gate_checked',checked && ~isempty(gates), ...
        'gate_converged',checked && ~isempty(gates) && gate_err<=opt.ReverberationBoundaryToleranceDb, ...
        'gate_error_db',gate_err,'time_error_db',time_err, ...
        'surface_time_error_db',component_err(1),'bottom_time_error_db',component_err(2), ...
        'total_time_error_db',component_err(3), ...
        'surface_time_converged',checked && component_err(1)<=time_tol, ...
        'bottom_time_converged',checked && component_err(2)<=time_tol, ...
        'total_time_converged',checked && component_err(3)<=time_tol);
end
