function radial=fun_computation_RL_TimeAngle_ForMon2(base,bty,range_km,ssp,env_depth,ship,opt,tx,rx,bearing,time_s,reference)
%FUN_COMPUTATION_RL_TIMEANGLE_FORMON2 对真实边界的独立传播路径计算混响（与权威 src/reverberation/sonar_reverberation_radial.m 保持算法同步）。
    ranges=range_km(:).';
    n=numel(ranges);
    if nargin>=12 && bty(1,1)>0
        bty=[0,bty(1,2);bty];
    end
    h=interp1(bty(:,1),bty(:,2),ranges,'linear');
    assert(all(isfinite(h)&h>0),'sonar:ReverberationWater','散射点须位于连续水域。');
    surface_depth=zeros(size(h));
    bottom_depth=h;

    edges_km=option_value(opt,'ReverberationRangeEdgesKm',[]);
    scatter_extent_km=option_value(opt,'ReverberationScatteringExtentKm',[]);
    if ~isempty(edges_km)
        edges_km=double(edges_km(:).');
        assert(numel(edges_km)==n+1 && all(isfinite(edges_km)) && edges_km(1)>=0 && ...
            all(diff(edges_km)>0) && edges_km(end)<=bty(end,1)+1e-12, ...
            'sonar:ReverberationRangeEdges','环带边界须递增且位于追踪地形域内。');
        edges=edges_km*1000;
    elseif ~isempty(scatter_extent_km)
        scatter_extent_km=double(scatter_extent_km);
        assert(isscalar(scatter_extent_km) && isfinite(scatter_extent_km) && ...
            scatter_extent_km>=ranges(end)-1e-12 && scatter_extent_km<=bty(end,1)+1e-12, ...
            'sonar:ReverberationExtent','散射域上限须覆盖全部散射单元且不超过地形域。');
        edges=[0,(ranges(1:end-1)+ranges(2:end))/2,scatter_extent_km]*1000;
    else
        edges=[0,(ranges(1:end-1)+ranges(2:end))/2,bty(end,1)]*1000;
    end

    segment_start=1000*bty(1:end-1,1);
    segment_end=1000*bty(2:end,1);
    gradient=diff(bty(:,2))./(segment_end-segment_start);
    angle=atand(gradient);
    slope=interp1(bty(:,1),[angle;angle(end)],ranges,'previous');
    factor=hypot(1,gradient);
    surface_area=pi*diff(edges.^2);
    bottom_area=zeros(size(ranges));
    for k=1:n
        left=max(edges(k),segment_start);
        right=min(edges(k+1),segment_end);
        bottom_area(k)=pi*sum(max(0,(right-left).*(right+left)).*factor);
    end
    area=[surface_area;bottom_area];
    bottom_speed=interp1(ssp(1,:),ssp(2,:),h,'linear');

    target_gates=option_value(opt,'ReverberationTargetGateTimesS',zeros(0,1));
    map_average=option_value(opt,'ReverberationMapAverage',[]);
    target_gates=double(target_gates(:).');
    has_target_gates=~isempty(target_gates);
    if has_target_gates
        [tg_unique,~,tg_inv]=unique(double(target_gates(:).'));
    else
        tg_unique=zeros(1,0);
        tg_inv=zeros(1,0);
    end

    radial=struct('range_km',ranges,'range_edges_km',edges/1000,'bottom_depth_m',h, ...
        'surface_receiver_depth_m',surface_depth,'bottom_receiver_depth_m',bottom_depth, ...
        'surface_cell_area_m2',surface_area,'bottom_cell_area_m2',bottom_area, ...
        'cell_area_reference','full_ring','cell_area_units','m2', ...
        'arrivals_files',{{}},'ray_files',{{}},'task_owned_ray_files',{{}}, ...
        'ray_files_cleaned',false);

    peak_batch_bytes=0;
    roughness=option_value(opt,'ReverberationBottomRoughness',0.2);
    receive_depth=option_value(ship,'receive_depth_m',ship.depth_m);
    if isempty(receive_depth), receive_depth=ship.depth_m; end
    enabled=[opt.ReverberationSurfaceMuDb>-Inf, ...
        opt.ReverberationBottomMuDb>-Inf || roughness>0];

    if nargin>=12
        % 合成测试直接提供真实边界上的路径，不调用传播求解器。
        bottom=reference.bottom;
        roughness=reference.roughness;
        enabled=[opt.ReverberationSurfaceMuDb>-Inf, ...
            opt.ReverberationBottomMuDb>-Inf || roughness>0];
        [rd,~,mapped]=unique([surface_depth(:);bottom_depth(:)]);
        [tx_paths,rx_paths,files]=reference.load_arrivals(rd);
        indices=reshape(mapped,n,2);
        counts=arrival_counts(tx_paths,indices);
        receive_counts=arrival_counts(rx_paths,indices);
        [power,cell_integral,gate_power,map_power]=combine(tx_paths,rx_paths,indices);
        supports=compute_support_masks(tx_paths,rx_paths,indices,cell_integral,enabled,time_s(end));
        radial.arrivals_files=files;
        radial.path_quality=struct('method','injected_boundary_paths','accepted',true, ...
            'model_revision','physical_boundary_paths_v2', ...
            'paired_support',supports.paired,'geometric_support',supports.geometric, ...
            'pairable_support',supports.pairable,'window_overlap_support',supports.window_overlap, ...
            'nonzero_power_support',supports.nonzero_power);
    else
        settings=opt;
        settings.BeamMinAngleDeg=option_value(opt,'BeamMinAngleDeg',-89.9);
        settings.BeamMaxAngleDeg=option_value(opt,'BeamMaxAngleDeg',89.9);
        settings.BeamRayCount=option_value(opt,'BeamRayCount',option_value(opt,'ReverberationBeamRayCount',721));
        settings.RayStepM=option_value(opt,'RayStepM',option_value(opt,'ReverberationRayStepM',0));
        settings.BoundaryRelativeTolerance=option_value(opt,'BoundaryRelativeTolerance', ...
            option_value(opt,'ReverberationBoundaryRelativeTolerance',0.10));
        settings.ReverberationBoundaryToleranceDb=option_value(opt,'ReverberationBoundaryToleranceDb',0.1);
        settings.BoundaryMaxRefinements=option_value(opt,'BoundaryMaxRefinements', ...
            option_value(opt,'ReverberationBoundaryMaxRefinements',2));
        settings.BoundaryMaxTravelTimeS=time_s(end);
        full_fan_default=(settings.BeamMinAngleDeg<=-89 && settings.BeamMaxAngleDeg>=89);
        settings.AutoExtendNearVertical=option_value(opt,'AutoExtendNearVertical',full_fan_default);
        [bottom,beam]=sonar_bellhop_settings(env_depth,settings);
        indices=repmat(1:2,n,1);
        flat_depth=bty(1,2);
        flat_speed=ssp(2,1);
        is_flat=all(abs(bty(:,2)-flat_depth)<=32*eps(flat_depth)) && ...
            all(abs(ssp(2,:)-flat_speed)<=32*eps(flat_speed));
        if is_flat
            [tx_paths,tx_info]=mono_flat_boundary_paths(ranges,flat_depth,flat_speed,ship.depth_m,opt,bottom,time_s(end));
            rx_paths=tx_paths;
            rx_info=tx_info;
            if receive_depth~=ship.depth_m
                [rx_paths,rx_info]=mono_flat_boundary_paths(ranges,flat_depth,flat_speed,receive_depth,opt,bottom,time_s(end));
            end
            counts=arrival_counts(tx_paths,indices);
            receive_counts=arrival_counts(rx_paths,indices);
            [power,cell_integral,gate_power,map_power]=combine(tx_paths,rx_paths,indices);
            supports=compute_support_masks(tx_paths,rx_paths,indices,cell_integral,enabled,time_s(end));
            radial.path_quality=struct('method','flat_image_paths','accepted',true, ...
                'model_revision','physical_boundary_paths_v2', ...
                'transmit',tx_info,'receive',rx_info, ...
                'paired_support',supports.paired,'geometric_support',supports.geometric, ...
                'pairable_support',supports.pairable,'window_overlap_support',supports.window_overlap, ...
                'nonzero_power_support',supports.nonzero_power);
        else
            executable='';
            if isfield(ship,'bellhop_executable'), executable=ship.bellhop_executable; end
            ship.bellhop_executable=project_bellhop_executable(executable);
            [chosen,quality,files]=mono_select_boundary_sampling(beam,settings,env_depth,@trace_pair);
            quality.peak_batch_bytes=peak_batch_bytes;
            quality.model_revision='physical_boundary_paths_v2';
            if ~quality.accepted && ~isfield(settings,'ReverberationMode')
                unresolved_action=option_value(opt,'BoundaryUnresolvedAction','error');
                if strcmp(unresolved_action,'warn')
                    warning('sonar:BoundarySamplingUnresolved', ...
                        '方位 %.6g° 的混响界面路径未通过抽样检查（BoundaryUnresolvedAction=''warn''，返回诊断曲线）。',bearing);
                else
                    reject_sampling(base,bearing,ranges,time_s,quality,files,opt);
                end
            end
            counts=chosen.counts;
            receive_counts=chosen.receive_counts;
            power=chosen.power;
            gate_power=chosen.target_gate_power;
            map_power=chosen.map_power;
            radial.ray_files=files;
            radial.task_owned_ray_files=files;
            radial.path_quality=quality;
            keep_rays=option_value(opt,'ReverberationKeepIntermediateRays',true);
            defer_cleanup=option_value(opt,'ReverberationDeferCleanup',false);
            if ~keep_rays && ~defer_cleanup
                % Managed batches have already released the exact files they
                % owned, including on the warning path. Do not delete twice.
                radial.ray_files_cleaned=true;
            end
        end
    end

    assert(all(isfinite(power),'all'),'sonar:InvalidScattering','累积混响功率超出数值范围。');
    radial.peak_batch_bytes=peak_batch_bytes;
    radial.surface_relative_db=10*log10(power(1,:));
    radial.bottom_relative_db=10*log10(power(2,:));
    radial.arrivals_count=counts;
    radial.arrivals_count_rx=receive_counts;
    if ~isempty(map_average)
        radial.surface_cell_power=map_power(:,:,1);
        radial.bottom_cell_power=map_power(:,:,2);
    end
    if has_target_gates
        radial.target_gate_times_s=target_gates;
        radial.surface_target_gate_relative_power=gate_power(1,tg_inv);
        radial.bottom_target_gate_relative_power=gate_power(2,tg_inv);
        radial.target_gate_averaging='exact_continuous_pulse_overlap_linear_power';
    end

    function sample=trace_pair(fan,step,label)
        trace_settings=settings;
        trace_settings.RayStepM=step;
        if contains(label,'_shift')
            trace_settings.BoundaryShiftFraction=0.5;
        else
            trace_settings.BoundaryShiftFraction=0;
        end
        stem=[base '_' label];
        trace_settings.BoundaryReciprocalDepthM=receive_depth;
        [a,src]=mono_boundary_ray_paths([stem '_tx'],bty,ssp,env_depth,ship.depth_m, ...
            ranges,trace_settings,bottom,fan,ship.bellhop_executable);
        ray_files=src.all_ray_files;
        b=a;
        rcv=src;
        if receive_depth~=ship.depth_m
            trace_settings.BoundaryReciprocalDepthM=ship.depth_m;
            [b,rcv]=mono_boundary_ray_paths([stem '_rx'],bty,ssp,env_depth,receive_depth, ...
                ranges,trace_settings,bottom,fan,ship.bellhop_executable);
            ray_files=[ray_files,rcv.all_ray_files];
        end
        peak_batch_bytes=max([peak_batch_bytes,src.peak_batch_bytes,rcv.peak_batch_bytes]);
        src_complete=src.branch_completeness.complete;
        rcv_complete=rcv.branch_completeness.complete;
        src=mono_boundary_pair_windows(src,b,time_s(end),rcv_complete);
        rcv=mono_boundary_pair_windows(rcv,a,time_s(end),src_complete);
        [bin,cell_integral,tg_power,map_power]=combine(a,b,indices);
        tx_counts=arrival_counts(a,indices);
        rx_counts=arrival_counts(b,indices);
        z=[zeros(n,1),h(:)];
        r=1000*ranges(:);
        min_pair_time=(hypot(r,z-ship.depth_m)+hypot(r,z-receive_depth))/max(ssp(2,:));
        eligible=(min_pair_time<time_s(end)) & enabled;
        supports=compute_support_masks(a,b,indices,cell_integral,enabled,time_s(end));
        sample=struct('power',bin,'cell_integral',cell_integral,'target_gate_power',tg_power, ...
            'map_power',map_power, ...
            'counts',tx_counts,'receive_counts',rx_counts, ...
            'paired_support',supports.paired & eligible, ...
            'possible_support',eligible, ...
            'geometric_support',supports.geometric, ...
            'pairable_support',supports.pairable, ...
            'window_overlap_support',supports.window_overlap, ...
            'nonzero_power_support',supports.nonzero_power, ...
            'transmit',src,'receive',rcv, ...
            'beam_count',fan(4),'ray_step_m',step,'files',{ray_files});
    end

    function [bin_power,cell_integral,tg_power,window_power]=combine(a,b,depth_indices)
        dt=opt.ReverberationTimeStepS;
        pulse_s=opt.PulseDurationS;
        bin_power=zeros(2,numel(time_s));
        cell_integral=zeros(2,n);
        tg_power=zeros(2,numel(tg_unique));
        window_power=zeros(n,size(map_average,2),2);
        for cell_index=1:n
            for boundary=1:2
                d=depth_indices(cell_index,boundary);
                transmit=a(cell_index,d);
                receive=b(cell_index,d);
                if ~enabled(boundary) || transmit.Narr==0 || receive.Narr==0, continue; end
                if min(real(transmit.delay))+min(real(receive.delay))>=time_s(end), continue; end
                [delay,weights]=pair_power(transmit,receive,boundary==1,slope(cell_index), ...
                    bottom_speed(cell_index),area(boundary,cell_index),bottom,roughness,ship,opt,tx,rx,bearing);
                if isempty(delay), continue; end
                bins=mono_reverberation_pulse_bins(delay,weights,dt,pulse_s,numel(time_s));
                bin_power(boundary,:)=bin_power(boundary,:)+bins;
                cell_integral(boundary,cell_index)=sum(bins)*dt;
                if ~isempty(map_average)
                    window_power(cell_index,:,boundary)=bins*map_average;
                end
                if has_target_gates
                    tg_power(boundary,:)=tg_power(boundary,:)+ ...
                        sonar_reverberation_event_gates(delay,weights,tg_unique,pulse_s,true);
                end
            end
        end
    end
end

function supports=compute_support_masks(tx_paths,rx_paths,depth_indices,cell_integral,enabled,window_end)
    tx_counts=arrival_counts(tx_paths,depth_indices);
    rx_counts=arrival_counts(rx_paths,depth_indices);
    geometric=(tx_counts>0) & (rx_counts>0);
    pairable=geometric & enabled;
    min_tx=min_arrival_delays(tx_paths,depth_indices);
    min_rx=min_arrival_delays(rx_paths,depth_indices);
    window_overlap=pairable & ((min_tx+min_rx)<window_end);
    nonzero_power=(cell_integral.'>0) & enabled;
    supports=struct('geometric',geometric,'pairable',pairable, ...
        'window_overlap',window_overlap,'nonzero_power',nonzero_power, ...
        'paired',window_overlap);
end

function min_d=min_arrival_delays(arr,depth_indices)
    n=size(depth_indices,1);
    min_d=Inf(n,2);
    for k=1:n
        for b=1:2
            item=arr(k,depth_indices(k,b));
            if item.Narr>0 && ~isempty(item.delay)
                min_d(k,b)=min(real(double(item.delay(:))));
            end
        end
    end
end

function value=option_value(options,name,default)
    value=default;
    if isstruct(options) && isfield(options,name) && ~isempty(options.(name))
        value=options.(name);
    end
end

function reject_sampling(base,bearing_deg,range_km,time_s,quality,ray_files,opt)
    [folder,stem]=fileparts(base);
    if isempty(folder), folder=pwd; end
    [~,attribute]=fileattrib(folder);
    quality_file=fullfile(attribute.Name,[stem '_boundary_quality.mat']);
    compact=~option_value(opt,'ReverberationKeepIntermediateRays',true) && ...
        ~option_value(opt,'ReverberationDeferCleanup',false);
    write_file=true;
    if compact
        % whos estimates the uncompressed payload. Keep extra headroom for MAT metadata.
        root=java.io.File(attribute.Name);
        available=double(root.getUsableSpace())/2^20-option_value(opt,'ReverberationDiskReserveMiB',2048);
        limit=option_value(opt,'ReverberationDiagnosticLimitMiB',32);
        validateattributes(limit,{'numeric'},{'scalar','real','positive','finite'});
        payload=whos('quality','ray_files','range_km','time_s');
        if sum([payload.bytes])/2^20>min(limit,available-1)
            keys={'method','model_revision','accepted','relative_tolerance','db_tolerance', ...
                'final_beam_count','final_ray_step_m','history','peak_batch_bytes'};
            quality=rmfield(quality,setdiff(fieldnames(quality),keys));
            quality.history=rmfield(quality.history,{'density_budget','shift_budget','step_budget'});
            quality.diagnostic_detail_omitted=true;
            ray_files={}; range_km=[]; time_s=[];
            payload=whos('quality');
            write_file=sum([payload.bytes])/2^20<=available-1;
        end
    end
    if write_file
        try
            save(quality_file,'quality','ray_files','bearing_deg','range_km','time_s');
        catch ex
            quality_file=['未保存，' ex.message];
        end
    else
        quality_file='剩余空间不足，未保存';
    end
    last=quality.history(end);
    error('sonar:BoundarySamplingUnresolved', ...
        ['方位 %.6g° 的混响界面路径未通过抽样检查。射线数 %d，角加密变化 %.3g (%.3g dB)、' ...
         '半步移角变化 %.3g (%.3g dB)、减半积分步长变化 %.3g (%.3g dB)，容差 %.3g / %.3g dB，' ...
         '未解计数 %d，路径覆盖变化 %d，无可解析路径对 %d。诊断文件：%s'], ...
        bearing_deg,quality.final_beam_count,last.density_error,last.density_db, ...
        last.shift_error,last.shift_db,last.step_error,last.step_db, ...
        quality.relative_tolerance,quality.db_tolerance,sum(last.unresolved_counts), ...
        sum(last.support_changes),last.no_resolved_pairs,quality_file);
end

function counts=arrival_counts(arr,depth_indices)
    n=size(depth_indices,1);
    linear=sub2ind(size(arr),repmat((1:n).',1,2),depth_indices);
    counts=reshape(double([arr(linear).Narr]),n,2);
end

function [delay,p]=pair_power(a,b,surface,slope,water_speed,area,bottom,roughness,ship,opt,tx,rx,bearing)
    omega=2*pi*opt.CenterFrequencyHz;
    [g,t,launch,graz,tangent]=arrival_power(a,surface,slope,omega);
    [gr,tr,launch_r,graz_r,tangent_r]=arrival_power(b,surface,slope,omega);
    if isempty(g) || isempty(gr), delay=[]; p=[]; return; end
    txg=directivity_gain_3d_db(tx,bearing+zeros(size(launch)),launch, ...
        ship.transmit_yaw_deg,ship.transmit_pitch_deg,ship.transmit_roll_deg);
    rxg=directivity_gain_3d_db(rx,bearing+zeros(size(launch_r)),launch_r, ...
        ship.yaw_deg,ship.pitch_deg,ship.roll_deg)+ship.receiver_gain_db;
    if surface
        scattering=fun_Scatter_intensity_Lambert2D_top(graz,graz_r,opt.ReverberationSurfaceMuDb);
    else
        scattering=fun_Scatter_intensity_Lambert3D_bot(water_speed,bottom,graz,graz_r, ...
            roughness,opt.ReverberationBottomMuDb,tangent,tangent_r);
    end
    weights=(g.*10.^(txg(:)/10))*(gr.*10.^(rxg(:)/10)).';
    delay=t+tr.';
    p=weights.*scattering*area;
    assert(all(isfinite(p(:))&p(:)>=0),'sonar:InvalidScattering','散射路径对功率必须有限且非负。');
end

function [g,t,launch,graz,tangent]=arrival_power(a,surface,slope,omega)
    declination=double(a.RcvrDeclAngle(:));
    if surface
        local_angle=-declination;
    else
        local_angle=declination-slope;
    end
    projection=sind(local_angle);
    valid=projection>0;
    tangent=cosd(local_angle(valid));
    graz=asind(projection(valid));
    delay=double(a.delay(:));
    amplitude=double(a.A(:));
    launch=double(a.SrcDeclAngle(:));
    assert(all(isfinite(declination)) && all(isfinite(delay)&real(delay)>=0) && ...
        all(isfinite(amplitude)) && all(isfinite(launch)), ...
        'sonar:InvalidArrivals','路径的振幅、时延或角度无效。');
    delay=delay(valid);
    launch=launch(valid);
    t=real(delay);
    g=abs(amplitude(valid)).^2.*exp(2*omega*imag(delay));
end
