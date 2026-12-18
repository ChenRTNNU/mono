function result = fun_computation_RL_Main(cfg, output_dir, progress_callback, poll_callback)
%FUN_COMPUTATION_RL_MAIN 逐方位计算同址收发的海面和海底平均混响。
%   cfg 见 reverberation_param。每个方位代表等角宽扇区。
%   cfg.map_window_s 可选，按曲线时间格保留逐扇区环带的平均线性功率。
%   cfg.bearing_workers 为快速、平衡模式的并发上限。默认 1。
%   progress_callback(completed,count) 按已完成方位数报告，poll_callback(message) 仅在客户端执行。
    if nargin<4, poll_callback=[]; end
    if nargin<3, progress_callback=[]; end
    if nargin<1 || isempty(cfg), cfg=reverberation_param(); end
    opt=cfg.options;
    if ~isfield(opt,'BoundaryInsetM'), opt.BoundaryInsetM=1; end
    if ~isfield(opt,'ReverberationBottomRoughness'), opt.ReverberationBottomRoughness=0.2; end
    if ~isfield(opt,'RayStepM'), opt.RayStepM=0; end
    defaults=reverberation_param();
    for name={'BoundaryRelativeTolerance','ReverberationBoundaryToleranceDb','BoundaryMaxRefinements', ...
            'BoundaryUnresolvedAction','ReverberationAdaptiveRangeGrid','ReverberationMaxSpatialRefinements', ...
            'ReverberationExtendScatteringDomain','ReverberationTargetGateTimesS','ReverberationSpatialNoiseFloorRelativeDb'}
        if ~isfield(opt,name{1}), opt.(name{1})=defaults.options.(name{1}); end
    end
    opt.BoundaryUnresolvedAction=validatestring(opt.BoundaryUnresolvedAction,{'error','warn'});
    opt.WaterAbsorptionModel=validatestring(opt.WaterAbsorptionModel,{'thorp','none'});
    fixed=isfield(opt,'ReverberationMode');
    if fixed
        opt.ReverberationMode=char(string(opt.ReverberationMode));
        assert(ismember(opt.ReverberationMode,{'quick','balanced'}),'mono:InvalidMode','未知混响计算模式。');
        balanced=strcmp(opt.ReverberationMode,'balanced');
        opt.BeamRayCount=721+720*balanced;
        opt.ReverberationAdaptiveRangeGrid=true;
        % 固定网格不做跨级比较。平衡模式直接在二分后的环带求解。
        opt.ReverberationMaxSpatialRefinements=0;
        opt.AutoExtendNearVertical=balanced && opt.BeamMinAngleDeg<=-89 && opt.BeamMaxAngleDeg>=89;
        opt.MaxTransitionRefinementRounds=5*balanced;
        opt.MaxFoldRefinementRounds=4*balanced;
        opt.EnableNonlinearBracketRefinement=balanced;
        opt.EnableCornerRefinement=balanced;
        if balanced && isfield(opt,'ReverberationReduceRefinement')
            validateattributes(opt.ReverberationReduceRefinement,{'logical'},{'scalar'});
            if opt.ReverberationReduceRefinement
                opt.MaxTransitionRefinementRounds=2;
                opt.MaxFoldRefinementRounds=2;
                opt.MaxNonlinearRefinementRounds=1;
                if ~isfield(opt,'MaxAuxRaysPerRound') || isempty(opt.MaxAuxRaysPerRound)
                    opt.MaxAuxRaysPerRound=512;
                end
            end
        end
    end
    cfg.options=opt;

    positive={'real','finite','positive','scalar'};
    validateattributes(opt.CenterFrequencyHz,{'numeric'},positive);
    validateattributes(opt.PulseDurationS,{'numeric'},positive);
    validateattributes(opt.ReverberationTimeStepS,{'numeric'},positive);
    if opt.ReverberationTimeStepS>opt.PulseDurationS
        error('sonar:ReverberationTimeStep','混响时间步长不得大于脉宽。');
    end
    validateattributes(opt.BoundaryInsetM,{'numeric'},positive);
    validateattributes(opt.ReverberationBottomRoughness,{'numeric'},{'real','finite','nonnegative','scalar'});
    validateattributes(opt.ReverberationSurfaceMuDb,{'numeric'},{'real','scalar','<',Inf});
    validateattributes(opt.ReverberationBottomMuDb,{'numeric'},{'real','scalar','<',Inf});
    assert(opt.ReverberationSurfaceMuDb<=10*log10(3/(2*pi)) && ...
        opt.ReverberationBottomMuDb<=-10*log10(pi),'sonar:ScatteringEnergy', ...
        '漫散射系数超出被动界面的能量上限。海面 μ 应 ≤ %.4f dB，海底 μ 应 ≤ %.4f dB。', ...
        10*log10(3/(2*pi)),10*log10(1/pi));
    validateattributes(opt.BeamRayCount,{'numeric'},{'integer','scalar','>=',2});
    validateattributes(opt.BoundaryRelativeTolerance,{'numeric'},{'real','finite','scalar','>',0,'<',1});
    validateattributes(opt.ReverberationBoundaryToleranceDb,{'numeric'},{'real','finite','positive','scalar'});
    validateattributes(opt.BoundaryMaxRefinements,{'numeric'},{'scalar','integer','>=',1,'<=',5});
    validateattributes(opt.RayStepM,{'numeric'},{'real','finite','nonnegative','scalar'});
    validateattributes(opt.ReverberationAdaptiveRangeGrid,{'logical'},{'scalar'});
    validateattributes(opt.ReverberationMaxSpatialRefinements,{'numeric'},{'scalar','integer','>=',0,'<=',5});
    validateattributes(opt.ReverberationExtendScatteringDomain,{'logical'},{'scalar'});
    validateattributes(opt.ReverberationSpatialNoiseFloorRelativeDb,{'numeric'},{'real','scalar','<',Inf});
    validateattributes(cfg.duration_s,{'numeric'},positive);
    validateattributes(cfg.range_step_km,{'numeric'},positive);
    validateattributes(cfg.maximum_range_km,{'numeric'},positive);
    validateattributes(cfg.source_depth_m,{'numeric'},positive);
    receive_depth_m=cfg.source_depth_m;
    if isfield(cfg,'receiver_depth_m') && ~isempty(cfg.receiver_depth_m)
        receive_depth_m=cfg.receiver_depth_m;
        validateattributes(receive_depth_m,{'numeric'},positive);
    end
    validateattributes(cfg.azimuth_deg,{'numeric'},{'real','finite','vector','nonempty','>=',0,'<',360});
    bearings=cfg.azimuth_deg(:).';
    nb=numel(bearings);
    workers=1;
    if isfield(cfg,'bearing_workers'), workers=cfg.bearing_workers; end
    validateattributes(workers,{'numeric'},{'real','finite','scalar','positive','integer'});
    budget=512;
    if isfield(cfg,'parallel_budget_mib'), budget=cfg.parallel_budget_mib; end
    validateattributes(budget,{'numeric'},{'real','finite','scalar','>=',8});
    assert(all(abs(diff([bearings bearings(1)+360])-360/nb)<1e-8), ...
        '方位须在整圆上等间隔排列，例如 0:5:355。');
    terrain=per_bearing(cfg.terrain_km_m,nb,'海底地形');
    profiles=per_bearing(cfg.ssp_m_mps,nb,'声速剖面');

    dt=opt.ReverberationTimeStepS;
    nt=round(cfg.duration_s/dt);
    assert(nt>0 && abs(nt*dt-cfg.duration_s)<1e-8*cfg.duration_s,'时窗须是时间步长的整数倍。');
    t=(1:nt)*dt;
    [gate_starts,coverage_end]=target_gates(t(end),opt);
    [map_average,map_edges_s]=deal([]);
    if isfield(cfg,'map_window_s') && ~isempty(cfg.map_window_s)
        [map_average,map_edges_s]=map_windows(cfg.map_window_s,dt,nt);
        coverage_end=t(end);
    end
    [gate_unique,~,gate_index]=unique(gate_starts);
    [tx,rx]=deal(load_3d_directivity_pattern(cfg.transmit_pattern_file), ...
        load_3d_directivity_pattern(cfg.receive_pattern_file));
    ta=cfg.transmit_attitude_deg;
    ra=cfg.receive_attitude_deg;
    validateattributes(ta,{'numeric'},{'real','finite','vector','numel',3});
    validateattributes(ra,{'numeric'},{'real','finite','vector','numel',3});
    if ~isfield(cfg,'receiver_gain_db') || isempty(cfg.receiver_gain_db)
        cfg.receiver_gain_db=0;
    end
    validateattributes(cfg.receiver_gain_db,{'numeric'},{'real','finite','scalar'});
    if double(cfg.receiver_gain_db)~=0
        error('sonar:NonZeroReceiverGain', ...
            ['独立版公开入口公共接收增益 receiver_gain_db 已固定为 0 dB，拒绝显式非零输入（%.6g dB）。', ...
             '请省略该字段、设为 0，或通过方向图文件表达空间增益。'],double(cfg.receiver_gain_db));
    end
    ship=struct('depth_m',cfg.source_depth_m,'receive_depth_m',receive_depth_m, ...
        'transmit_yaw_deg',ta(1),'transmit_pitch_deg',ta(2),'transmit_roll_deg',ta(3), ...
        'yaw_deg',ra(1),'pitch_deg',ra(2),'roll_deg',ra(3),'receiver_gain_db',0);
    executable='';
    if isfield(cfg,'bellhop_executable'), executable=cfg.bellhop_executable; end
    ship.bellhop_executable=project_bellhop_executable(executable,true);

    if nargin<2 || isempty(output_dir)
        workspace=fullfile(fileparts(mfilename('fullpath')),'sound_field_workspace');
        if ~isfolder(workspace), mkdir(workspace); end
        output_dir=tempname(workspace);
    end
    assert(~isfolder(output_dir) && ~isfile(output_dir),'请指定尚未存在的输出目录。');
    [ok,msg]=mkdir(output_dir);
    assert(ok && isempty(msg),'无法建立新的输出目录。%s',msg);
    [~,info]=fileattrib(output_dir);
    output_dir=info.Name;

    [surface,bottom]=deal(-Inf(nb,nt));
    [surface_gate,bottom_gate]=deal(zeros(nb,numel(gate_unique)));
    radials=cell(nb,1);
    radial_extent_km=zeros(1,nb);
    required_range_km=zeros(1,nb);
    domain_status=cell(1,nb);
    domain_complete=true(1,nb);
    [truncation_onset,time_limit]=deal(Inf(1,nb));
    spatial_converged=false(1,nb);
    [gate_error,time_error]=deal(NaN(1,nb));
    % One run, fixed ship, time grid and options. No disk cache and no
    % reuse across directional beams or requests for per-bearing raw files.
    reuse=isfield(opt,'ReverberationReuseProfiles') && opt.ReverberationReuseProfiles && ...
        isempty(cfg.transmit_pattern_file) && isempty(cfg.receive_pattern_file) && ...
        isfield(opt,'ReverberationKeepIntermediateRays') && ~opt.ReverberationKeepIntermediateRays && ...
        ~(isfield(opt,'ReverberationDeferCleanup') && opt.ReverberationDeferCleanup);
    previous=0;
    reused_from=zeros(1,nb);
    execution=struct('requested',workers,'workers',1,'reason','serial','batch_limit_mib',NaN);
    compact=isfield(opt,'ReverberationKeepIntermediateRays') && ~opt.ReverberationKeepIntermediateRays && ...
        ~(isfield(opt,'ReverberationDeferCleanup') && opt.ReverberationDeferCleanup);
    schedule=workers>1 && fixed && compact && nb>1;
    if workers>1 && ~schedule, execution.reason='serial_only'; end
    jobs=cell(1,nb);
    local_opt=opt;
    local_opt.ReverberationRangeStepKm=cfg.range_step_km;
    local_opt.ReverberationMapAverage=map_average;
    for k=1:nb
        if ~isempty(poll_callback), poll_callback(''); end
        profile=profiles{k};
        validateattributes(profile,{'numeric'},{'real','finite','2d','ncols',2});
        assert(size(profile,1)>=2 && profile(1,1)>=0 && all(diff(profile(:,1))>0) ...
            && all(profile(:,2)>0),'声速剖面至少需要两点，深度须非负且递增，声速须为正。');
        c_upper=max(profile(:,2));
        [bty,outer,required_range_km(k),domain_status{k}]=scattering_profile( ...
            terrain{k},cfg.maximum_range_km,coverage_end,c_upper,ship,opt);
        radial_extent_km(k)=outer;
        domain_complete(k)=strcmp(domain_status{k},'complete');
        if outer==0
            time_limit(k)=0; truncation_onset(k)=0;
            if ~schedule && ~isempty(progress_callback), progress_callback(k,nb); end
            continue;
        end
        env_depth=ceil(max(bty(:,2))*100)/100;
        ssp=sound_speed_profile_for_depth(struct('is_munk',false,'data',profile),env_depth,100);
        % 与 App 一致，搜索范围使用输入声速上界，截断时刻使用实际水深内的声速上界。
        time_limit(k)=2*outer*1000/max(ssp(2,:));
        if strcmp(domain_status{k},'coastal_depth_cutoff')
            domain_complete(k)=within_support(coverage_end,time_limit(k));
        end
        if ~domain_complete(k), truncation_onset(k)=time_limit(k); end
        stem=fullfile(output_dir,sprintf('bearing_%06d',k));
        if reuse && previous>0 && isequal(bty,last_bty) && isequal(ssp,last_ssp) && outer==last_outer
            reused_from(k)=previous;
        else
            args={stem,bty,outer,ssp,env_depth,ship,local_opt,tx,rx,bearings(k),t,gate_unique, ...
                min(ssp(2,:)),opt.ReverberationSpatialNoiseFloorRelativeDb};
            if schedule
                jobs{k}=args;
            else
                [radials{k},spatial_converged(k),gate_error(k),time_error(k)]=mono_solve_bearing(args);
            end
            if reuse && (fixed || radials{k}.path_quality.accepted)
                previous=k;
                last_bty=bty; last_ssp=ssp; last_outer=outer;
            end
        end
        if ~schedule && ~isempty(progress_callback), progress_callback(k,nb); end
    end
    if schedule
        [radials,spatial_converged,gate_error,time_error,execution]=mono_parallel_bearings( ...
            jobs,reused_from,workers,budget,progress_callback,poll_callback);
        clear jobs
    end
    % 按原方位顺序汇总，不按进程完成的先后顺序累加功率。
    for k=1:nb
        if radial_extent_km(k)==0, continue; end
        source=reused_from(k);
        if source>0
            radials{k}=radials{source};
            spatial_converged(k)=spatial_converged(source);
            gate_error(k)=gate_error(source);
            time_error(k)=time_error(source);
        end
        radial=radials{k};
        radial.domain_complete=domain_complete(k);
        radial.domain_status=domain_status{k};
        radial.scattering_extent_km=radial_extent_km(k);
        radial.required_scattering_range_km=required_range_km(k);
        radial.truncation_onset_s=truncation_onset(k);
        if ~isempty(map_average) && reused_from(k)==0
            % 内核环带按整圆面积计算，地图保留各扇区对总曲线的贡献。
            radial.surface_cell_power=radial.surface_cell_power/nb;
            radial.bottom_cell_power=radial.bottom_cell_power/nb;
        end
        radials{k}=radial;
        surface(k,:)=radial.surface_relative_db;
        bottom(k,:)=radial.bottom_relative_db;
        if ~isempty(gate_unique)
            surface_gate(k,:)=radial.surface_target_gate_relative_power;
            bottom_gate(k,:)=radial.bottom_target_gate_relative_power;
        end
    end

    result=struct('time_s',t,'azimuth_deg',bearings,'output_dir',output_dir, ...
        'time_reference','right_edges_of_interval_averaged_power_bins', ...
        'level_reference','relative_to_unit_transmit_source_power', ...
        'params',cfg,'radials',{radials},'sector_weight',1/nb, ...
        'bellhop_executable',ship.bellhop_executable,'radial_extent_km',radial_extent_km, ...
        'surface_relative_db_by_bearing',surface,'bottom_relative_db_by_bearing',bottom);
    result.surface_relative_db=sum_levels_db(surface,1)-10*log10(nb);
    result.bottom_relative_db=sum_levels_db(bottom,1)-10*log10(nb);
    result.total_relative_db=sum_levels_db([result.surface_relative_db;result.bottom_relative_db],1);
    result.model_revision='physical_boundary_paths_v2';
    if fixed
        result.computation_mode=opt.ReverberationMode;
        result.boundary_sampling_checked=false;
    end
    result.reused_from_bearing_index=reused_from;
    result.execution=execution;
    gate_end=gate_starts+opt.PulseDurationS;
    target_complete=within_support(gate_end,min(time_limit));
    result.target_gate_start_s=gate_starts;
    result.target_gate_end_s=gate_end;
    result.target_gate_domain_complete=target_complete;
    result.surface_target_gate_relative_power=masked_average(surface_gate,gate_index,target_complete);
    result.bottom_target_gate_relative_power=masked_average(bottom_gate,gate_index,target_complete);
    result.total_target_gate_relative_power=result.surface_target_gate_relative_power+result.bottom_target_gate_relative_power;
    result.time_domain_complete=within_support(t,min(time_limit));
    result.domain_complete=all(domain_complete) && all(target_complete);
    result.scattering_domain_range_km=radial_extent_km;
    result.required_scattering_range_km=required_range_km;
    result.domain_status_by_bearing=domain_status;
    result.truncation_onset_s_by_bearing=truncation_onset;
    result.time_domain_limit_s_by_bearing=time_limit;
    result.spatial_convergence=struct('adaptive_enabled',opt.ReverberationAdaptiveRangeGrid, ...
        'checked',opt.ReverberationAdaptiveRangeGrid && opt.ReverberationMaxSpatialRefinements>0, ...
        'converged',all(spatial_converged),'tolerance_db',opt.ReverberationBoundaryToleranceDb, ...
        'max_gate_error_db',max(gate_error),'max_time_error_db',max(time_error), ...
        'gate_error_db_by_bearing',gate_error,'time_error_db_by_bearing',time_error);
    active_radials=radials(~cellfun(@isempty,radials));
    result.spatial_convergence.checked=~isempty(active_radials) && ...
        all(cellfun(@(r)r.spatial_convergence.checked,active_radials));
    result.spatial_convergence.status='unchecked';
    if result.spatial_convergence.checked
        result.spatial_convergence.status='failed';
        if result.spatial_convergence.converged, result.spatial_convergence.status='passed'; end
    end
    for name={'gate','surface_time','bottom_time','total_time'}
        field=[name{1} '_converged'];
        result.spatial_convergence.(field)=~isempty(active_radials) && ...
            all(cellfun(@(r)r.spatial_convergence.(field),active_radials));
    end
    result.boundary_sampling_passed=~fixed && ~isempty(active_radials) && ...
        all(cellfun(@(radial)radial.path_quality.accepted,active_radials)) && ...
        (~(opt.ReverberationAdaptiveRangeGrid && opt.ReverberationMaxSpatialRefinements>0) || ...
         result.spatial_convergence.converged);
    if ~isempty(map_average), result.map_time_edges_s=map_edges_s; end
    result=reverberation_map_areas(result);
end

function [average,edges_s]=map_windows(width_s,dt,nt)
% 每个曲线时间格只属于一个地图时段，末段使用实际包含的时间格数。
    validateattributes(width_s,{'numeric'},{'real','finite','positive','scalar'});
    bins_per_window=round(width_s/dt);
    assert(isfinite(bins_per_window) && bins_per_window>=1 && ...
        abs(bins_per_window*dt-width_s)<=1e-8*width_s, ...
        '地图展示时段须是混响时间格宽度的正整数倍。');
    edges=[0:bins_per_window:nt-1,nt];
    bin_count=diff(edges);
    windows=repelem(1:numel(bin_count),bin_count);
    average=sparse(1:nt,windows,1./bin_count(windows),nt,numel(bin_count));
    edges_s=edges*dt;
end

function [starts,horizon]=target_gates(duration,opt)
% 根据用户给定的目标时门确定散射域。相对曲线默认以整个时窗为基准。
    starts=opt.ReverberationTargetGateTimesS;
    pulse=opt.PulseDurationS;
    horizon=duration;
    if isempty(starts)
        if duration<pulse, starts=zeros(1,0); return; end
        last=duration-pulse;
        starts=unique([0:pulse:last,last]);
    else
        validateattributes(starts,{'numeric'},{'vector','real','finite','nonnegative'});
        starts=double(starts(:).');
        horizon=max(starts)+pulse;
        assert(within_support(horizon,duration),'sonar:ReverberationTargetGates', ...
            '目标门须完整地位于 duration_s 定义的时窗内。');
    end
end

function [profile,outer,required,status]=scattering_profile(profile,query_km,horizon,c_upper,ship,opt)
% 按双程水平传播下界裁剪散射域，只使用所提供的连续有水地形。
    validateattributes(profile,{'numeric'},{'real','2d','ncols',2,'nonempty'});
    ranges=profile(:,1);
    depths=profile(:,2);
    assert(size(profile,1)>=2 && ranges(1)==0 && all(isfinite(ranges)) && all(diff(ranges)>0) && ...
        isfinite(depths(1)) && depths(1)>max(ship.depth_m,ship.receive_depth_m), ...
        '海底剖面须从 0 km 起给出递增距离，且收发端位于已知水域。');
    required=max(query_km,c_upper*horizon/2000);
    extent=query_km;
    if opt.ReverberationExtendScatteringDomain, extent=required; end
    stop=find(~isfinite(depths) | depths<=0,1);
    coastal_cutoff=false;
    if ~isempty(stop)
        if isfinite(depths(stop)) && depths(stop)<=0
            % Linear terrain: retain the last wet segment up to a strictly
            % positive numerical depth for Bellhop. Do not call this residual
            % interval complete: its earliest possible return is time-limited.
            left=stop-1;
            min_depth=min(1e-6,depths(left)/2); % m, positive endpoint only
            coast=ranges(left)+(ranges(stop)-ranges(left))*depths(left)/(depths(left)-depths(stop));
            wet_end=ranges(left)+(coast-ranges(left))*max(0,1-min_depth/depths(left));
            if wet_end>ranges(left)
                profile=[profile(1:left,:);wet_end min_depth];
            else
                % Endpoint separation is below floating point range precision.
                wet_end=ranges(left);
                profile=profile(1:left,:);
            end
            coastal_cutoff=extent>wet_end;
        else
            profile=profile(1:stop-1,:);
        end
    end
    outer=min(extent,profile(end,1));
    if coastal_cutoff
        status='coastal_depth_cutoff';
    elseif outer<extent-1e-9
        status='missing_outer_bathymetry';
    elseif outer<required-1e-9
        status='extension_disabled';
    else
        status='complete';
    end
    if outer>0
        edge_depth=interp1(profile(:,1),profile(:,2),outer,'linear');
        profile=[profile(profile(:,1)<outer,:);outer edge_depth];
    end
end

function inside=within_support(times,limit)
% 允许时间端点的浮点舍入误差。
    inside=times<=limit+1e-12*max(1,limit);
end

function average=masked_average(power,order,complete)
% 等权合并方位，受域截断影响的目标门仍标为未知。
    average=mean(power(:,order),1);
    average(~complete)=NaN;
end

function values=per_bearing(values,n,label)
    if ~iscell(values), values=repmat({values},1,n); end
    assert(numel(values)==n,'%s的剖面数须与方位数一致。',label);
end
