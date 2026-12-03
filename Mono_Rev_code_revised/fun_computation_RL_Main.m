function result = fun_computation_RL_Main(cfg, output_dir, progress_callback)
%FUN_COMPUTATION_RL_MAIN 逐方位计算同址收发的海面和海底平均混响。
%   cfg 见 reverberation_param。每个方位代表等角宽扇区。
%   cfg.map_window_s 可选，非空时保留逐扇区环带的线性平均功率。
%   progress_callback 可选，每个方位完成后接受 (已完成数, 总数)。
    if nargin<1 || isempty(cfg), cfg=reverberation_param(); end
    if nargin<3, progress_callback=[]; end
    if ~isempty(progress_callback)
        validateattributes(progress_callback,{'function_handle'},{'scalar'});
    end
    project=fileparts(fileparts(mfilename('fullpath')));
    readwrite=fullfile(fileparts(project),'Matlab','ReadWrite');
    if isfield(cfg,'readwrite_directory') && ~isempty(cfg.readwrite_directory) && ...
            strlength(string(cfg.readwrite_directory))>0
        readwrite=cfg.readwrite_directory;
    end
    assert(isfile(fullfile(readwrite,'read_arrivals_asc.m')), ...
        'sonar:MissingToolbox','找不到 ASCII 到达文件读取器。%s',readwrite);
    [~,reader_info]=fileattrib(readwrite);
    previous_path=path;
    restore_path=onCleanup(@()path(previous_path));
    addpath(reader_info.Name);

    opt=cfg.options;
    if ~isfield(opt,'BoundaryInsetM'), opt.BoundaryInsetM=1; end
    if ~isfield(opt,'ReverberationBottomRoughness'), opt.ReverberationBottomRoughness=0.2; end
    if ~isfield(opt,'RayStepM'), opt.RayStepM=0; end
    cfg.options=opt;

    positive={'real','finite','positive','scalar'};
    validateattributes(opt.CenterFrequencyHz,{'numeric'},positive);
    validateattributes(opt.PulseDurationS,{'numeric'},positive);
    validateattributes(opt.ReverberationTimeStepS,{'numeric'},positive);
    validateattributes(opt.BoundaryInsetM,{'numeric'},positive);
    validateattributes(opt.ReverberationBottomRoughness,{'numeric'},{'real','finite','nonnegative','scalar'});
    validateattributes(opt.ReverberationSurfaceMuDb,{'numeric'},{'real','scalar','<',Inf});
    validateattributes(opt.ReverberationBottomMuDb,{'numeric'},{'real','scalar','<',Inf});
    validateattributes(opt.BeamRayCount,{'numeric'},{'integer','scalar','>=',2});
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
    assert(all(abs(diff([bearings bearings(1)+360])-360/nb)<1e-8), ...
        '方位须在整圆上等间隔排列，例如 0:5:355。');
    terrain=per_bearing(cfg.terrain_km_m,nb,'海底地形');
    profiles=per_bearing(cfg.ssp_m_mps,nb,'声速剖面');

    dt=opt.ReverberationTimeStepS;
    nt=round(cfg.duration_s/dt);
    assert(nt>0 && abs(nt*dt-cfg.duration_s)<1e-8*cfg.duration_s,'时窗须是时间步长的整数倍。');
    t=(1:nt)*dt;
    [map_average,map_edges_s]=deal([]);
    if isfield(cfg,'map_window_s') && ~isempty(cfg.map_window_s)
        [map_average,map_edges_s]=map_windows(cfg.map_window_s,dt,nt);
    end
    [tx,rx]=deal(load_3d_directivity_pattern(cfg.transmit_pattern_file), ...
        load_3d_directivity_pattern(cfg.receive_pattern_file));
    ta=cfg.transmit_attitude_deg;
    ra=cfg.receive_attitude_deg;
    validateattributes(ta,{'numeric'},{'real','finite','vector','numel',3});
    validateattributes(ra,{'numeric'},{'real','finite','vector','numel',3});
    validateattributes(cfg.receiver_gain_db,{'numeric'},{'real','finite','scalar'});
    ship=struct('depth_m',cfg.source_depth_m,'receive_depth_m',receive_depth_m, ...
        'transmit_yaw_deg',ta(1),'transmit_pitch_deg',ta(2),'transmit_roll_deg',ta(3), ...
        'yaw_deg',ra(1),'pitch_deg',ra(2),'roll_deg',ra(3),'receiver_gain_db',cfg.receiver_gain_db);
    executable='';
    if isfield(cfg,'bellhop_executable'), executable=cfg.bellhop_executable; end
    ship.bellhop_executable=project_bellhop_executable(executable);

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
    radials=cell(nb,1);
    radial_extent_km=zeros(1,nb);
    for k=1:nb
        bty=terrain{k};
        validateattributes(bty,{'numeric'},{'real','2d','ncols',2,'nonempty'});
        assert(size(bty,1)>=2 && bty(1,1)==0 && all(isfinite(bty(:,1))) && ...
            all(diff(bty(:,1))>0) && isfinite(bty(1,2)) && ...
            bty(1,2)>max(ship.depth_m,ship.receive_depth_m), ...
            '方位 %.6g° 的海底剖面须从 0 km 起定义至少两点，距离递增，且收发端位于水中。',bearings(k));
        bty=sonar_water_path(bty,bearings(k));
        outer=min(cfg.maximum_range_km,bty(end,1));
        radial_extent_km(k)=outer;
        if outer==0
            if ~isempty(progress_callback), progress_callback(k,nb); end
            continue;
        end
        % 界面面积覆盖到实际计算边界。若地形更长，则线性插值到截点。
        edge_depth=interp1(bty(:,1),bty(:,2),outer,'linear');
        bty=[bty(bty(:,1)<outer,:);outer edge_depth];
        n=max(1,ceil(outer/cfg.range_step_km-8*eps(outer/cfg.range_step_km)));
        r=((1:n)-0.5)*(outer/n);

        profile=profiles{k};
        validateattributes(profile,{'numeric'},{'real','finite','2d','ncols',2});
        assert(size(profile,1)>=2 && profile(1,1)>=0 && all(diff(profile(:,1))>0) ...
            && all(profile(:,2)>0),'声速剖面至少需要两点，深度须非负且递增，声速须为正。');
        env_depth=ceil(max(bty(:,2))*100)/100;
        ssp=sound_speed_profile_for_depth(struct('is_munk',false,'data',profile),env_depth,100);
        stem=fullfile(output_dir,sprintf('bearing_%04d',k));
        radial=fun_computation_RL_TimeAngle_ForMon2(stem,bty,r,ssp,env_depth, ...
            ship,opt,tx,rx,bearings(k),t,[],map_average);
        if ~isempty(map_average)
            % 内层按整圆等效环带面积计算，只在此处换算为实际扇区贡献。
            radial.surface_cell_power=radial.surface_cell_power/nb;
            radial.bottom_cell_power=radial.bottom_cell_power/nb;
        end
        radials{k}=radial;
        surface(k,:)=radial.surface_relative_db;
        bottom(k,:)=radial.bottom_relative_db;
        if ~isempty(progress_callback), progress_callback(k,nb); end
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
    if ~isempty(map_average), result.map_time_edges_s=map_edges_s; end
end

function values=per_bearing(values,n,label)
    if ~iscell(values), values=repmat({values},1,n); end
    assert(numel(values)==n,'%s的剖面数须与方位数一致。',label);
end

function [average,edges_s]=map_windows(width_s,dt,nt)
    validateattributes(width_s,{'numeric'},{'real','finite','positive','scalar'});
    bins_per_window=round(width_s/dt);
    assert(isfinite(bins_per_window) && bins_per_window>=1 && ...
        abs(bins_per_window*dt-width_s)<=1e-8*width_s, ...
        '地图展示时段须是混响时间格宽度的正整数倍。');
    edges=0:bins_per_window:nt-1;
    edges(end+1)=nt;
    bin_count=diff(edges);
    windows=repelem(1:numel(bin_count),bin_count);
    % 每个原始时格只参与一个展示时段，使用同一个脉冲分箱结果。
    average=sparse(1:nt,windows,1./bin_count(windows),nt,numel(bin_count));
    edges_s=edges*dt;
end
