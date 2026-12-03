function metrics = validate_mono_reverberation_revised(output_parent)
%VALIDATE_MONO_REVERBERATION_REVISED 用工程 Bellhop 实算并核对单基地边界混响。
%   output_parent 是保存验证目录的父目录，默认使用 MATLAB 临时目录。
    if nargin<1 || isempty(output_parent), output_parent=tempdir; end
    if ~isfolder(output_parent), mkdir(output_parent); end
    out=tempname(output_parent);
    mkdir(out);
    package=fileparts(mfilename('fullpath'));
    project=fileparts(package);
    old_path=path;
    restore_path=onCleanup(@()path(old_path));
    addpath(fullfile(fileparts(project),'Matlab','ReadWrite'));
    expected_executable=fullfile(fileparts(project),'windows-bin-20201102','bellhop.exe');
    fprintf('MONO_REVERBERATION_VALIDATION_DIR %s\n',out);

    flat_cfg=short_flat_case();
    single=reverberation_result(flat_cfg,fullfile(out,'flat'));
    assert(strcmpi(single.bellhop_executable,expected_executable),'验证应使用工程 Bellhop。');
    check_power_accounting(single);
    check_exports(single);
    direct=check_flat_direct(single);
    fprintf('FLAT_DIRECT_ARR_PASS max_delay_error_s=%.9g max_amplitude_error_db=%.9g max_curve_error_db=%.9g\n', ...
        max(direct.delay_error_s,[],'all'),max(abs(direct.amplitude_error_db),[],'all'), ...
        max(abs(direct.curve_error_db)));

    two_cfg=flat_cfg;
    two_cfg.azimuth_deg=[0 180];
    two=fun_computation_RL_Main(two_cfg,fullfile(out,'flat_two_sectors'));
    check_power_accounting(two);
    assert(two.sector_weight==0.5 && isequal(two.azimuth_deg,[0 180]));
    compare_levels(two.total_relative_db,single.total_relative_db,1e-9);
    compare_levels(two.surface_relative_db,single.surface_relative_db,1e-9);
    compare_levels(two.bottom_relative_db,single.bottom_relative_db,1e-9);
    fprintf('IDENTICAL_SECTOR_INVARIANCE_PASS\n');

    two_cfg.map_window_s=0.4;
    two_cfg.bellhop_executable=expected_executable;
    two_cfg.readwrite_directory=fullfile(fileparts(project),'Matlab','ReadWrite');
    completed=zeros(0,2);
    with_map=fun_computation_RL_Main(two_cfg,fullfile(out,'flat_map'),@record_progress);
    assert(isequal(completed,[1 2;2 2]),'计算应逐方位报告进度。');
    map_residual=check_map_power(with_map,two);
    blocked_cfg=two_cfg;
    blocked_cfg.terrain_km_m=[0 180;0.05 0;0.1 NaN];
    completed=zeros(0,2);
    blocked=fun_computation_RL_Main(blocked_cfg,fullfile(out,'blocked_map'),@record_progress);
    assert(isequal(completed,[1 2;2 2]) && all(cellfun(@isempty,blocked.radials)) && ...
        all(blocked.total_relative_db==-Inf),'首个采样点遇陆的方位也应报告进度。');
    missing_cfg=blocked_cfg;
    missing_cfg.terrain_km_m={blocked_cfg.terrain_km_m,[0 180;0.05 NaN;0.1 0]};
    missing_identified=false;
    try
        fun_computation_RL_Main(missing_cfg,fullfile(out,'missing_map'));
    catch failure
        missing_identified=strcmp(failure.identifier,'sonar:MissingBathymetry') && ...
            contains(failure.message,'180°') && contains(failure.message,'0.05 km');
        if ~missing_identified, rethrow(failure); end
    end
    assert(missing_identified,'连续水域中的缺测点应报告方位和距离。');
    fprintf('MAP_WINDOW_POWER_PASS max_relative_residual=%.9g\n',map_residual);

    slope_cfg=flat_cfg;
    slope_cfg.azimuth_deg=[0 180];
    slope_cfg.terrain_km_m={[0 180;0.16 148;0.31 206;0.8 184;1.0 400], ...
        [0 260;0.15 215;0.36 160;0.51 100;0.68 0;0.8 130]};
    slope_cfg.ssp_m_mps={[0 1482;80 1485;200 1487], [0 1518;100 1519;280 1522]};
    sloped=fun_computation_RL_Main(slope_cfg,fullfile(out,'sloped_two_sectors'));
    check_power_accounting(sloped);
    check_sloped_radials(sloped,slope_cfg);
    fprintf('SLOPED_SECTORS_PASS radial_extent_km=%.4g,%.4g\n',sloped.radial_extent_km);

    grid_cfg=flat_cfg;
    grid_cfg.range_step_km=0.05;
    medium=fun_computation_RL_Main(grid_cfg,fullfile(out,'range_50m'));
    grid_cfg.range_step_km=0.025;
    fine=fun_computation_RL_Main(grid_cfg,fullfile(out,'range_25m'));
    grid_cfg.options.BeamRayCount=1441;
    rays=fun_computation_RL_Main(grid_cfg,fullfile(out,'range_25m_rays_1441'));
    check_power_accounting(medium);
    check_power_accounting(fine);
    check_power_accounting(rays);
    energy_levels=[integrated_power_level(single); integrated_power_level(medium); ...
        integrated_power_level(fine); integrated_power_level(rays)];
    energy_change=diff(energy_levels,1,1);
    curve_change=[normalized_curve_change(single,medium); normalized_curve_change(medium,fine); ...
        normalized_curve_change(fine,rays)];
    fprintf('CONVERGENCE_ENERGY_CHANGE_DB rows=range_100_to_50_m,range_50_to_25_m,rays_721_to_1441 cols=surface,bottom,total\n');
    fprintf('  % .6f % .6f % .6f\n',energy_change.');
    fprintf('CONVERGENCE_RELATIVE_CURVE_L1 rows=as_above cols=surface,bottom,total\n');
    fprintf('  %.6f %.6f %.6f\n',curve_change.');

    metrics=struct('output_dir',out,'bellhop_executable',single.bellhop_executable, ...
        'direct',direct,'sloped_radial_extent_km',sloped.radial_extent_km, ...
        'integrated_power_level_db',energy_levels,'integrated_power_change_db',energy_change, ...
        'relative_curve_l1',curve_change,'map_power_max_relative_residual',map_residual);
    save(fullfile(out,'validation_metrics.mat'),'metrics');
    fprintf('MONO_REVERBERATION_BELLHOP_VALIDATION_PASS\n');

    function record_progress(done,total)
        completed(end+1,:)=[done,total];
    end
end

function residual=check_map_power(result,curve_only)
    assert(~isfield(curve_only,'map_time_edges_s') && ...
        ~isfield(curve_only.radials{1},'surface_cell_power'),'原入口应默认省略逐格输出。');
    components={'surface_relative_db','bottom_relative_db','total_relative_db'};
    for k=1:numel(components)
        field=components{k};
        assert(isequal(result.(field),curve_only.(field)), ...
            '地图输出开关应保持原曲线逐点一致。');
    end
    edges=result.map_time_edges_s;
    assert(max(abs(edges-[0 0.4 0.8 0.9]))<1e-12,'地图应保留较短的尾时段。');
    first=result.radials{1};
    second=result.radials{2};
    assert(isequal(first.surface_cell_power,second.surface_cell_power) && ...
        isequal(first.bottom_cell_power,second.bottom_cell_power), ...
        '平底全向算例的同一环带在各扇区应具有相同贡献。');
    assert(numel(first.range_edges_km)==size(first.surface_cell_power,1)+1 && ...
        max(abs(first.range_km-(first.range_edges_km(1:end-1)+first.range_edges_km(2:end))/2))<1e-12);
    curve=curve_power(result);
    dt=result.params.options.ReverberationTimeStepS;
    bounds=[1 1;2 2;3 3;2 3];
    residual=0;
    for k=1:size(bounds,1)
        ids=bounds(k,1):bounds(k,2);
        widths=diff(edges(ids(1):ids(end)+1)).';
        surface=0; bottom=0;
        for a=1:numel(result.radials)
            radial=result.radials{a};
            surface=surface+sum(radial.surface_cell_power(:,ids)*widths)/sum(widths);
            bottom=bottom+sum(radial.bottom_cell_power(:,ids)*widths)/sum(widths);
        end
        start_bin=round(edges(ids(1))/dt)+1;
        end_bin=round(edges(ids(end)+1)/dt);
        reference=mean(curve(:,start_bin:end_bin),2);
        map=[surface;bottom;surface+bottom];
        assert(all(map(reference==0)==0),'地图和曲线的零功率时间窗须一致。');
        active=reference>0;
        residual=max([residual;abs(map(active)./reference(active)-1)]);
    end
    assert(residual<5e-13,'地图逐格功率和须重现同一时间窗的曲线平均功率。');
end

function cfg=short_flat_case()
    cfg=reverberation_param();
    cfg.source_depth_m=40;
    cfg.receiver_depth_m=60;
    cfg.maximum_range_km=0.6;
    cfg.range_step_km=0.1;
    cfg.terrain_km_m=[0 180;0.6 180];
    cfg.ssp_m_mps=[0 1500;180 1500];
    cfg.duration_s=0.9;
    cfg.options.CenterFrequencyHz=400;
    cfg.options.PulseDurationS=0.025;
    cfg.options.ReverberationTimeStepS=0.001;
    cfg.options.BeamRayCount=721;
    cfg.options.WaterAbsorptionModel='none';
    cfg.options.ReverberationBottomRoughness=0;
    cfg.options.BottomSoundSpeedMps=1500;
    cfg.options.BottomDensityGcm3=1;
    cfg.options.BottomAttenuationDbPerWavelength=0;
end

function direct=check_flat_direct(result)
    radial=result.radials{1};
    assert(numel(radial.arrivals_files)==2,'不同收发深度应分别计算两程。');
    receiver_z=[radial.surface_receiver_depth_m(1),radial.bottom_receiver_depth_m(1)];
    source_z=[result.params.source_depth_m,result.params.receiver_depth_m];
    radius_m=1000*radial.range_km(1);
    length_m=hypot(radius_m,source_z(:)-receiver_z);
    expected_delay=length_m/1500;
    delay=zeros(2);
    amplitude=zeros(2);
    for leg=1:2
        file=radial.arrivals_files{leg};
        fid=fopen(file,'rt');
        tag=fgetl(fid);
        fclose(fid);
        assert(strcmp(strtrim(tag),'''2D'''),'ARR 应为工程 Bellhop 的 2D ASCII 格式。');
        [arr,pos]=read_arrivals_asc(file);
        assert(abs(pos.s.z-source_z(leg))<1e-3 && abs(pos.r.r(1)-radius_m)<0.03);
        assert(numel(pos.r.z)==2 && max(abs(pos.r.z(:)-receiver_z(:)))<1e-3, ...
            '收发两程必须使用同一组界面采样深度。');
        for boundary=1:2
            paths=arr(1,boundary);
            ray=paths.NumTopBnc==0 & paths.NumBotBnc==0;
            assert(paths.Narr>0 && any(ray),'找不到平底等声速场的无反射直达路径。');
            delay(leg,boundary)=min(real(double(paths.delay(ray))));
            amplitude(leg,boundary)=sum(abs(double(paths.A(ray))));
        end
    end
    direct.delay_error_s=abs(delay-expected_delay);
    direct.amplitude_error_db=20*log10(amplitude.*length_m);
    assert(max(direct.delay_error_s,[],'all')<0.001,'直达时延与直线传播不符。');
    assert(max(abs(direct.amplitude_error_db),[],'all')<1,'直达振幅与球面扩展不符。');

    opt=result.params.options;
    arrival_s=sum(expected_delay,1);
    surface_sine=abs(source_z(:)-receiver_z(1))./length_m(:,1);
    bottom_sine=abs(source_z(:)-receiver_z(2))./length_m(:,2);
    strength=[10^(opt.ReverberationSurfaceMuDb/10)*prod(surface_sine.^2), ...
        10^(opt.ReverberationBottomMuDb/10)*prod(bottom_sine)];
    expected_power=pi*(1000*result.params.range_step_km)^2 * strength./prod(length_m.^2,1);
    curves=[result.surface_relative_db;result.bottom_relative_db];
    direct.curve_error_db=zeros(1,2);
    dt=opt.ReverberationTimeStepS;
    for boundary=1:2
        first_bin=find(isfinite(curves(boundary,:)),1);
        assert(abs(result.time_s(first_bin)-arrival_s(boundary))<dt+0.002, ...
            '界面混响起始时间与最短往返路径不符。');
        plateau=find(result.time_s>=arrival_s(boundary)+3*dt,1);
        direct.curve_error_db(boundary)=curves(boundary,plateau)-10*log10(expected_power(boundary));
    end
    assert(max(abs(direct.curve_error_db))<2,'首达脉冲功率与直达路径解析解不符。');
end

function check_sloped_radials(result,cfg)
    assert(max(abs(result.radial_extent_km-[0.6 0.51]))<1e-12, ...
        '径向应按最大距离或首个陆地点之前的最后已知水点截取。');
    for k=1:2
        radial=result.radials{k};
        assert(any(isfinite(radial.surface_relative_db)) && any(isfinite(radial.bottom_relative_db)));
        terrain=cfg.terrain_km_m{k};
        extent=result.radial_extent_km(k);
        expected_depth=interp1(terrain(:,1),terrain(:,2),radial.range_km,'linear');
        assert(max(abs(expected_depth-radial.bottom_depth_m))<1e-9);
        assert(all(radial.surface_receiver_depth_m>0 & ...
            radial.bottom_receiver_depth_m<radial.bottom_depth_m & ...
            radial.surface_receiver_depth_m<radial.bottom_receiver_depth_m));
        assert(abs(sum(radial.surface_cell_area_m2)-pi*(1000*extent)^2)<1e-8);
        floor_depth=interp1(terrain(:,1),terrain(:,2),extent,'linear');
        track=[terrain(terrain(:,1)<extent,:);extent floor_depth];
        r_m=1000*track(:,1);
        expected_area=pi*sum(diff(r_m.^2).*hypot(1,diff(track(:,2))./diff(r_m)));
        assert(abs(sum(radial.bottom_cell_area_m2)/expected_area-1)<1e-12);
        [folder,basename]=fileparts(radial.arrivals_files{1});
        written_bty=readmatrix(fullfile(folder,[basename '.bty']), ...
            'FileType','text','NumHeaderLines',2);
        assert(max(abs(written_bty-track),[],'all')<1e-8,'写入的地形应保留坡度并在计算边界截取。');
        env=fileread(fullfile(folder,[basename '.env']));
        expected_surface_sound_speed=cfg.ssp_m_mps{k}(1,2);
        assert(contains(env,sprintf('0.000000 %f/',expected_surface_sound_speed)), ...
            'Bellhop ENV 应采用该方位的声速剖面。');
    end
end

function check_power_accounting(result)
    surface=mean(10.^(result.surface_relative_db_by_bearing/10),1);
    bottom=mean(10.^(result.bottom_relative_db_by_bearing/10),1);
    assert(any(surface>0) && any(bottom>0));
    compare_levels(result.surface_relative_db,10*log10(surface),1e-9);
    compare_levels(result.bottom_relative_db,10*log10(bottom),1e-9);
    compare_levels(result.total_relative_db,10*log10(surface+bottom),1e-9);
end

function check_exports(result)
    folder=result.output_dir;
    mat_file=fullfile(folder,'reverberation_result.mat');
    csv_file=fullfile(folder,'reverberation_result.csv');
    png_file=fullfile(folder,'reverberation_result.png');
    assert(isfile(mat_file) && isfile(csv_file) && isfile(png_file));
    saved=load(mat_file,'result');
    assert(isequaln(saved.result,result),'MAT 导出内容须与计算结果一致。');
    exported=readtable(csv_file);
    assert(max(abs(exported.time_s(:)-result.time_s(:)))<1e-12);
    compare_levels(exported.surface_relative_db(:),result.surface_relative_db(:),1e-9);
    compare_levels(exported.bottom_relative_db(:),result.bottom_relative_db(:),1e-9);
    compare_levels(exported.total_relative_db(:),result.total_relative_db(:),1e-9);
end

function compare_levels(actual,expected,tolerance_db)
    finite=isfinite(expected);
    assert(isequal(isfinite(actual),finite) && all(actual(~finite)==-Inf), ...
        '混响曲线含无效值或非零功率时间格不一致。');
    assert(all(abs(actual(finite)-expected(finite))<=tolerance_db), ...
        '混响曲线的功率合成不符。');
end

function level=integrated_power_level(result)
    level=10*log10(sum(curve_power(result),2)*result.params.options.ReverberationTimeStepS).';
end

function change=normalized_curve_change(coarse,fine)
    reference=curve_power(fine);
    change=(sum(abs(curve_power(coarse)-reference),2)./sum(reference,2)).';
end

function power=curve_power(result)
    curves=[result.surface_relative_db;result.bottom_relative_db;result.total_relative_db];
    power=10.^(curves/10);
end
