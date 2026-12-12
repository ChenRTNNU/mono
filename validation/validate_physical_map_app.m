function validate_physical_map_app(output_root, run_bellhop)
%VALIDATE_PHYSICAL_MAP_APP 验证物理版地图分箱、扇区合成与 App 导出。
    if nargin < 2, run_bellhop = true; end
    assert(~isfolder(output_root), '请使用新的验证目录。');
    mkdir(output_root);
    root = fileparts(fileparts(mfilename('fullpath')));
    old_path = path;
    restore_path = onCleanup(@() path(old_path));
    addpath(root, fullfile(root,'Mono_Rev_code_physical'), '-begin');

    app = mono_reverb_map_app('flat','off');
    close_app = onCleanup(@() delete(app));
    settings = app.Settings;
    app.run();
    assert(strcmp(app.Result.model_revision,'physical_boundary_paths_v2'));
    assert(app.Result.boundary_sampling_passed,'默认平底场景的空间加密未达到内核阈值。');
    assert(all(app.Result.time_domain_complete) && all(app.Result.radial_extent_km==6));
    assert(all(cellfun(@(r)strcmp(r.path_quality.method,'flat_image_paths'),app.Result.radials)));
    assert_map_power(app.Result);
    fprintf('PHYSICAL_APP_DEFAULT_FLAT sampling_passed=%d gate_error_db=%.6g time_error_db=%.6g\n', ...
        app.Result.boundary_sampling_passed,app.Result.spatial_convergence.max_gate_error_db, ...
        app.Result.spatial_convergence.max_time_error_db);
    cfg = app.Result.params;
    cfg.azimuth_deg = [0 180];
    cfg.receiver_depth_m = 90;
    cfg.duration_s = 1.13;
    cfg.map_window_s = .2;
    cfg.maximum_range_km = .9;
    cfg.options.ReverberationTargetGateTimesS = [.1 .3];
    cfg.terrain_km_m = [0 180; .9 180];
    mapped = fun_computation_RL_Main(cfg,fullfile(output_root,'tail_windows'));
    assert(abs(diff(mapped.map_time_edges_s(end-1:end))-.13)<1e-12);
    assert(all(mapped.time_domain_complete));
    assert_map_power(mapped);
    cfg = rmfield(cfg,'map_window_s');
    plain = fun_computation_RL_Main(cfg,fullfile(output_root,'without_map'));
    assert(~isfield(plain,'map_time_edges_s'));
    assert(isequaln(plain.total_relative_db,mapped.total_relative_db));
    assert(isequaln(plain.surface_relative_db,mapped.surface_relative_db));
    assert(isequaln(plain.bottom_relative_db,mapped.bottom_relative_db));

    app.selectWindow(.25,1.35);
    assert(isequal(app.WindowIndices,[1 3]));
    app.setLayer('surface');
    app.setLayer('bottom');
    app.setLayer('total');
    info = app.inspect(settings.latitude+.002,settings.longitude);
    assert(strcmp(info.status,'cell') && info.total_power>0);
    assert(abs(info.total_power-info.surface_power-info.bottom_power)<eps(info.total_power)*2);
    mat = fullfile(output_root,'app_snapshot.mat');
    csv = fullfile(output_root,'app_curves.csv');
    png = fullfile(output_root,'app_map_curve.png');
    app.saveResult(mat);
    app.exportCurves(csv);
    app.exportFigure(png);
    data = readtable(csv);
    assert(height(data)==numel(app.Result.time_s) && all(data.time_domain_complete));
    assert(all(data.boundary_sampling_passed));
    assert(any(isfinite(data.surface_relative_db)) && any(isfinite(data.bottom_relative_db)));
    image = imfinfo(png);
    assert(image.Width>500 && image.Height>400);
    app.setLayer('surface');
    app.selectWindow(3,4);
    app.openResult(mat);
    assert(isequal(app.WindowIndices,[1 3]) && strcmp(app.Layer,'total'));
    assert(isequaln(app.Readout,info));
    assert_map_power(app.Result);
    fprintf('PHYSICAL_MAP_APP_FLOW_PASS\n');

    if run_bellhop
        cfg = reverberation_param();
        cfg.source_depth_m = 40;
        cfg.ssp_m_mps = [0 1500;260 1500];
        cfg.azimuth_deg = [0 180];
        cfg.terrain_km_m = {[0 200;.6 260],[0 200;.6 NaN]};
        cfg.maximum_range_km = .6;
        cfg.range_step_km = .6;
        cfg.duration_s = .65;
        cfg.map_window_s = .12;
        cfg.options.PulseDurationS = .01;
        cfg.options.ReverberationTimeStepS = .001;
        cfg.options.BeamRayCount = 1441;
        cfg.options.ReverberationAdaptiveRangeGrid = false;
        cfg.options.BottomSoundSpeedMps = 1500;
        cfg.options.BottomDensityGcm3 = 1;
        cfg.options.BottomAttenuationDbPerWavelength = 0;
        cfg.options.ReverberationBottomRoughness = 0;
        cfg.options.WaterAbsorptionModel = 'none';
        slope = fun_computation_RL_Main(cfg,fullfile(output_root,'bellhop_slope'));
        assert(slope.boundary_sampling_passed && any(isfinite(slope.bottom_relative_db)));
        assert(~isempty(slope.radials{1}.ray_files) && isempty(slope.radials{2}));
        assert(all(~slope.time_domain_complete));
        assert_map_power(slope);
        fprintf('PHYSICAL_MAP_BELLHOP_SLOPE_PASS\n');
    end
end

function assert_map_power(result)
    edges = result.map_time_edges_s;
    surface = zeros(1,numel(edges)-1);
    bottom = surface;
    for k = 1:numel(result.radials)
        radial = result.radials{k};
        if isempty(radial), continue; end
        assert(all(isfinite(radial.surface_cell_power) & radial.surface_cell_power>=0,'all'));
        assert(all(isfinite(radial.bottom_cell_power) & radial.bottom_cell_power>=0,'all'));
        surface = surface + sum(radial.surface_cell_power,1);
        bottom = bottom + sum(radial.bottom_cell_power,1);
    end
    [first,last] = ndgrid(1:numel(surface));
    windows = [first(:) last(:)];
    windows = windows(windows(:,1)<=windows(:,2),:);
    error_max = 0;
    for k = 1:size(windows,1)
        range = windows(k,1):windows(k,2);
        widths = diff(edges(range(1):range(end)+1));
        weights = widths(:)/sum(widths);
        map = [surface(range);bottom(range);surface(range)+bottom(range)]*weights;
        bins = result.time_s>edges(range(1)) & result.time_s<=edges(range(end)+1);
        curve = 10.^([result.surface_relative_db(bins);result.bottom_relative_db(bins); ...
            result.total_relative_db(bins)]/10);
        expected = mean(curve,2);
        error_max = max(error_max,max(abs(map-expected)./max(expected,realmin)));
    end
    assert(any(surface>0) && any(bottom>0) && error_max<5e-12);
    fprintf('PHYSICAL_MAP_WINDOW_POWER_PASS windows=%d max_relative_error=%.9g\n',size(windows,1),error_max);
end
