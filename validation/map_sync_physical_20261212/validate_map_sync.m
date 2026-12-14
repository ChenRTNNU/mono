function validate_map_sync(output_root)
%VALIDATE_MAP_SYNC 三项内核修复经地图环境、App、导出与回放的端到端回归。
    assert(~isfolder(output_root) && ~isfile(output_root),'须使用新的输出目录。');
    mkdir(output_root);
    [~,info] = fileattrib(output_root); output_root = info.Name;
    diary(fullfile(output_root,'regression.log'));
    stop_diary = onCleanup(@()diary('off'));
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    oldpath = path; olddir = pwd;
    restore = onCleanup(@()restore_state(oldpath,olddir));
    addpath(root,fullfile(root,'Mono_Rev_code_physical'),'-begin');
    uniform = fullfile(output_root,'uniform.csv');
    writematrix([0 1500;300 1500],uniform);

    % The positive .8-km point is closer to a land node than a water node.
    coastfile = fullfile(output_root,'coast.nc');
    make_bathy(coastfile,1.2,100-100*(-3:3)*1.2);
    s = geo_settings(coastfile,uniform);
    s.maximum_range_km = 1.2; s.range_step_km = 1.2;
    s.duration_s = .05; s.display_window_s = .02;
    s.tx_depth_m = 20; s.rx_depth_m = 20;
    s.options.PulseDurationS = .04;
    s.options.ReverberationBottomRoughness = 0;
    s.options.ReverberationBottomMuDb = -Inf;
    app = mono_reverb_map_app(s,'off');
    cleanup = onCleanup(@()delete(app));
    assert_overlay(app.Figure,[0 lat_for_test(.8)],false);
    app.run(output_root);
    r = app.Result;
    assert(strcmp(r.model_revision,'physical_boundary_paths_v2'));
    assert(abs(r.radial_extent_km-1)<1e-7 && all(r.time_domain_complete));
    assert(strcmp(r.domain_status_by_bearing{1},'coastal_depth_cutoff'));
    lat = @(km)rad2deg(km/6371.0088);
    wet = app.inspect(lat(.8),0); dry = app.inspect(lat(1.1),0);
    assert(strcmp(wet.status,'cell') && strcmp(dry.status,'land'));
    assert(wet.bottom_depth_m>0 && wet.range_edges_km(2)<=1);
    assert_overlay(app.Figure,[0 lat(.8)],false);
    assert_overlay(app.Figure,[0 lat(1.1)],true);
    check_power(r);
    app.selectWindow(0,.05); app.setLayer('surface');
    app.inspect(lat(.8),0);
    app.saveResult(fullfile(output_root,'coast_snapshot.mat'));
    app.exportCurves(fullfile(output_root,'coast_curves.csv'));
    app.exportFigure(fullfile(output_root,'coast_map.png'));
    app.openResult(fullfile(output_root,'coast_snapshot.mat'));
    assert(isequal(app.WindowIndices,[1 3]) && strcmp(app.Layer,'surface'));
    assert(strcmp(app.Readout.status,'cell'));
    csv = readtable(fullfile(output_root,'coast_curves.csv'));
    assert(all(csv.time_domain_complete) && all(csv.spatial_checked));
    assert(all(strcmp(csv.scattering_domain_status,'coastal_depth_cutoff')));
    assert(all(isfinite(csv.spatial_max_surface_time_error_db)));
    fprintf('PASS coast retained wet interval, land mask, point lookup, MAT/CSV/PNG replay\n');
    clear cleanup

    % NaN is never bridged to known nodes on the far side of a gap.
    missingfile = fullfile(output_root,'missing.nc');
    make_bathy(missingfile,1.2,[100 100 100 100 100 NaN 100]);
    s = geo_settings(missingfile,uniform);
    s.maximum_range_km = 3; s.range_step_km = 1.2;
    s.duration_s = 1.8; s.display_window_s = .4;
    s.options.PulseDurationS = .2;
    s.options.ReverberationBottomRoughness = 0;
    app = mono_reverb_map_app(s,'off');
    cleanup = onCleanup(@()delete(app));
    app.run(output_root); r = app.Result;
    assert(strcmp(r.domain_status_by_bearing{1},'missing_outer_bathymetry'));
    assert(r.radial_extent_km<2.4 && ~all(r.time_domain_complete));
    q = app.inspect(lat(1.8),0); assert(strcmp(q.status,'missing'));
    assert_overlay(app.Figure,[0 lat(1.8)],true);
    check_power(r);
    app.exportCurves(fullfile(output_root,'missing_curves.csv'));
    csv = readtable(fullfile(output_root,'missing_curves.csv'));
    assert(any(~csv.time_domain_complete));
    assert(all(strcmp(csv.scattering_domain_status,'missing_outer_bathymetry')));
    fprintf('PASS missing gap stops domain and exports partial coverage\n');
    clear cleanup

    % A .2-s receive record contains no complete .5-s pulse gate.
    slopefile = fullfile(output_root,'slope.nc');
    make_bathy(slopefile,.05,180+10*(-3:3)*.05);
    s = geo_settings(slopefile,uniform);
    s.maximum_range_km = .15; s.range_step_km = .15;
    s.tx_depth_m = 100; s.rx_depth_m = 100;
    s.duration_s = .2; s.display_window_s = .04;
    s.options.PulseDurationS = .5;
    s.options.ReverberationTimeStepS = .001;
    s.options.ReverberationBottomRoughness = 0;
    s.options.ReverberationSurfaceMuDb = -Inf;
    app = mono_reverb_map_app(s,'off');
    cleanup = onCleanup(@()delete(app));
    % 临时同名入口若被选中即报错，无需保留已弃用的计算核心。
    shadow=tempname(output_root);
    mkdir(shadow);
    stub=fullfile(shadow,'fun_computation_RL_Main.m');
    fid=fopen(stub,'wt');assert(fid>=0);
    fprintf(fid,'function r=fun_computation_RL_Main(varargin)\nerror(''test:WrongKernel'',''Wrong kernel'');\nend\n');
    fclose(fid);
    removeStub=onCleanup(@()delete(stub));
    cd(shadow);
    relative_output = '..';
    beforepath = path; beforedir = pwd;
    app.run(relative_output);
    assert(strcmp(path,beforepath) && strcmp(pwd,beforedir));
    assert(startsWith(app.Result.output_dir,output_root));
    cd(root);
    clear removeStub
    rmdir(shadow);
    r = app.Result;
    assert(isempty(r.target_gate_start_s));
    assert(r.spatial_convergence.checked && r.spatial_convergence.converged);
    assert(r.spatial_convergence.surface_time_converged && r.spatial_convergence.bottom_time_converged && ...
        r.spatial_convergence.total_time_converged);
    assert(isnan(r.spatial_convergence.max_gate_error_db));
    check_power(r);
    app.exportCurves(fullfile(output_root,'short_slope_curves.csv'));
    csv = readtable(fullfile(output_root,'short_slope_curves.csv'));
    assert(all(csv.spatial_gate_checked==0) && all(csv.spatial_bottom_time_converged==1));
    assert(all(isnan(csv.spatial_max_gate_error_db)));
    fprintf('PASS no-gate Bellhop short window: time error %.9g dB, physical path restored\n', ...
        r.spatial_convergence.max_time_error_db);
    clear cleanup

    s = mono_reverb_map_environment('defaults','flat');
    s.bearing_count = 2; s.maximum_range_km = .15; s.range_step_km = .15;
    s.duration_s = .2; s.display_window_s = .1;
    s.options.PulseDurationS = .2; s.options.ReverberationTimeStepS = .05;
    s.options.WaterAbsorptionModel = 'none';
    s.options.ReverberationBottomRoughness = .005;
    app = mono_reverb_map_app(s,'off');
    cleanup = onCleanup(@()delete(app));
    app.run(output_root); narrow = app.Result;
    assert(narrow.boundary_sampling_passed);
    check_power(narrow);
    app.saveResult(fullfile(output_root,'narrow_snapshot.mat'));
    app.exportCurves(fullfile(output_root,'narrow_curves.csv'));
    clear cleanup
    s.options.ReverberationAdaptiveRangeGrid = false; s.range_step_km = .00005;
    fine = mono_reverb_map_app(s,'off'); cleanup = onCleanup(@()delete(fine));
    fine.run(output_root);
    error = 10*log10(narrow.total_target_gate_relative_power/fine.Result.total_target_gate_relative_power);
    assert(abs(error)<.03);
    fine.exportCurves(fullfile(output_root,'fixed_curves.csv'));
    csv = readtable(fullfile(output_root,'fixed_curves.csv'));
    assert(all(csv.spatial_checked==0) && all(csv.spatial_converged==0));
    assert(all(csv.boundary_sampling_passed));
    fprintf('PASS narrow rough peak vs .05-m fixed grid: %.9g dB\n',error);
    clear cleanup

    for roughness = [1e-7 .0003]
        s.options.ReverberationAdaptiveRangeGrid = true; s.range_step_km = .15;
        s.options.ReverberationBottomRoughness = roughness;
        app = mono_reverb_map_app(s,'off'); cleanup = onCleanup(@()delete(app));
        app.run(output_root);
        assert(~app.Result.boundary_sampling_passed && ~app.Result.spatial_convergence.converged);
        quality = mono_reverb_map_quality(app.Result);
        if roughness==1e-7
            assert(quality.csv.spatial_resolution_budget_limited==1);
        else
            assert(~app.Result.spatial_convergence.checked);
            assert(quality.csv.spatial_comparison_budget_limited==1);
        end
        assert(contains(quality.label,'预算不足'));
        app.saveResult(fullfile(output_root,sprintf('budget_%g.mat',roughness)));
        app.openResult(fullfile(output_root,sprintf('budget_%g.mat',roughness)));
        assert_label(app.Figure,'预算不足');
        app.exportCurves(fullfile(output_root,sprintf('budget_%g.csv',roughness)));
        check_power(app.Result);
        fprintf('PASS budget diagnosis s=%g: %s\n',roughness,quality.label);
        clear cleanup
    end

    % Legacy v1 snapshots retain their data while absent diagnostics stay unknown.
    contents = load(fullfile(output_root,'narrow_snapshot.mat'));
    snapshot = contents.snapshot;
    snapshot.result = rmfield(snapshot.result,'spatial_convergence');
    for k=1:numel(snapshot.result.radials)
        snapshot.result.radials{k} = rmfield(snapshot.result.radials{k},{'spatial_convergence','spatial_grid_info'});
    end
    save(fullfile(output_root,'legacy_snapshot.mat'),'snapshot');
    app = mono_reverb_map_app(s,'off'); cleanup = onCleanup(@()delete(app));
    app.openResult(fullfile(output_root,'legacy_snapshot.mat'));
    app.exportCurves(fullfile(output_root,'legacy_curves.csv'));
    csv = readtable(fullfile(output_root,'legacy_curves.csv'));
    assert(all(isnan(csv.spatial_checked)) && all(isnan(csv.spatial_resolution_budget_limited)));
    assert(isequal(app.Result.total_relative_db,narrow.total_relative_db));
    assert_label(app.Figure,'状态未记录');
    old = narrow; old.spatial_convergence.checked=false; old.spatial_convergence.converged=true;
    old.spatial_convergence.max_time_error_db=0; old.spatial_convergence.max_gate_error_db=0;
    quality = mono_reverb_map_quality(old);
    assert(quality.csv.spatial_converged==0 && contains(quality.label,'未检查'));
    assert(isnan(quality.csv.spatial_max_time_error_db) && isnan(quality.csv.spatial_max_gate_error_db));
    gate = narrow; gate.spatial_convergence.surface_time_converged=false;
    quality = mono_reverb_map_quality(gate);
    assert(contains(quality.label,'目标门判据通过') && contains(quality.label,'海面逐格未通过'));
    exhausted = narrow;
    exhausted.params.options.ReverberationMaxSpatialRefinements=1;
    for k=1:numel(exhausted.radials)
        exhausted.radials{k}.spatial_grid_info.cell_count=7000;
        exhausted.radials{k}.range_km=zeros(1,14000);
        exhausted.radials{k}.spatial_convergence.converged=false;
    end
    quality=mono_reverb_map_quality(exhausted);
    assert(quality.csv.spatial_comparison_budget_limited==0);
    fprintf('PASS legacy MAT unknown states, unchecked historical pass, gate-only diagnostic\n');
    fprintf('ALL MAP SYNC REGRESSIONS PASSED\nOutput %s\n',output_root);
end

function latitude = lat_for_test(km)
    latitude=rad2deg(km/6371.0088);
end

function s = geo_settings(file,ssp)
    s = mono_reverb_map_environment('defaults');
    s.longitude=0; s.latitude=0; s.bounds_deg=[-.04 .04 -.04 .04];
    s.gebco_file=file; s.ssp_file=ssp; s.bottom_override=[1600 1.6 1.6];
    s.bearing_count=1; s.options.WaterAbsorptionModel='none';
    s.options.ReverberationKeepIntermediateRays=false;
    s.options.ReverberationDiscardParsedRays=true;
end

function make_bathy(file,spacing_km,depth)
    x = rad2deg((-3:3)*spacing_km/6371.0088);
    nccreate(file,'lon','Dimensions',{'lon',7}); ncwrite(file,'lon',x);
    nccreate(file,'lat','Dimensions',{'lat',7}); ncwrite(file,'lat',x);
    nccreate(file,'elevation','Dimensions',{'lon',7,'lat',7});
    ncwrite(file,'elevation',-repmat(depth,7,1));
end

function check_power(r)
    edges = r.map_time_edges_s; dt=r.params.options.ReverberationTimeStepS;
    maps=zeros(2,numel(edges)-1);
    for k=1:numel(r.radials)
        radial=r.radials{k}; if isempty(radial), continue; end
        maps=maps+[sum(radial.surface_cell_power,1);sum(radial.bottom_cell_power,1)];
    end
    maps(3,:)=sum(maps,1);
    curve=10.^([r.surface_relative_db;r.bottom_relative_db;r.total_relative_db]/10);
    max_error=0;
    for first=1:numel(edges)-1
        for last=first:numel(edges)-1
            weights=diff(edges(first:last+1)); weights=weights(:)/sum(weights);
            actual=maps(:,first:last)*weights;
            expected=mean(curve(:,round(edges(first)/dt)+1:round(edges(last+1)/dt)),2);
            max_error=max(max_error,max(abs(actual-expected)./max(expected,realmin)));
        end
    end
    assert(max_error<5e-12);
    fprintf('MAP POWER closure %.9g\n',max_error);
end

function assert_label(fig,part)
    labels=findall(fig,'Type','uilabel');
    assert(any(arrayfun(@(x)ischar(x.Text) && contains(x.Text,part),labels)));
end

function assert_overlay(fig,point,expected)
    overlays=findall(fig,'Type','patch','Tag','terrain_overlay');
    covered=false;
    for k=1:numel(overlays)
        v=overlays(k).Vertices; faces=overlays(k).Faces;
        for j=1:size(faces,1)
            p=v(faces(j,isfinite(faces(j,:))),:);
            covered=covered || inpolygon(point(1),point(2),p(:,1),p(:,2));
        end
    end
    assert(covered==expected,'地形覆盖层与近岸/缺测判定不一致。');
end

function restore_state(oldpath,olddir)
    cd(olddir); path(oldpath);
end
