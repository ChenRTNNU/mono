function summary=validate_gebco_strict_map(output_root,scenario,keep_ray_files)
%VALIDATE_GEBCO_STRICT_MAP 核验 GEBCO 北向短径向或默认 24 方位。
% 在项目根目录运行。先运行 'north'，严格验收通过后再运行 'default24'。
% 可在第三个参数传 false，启用内核对已通过抽样检查的原始声线文件清理。
    scenario=validatestring(scenario,{'north','default24'});
    assert(~isfolder(output_root) && ~isfile(output_root),'请使用新的验证目录。');
    mkdir(output_root);
    root=fileparts(fileparts(mfilename('fullpath')));
    old_path=path;
    restore_path=onCleanup(@()path(old_path));
    addpath(root,'-begin');

    settings=mono_reverb_map_environment('defaults');
    if strcmp(scenario,'north')
        settings.bearing_count=1;
        settings.maximum_range_km=.25;
        settings.duration_s=.5;
    end
    if nargin>=3
        validateattributes(keep_ray_files,{'logical'},{'scalar'});
        settings.options.ReverberationKeepIntermediateRays=keep_ray_files;
    end
    assert(strcmp(settings.mode,'gebco') && strcmp(settings.options.BoundaryUnresolvedAction,'error'));
    fprintf('GEBCO_STRICT_BEGIN scenario=%s bearings=%d requested_km=%.9g duration_s=%.9g\n', ...
        scenario,settings.bearing_count,settings.maximum_range_km,settings.duration_s);
    app=mono_reverb_map_app(settings,'off');
    close_app=onCleanup(@()delete(app));
    labels=findall(app.Figure,'Type','uilabel');
    progress_label=labels(arrayfun(@(label)ischar(label.Text) && startsWith(label.Text,'方位'),labels));
    assert(isscalar(progress_label),'未定位到 App 的方位进度。');
    last_printed=-1;
    started=tic;
    progress_timer=timer('ExecutionMode','fixedSpacing','Period',.5,'TimerFcn',@report_progress);
    close_timer=onCleanup(@()delete(progress_timer));
    start(progress_timer);
    try
        app.run();
    catch err
        stop(progress_timer);
        report_progress();
        fprintf(2,'GEBCO_STRICT_ERROR completed=%d id=%s\n',max(0,last_printed),err.identifier);
        rethrow(err);
    end
    stop(progress_timer);
    report_progress();
    clear close_timer
    result=app.Result;
    assert(strcmp(result.model_revision,'physical_boundary_paths_v2'));
    assert(strcmp(result.params.options.BoundaryUnresolvedAction,'error'));
    assert(isequal(result.azimuth_deg,(0:settings.bearing_count-1)*360/settings.bearing_count));
    assert(any(~cellfun(@isempty,result.radials)) && any(isfinite(result.total_relative_db)));

    [bearing_table,window_table,closure]=measure_gebco_map_power(result);
    writetable(bearing_table,fullfile(output_root,'bearing_quality.csv'));
    writetable(window_table,fullfile(output_root,'map_window_power.csv'));
    for k=1:height(bearing_table)
        b=bearing_table(k,:);
        fprintf(['GEBCO_BEARING bearing_deg=%.9g distance_km=%.9g status=%s cells=%d ' ...
            'ray_checked=%d ray_pass=%d spatial_checked=%d spatial_pass=%d ' ...
            'max_ray_db=%.9g spatial_gate_db=%.9g spatial_time_db=%.9g closure=%.9g\n'], ...
            b.bearing_deg,b.extent_km,b.domain_status{1},b.cells,b.ray_checked,b.ray_pass, ...
            b.spatial_checked,b.spatial_pass,max([b.density_db,b.shift_db,b.step_db]), ...
            b.spatial_gate_db,b.spatial_time_db, ...
            max([b.surface_closure,b.bottom_closure,b.total_closure]));
    end

    app.saveResult(fullfile(output_root,'app_snapshot.mat'));
    app.exportCurves(fullfile(output_root,'app_curves.csv'));
    active=bearing_table.cells>0;
    max_error=max([closure.global_error(:);closure.bearing_error(:)]);
    summary=struct('scenario',scenario,'duration_s',settings.duration_s, ...
        'elapsed_s',toc(started),'bearings',height(bearing_table),'active_bearings',nnz(active), ...
        'ray_passed_count',nnz(bearing_table.ray_pass & active), ...
        'spatial_passed_count',nnz(bearing_table.spatial_pass & active), ...
        'strict_passed',result.boundary_sampling_passed && ...
            all(bearing_table.ray_checked(active) & bearing_table.spatial_checked(active)), ...
        'coverage_complete',all(result.time_domain_complete), ...
        'checked_windows',height(window_table),'max_power_relative_error',max_error, ...
        'bellhop_executable',result.bellhop_executable,'ray_output_dir',result.output_dir);
    summary.passed=summary.strict_passed && max_error<5e-12;
    save(fullfile(output_root,'summary.mat'),'summary','closure');
    fprintf(['GEBCO_STRICT_SUMMARY scenario=%s ray_pass=%d spatial_pass=%d active=%d ' ...
        'coverage_complete=%d windows=%d max_relative_error=%.9g elapsed_s=%.9g\n'], ...
        scenario,summary.ray_passed_count,summary.spatial_passed_count,summary.active_bearings, ...
        summary.coverage_complete,summary.checked_windows,max_error,summary.elapsed_s);
    assert(summary.passed,'GEBCO 严格抽样、空间收敛或地图功率核对未通过。');
    fprintf('GEBCO_STRICT_MAP_PASS scenario=%s\n',scenario);

    function report_progress(varargin)
        tokens=regexp(progress_label.Text,'方位\s+(\d+)\s*/\s*(\d+)','tokens','once');
        if isempty(tokens), return; end
        completed=str2double(tokens{1});
        if completed<=last_printed, return; end
        last_printed=completed;
        fprintf('GEBCO_APP_PROGRESS completed=%d total=%s elapsed_s=%.1f\n', ...
            completed,tokens{2},toc(started));
    end
end
