function validate_map_mode_app(out)
% 操作实际下拉框，核查模式切换、失效提示、重算、旧文件回放和导出。
    assert(~isfolder(out));mkdir(out);
    [~,attr]=fileattrib(out);out=attr.Name;
    s=mono_reverb_map_environment('defaults');
    s.longitude=115;s.latitude=19;s.bounds_deg=[114.98 115.02 18.98 19.02];
    s.bearing_count=24;s.maximum_range_km=.6;s.duration_s=.75;s.display_window_s=.05;
    app=mono_reverb_map_app(s,'off');
    closer=onCleanup(@()delete(app));
    f=findall(app.Figure,'Tag','ReverberationMode');
    assert(isscalar(f) && strcmp(f.Value,'quick') && numel(f.Items)==2);
    app.run(out);
    assert(strcmp(app.Result.computation_mode,'quick') && ~app.Stale);
    app.saveResult(fullfile(out,'quick.mat'));
    select(f,'balanced');
    assert(app.Stale && strcmp(app.Settings.computation_mode,'balanced'));
    select(f,'quick');
    assert(~app.Stale);
    select(f,'balanced');
    app.run(out);
    assert(~app.Stale && strcmp(app.Result.computation_mode,'balanced'));
    assert(app.Result.params.options.ReverberationReduceRefinement);
    assert(app.Result.params.options.MaxAuxRaysPerRound==512);
    app.setLayer('bottom');app.selectWindow(1,2);app.setLayer('total');
    app.saveResult(fullfile(out,'balanced.mat'));
    for name={'quick','balanced'}
        tag=name{1};
        app.openResult(fullfile(out,[tag '.mat']));
        assert(strcmp(f.Value,tag) && strcmp(app.Result.computation_mode,tag) && ~app.Stale);
        file=fullfile(out,[tag '.csv']);
        app.exportCurves(file);
        data=readtable(file,'TextType','string');
        assert(all(data.computation_mode==tag) && ~any(data.boundary_sampling_checked) && ...
            ~any(data.boundary_sampling_passed) && all(data.spatial_status=="unchecked"));
        assert(numel(app.Result.radials)==24);
        app.exportFigure(fullfile(out,[tag '.png']));
        fprintf('APP_MODE %s PASS\n',tag);
    end
    legacy=load(fullfile(out,'quick.mat'));
    snapshot=legacy.snapshot;
    snapshot.settings=rmfield(snapshot.settings,'computation_mode');
    snapshot.result=rmfield(snapshot.result,{'computation_mode','boundary_sampling_checked'});
    save(fullfile(out,'legacy.mat'),'snapshot');
    app.openResult(fullfile(out,'legacy.mat'));
    assert(~isfield(app.Result,'computation_mode') && strcmp(f.Value,'quick'));
    select(f,'balanced');assert(app.Stale);
    assert(isempty(dir(fullfile(out,'**','*.ray'))));
    fprintf('MAP_MODE_APP_PASS\n');
end

function select(field,value)
    field.Value=value;
    field.ValueChangedFcn(field,[]);
    drawnow;
end
