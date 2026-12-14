function validate_map_default_app(out,reference)
% 由实际 App 完成默认 24 方位长时计算，与核心程序保存的线性功率逐项核对。
    assert(~isfolder(out));mkdir(out);
    d=load(reference);
    app=mono_reverb_map_app('gebco','off');
    cleanup=onCleanup(@()delete(app));
    timer=tic;
    app.run(out);
    fprintf('APP_DEFAULT_SECONDS %.3f\n',toc(timer));
    r=app.Result;
    assert(strcmp(r.computation_mode,'quick') && numel(r.radials)==24);
    assert(isequal(d.coverage,r.time_domain_complete) && isequal(d.domain,r.domain_status_by_bearing));
    assert(isequal(d.y,10.^([r.surface_relative_db;r.bottom_relative_db]/10)));
    for k=1:24
        a=r.radials{k};
        assert(isequal(d.values{k},cat(3,a.surface_cell_power,a.bottom_cell_power)));
    end
    file=fullfile(out,'default.csv');
    app.exportCurves(file);
    t=readtable(file,'TextType','string');
    q=mono_reverb_map_quality(r);
    assert(contains(q.label,'后为零') && all(t.computation_mode=="quick"));
    last=find(d.y(2,:)>0,1,'last');
    assert(all(t.bottom_last_nonzero_s==r.time_s(last)));
    assert(isequal(logical(t.time_domain_complete),d.coverage(:)));
    app.selectWindow(5,5.5);
    app.exportFigure(fullfile(out,'default.png'));
    app.setLayer('bottom');app.selectWindow(12,12.5);
    app.selectWindow(20,20.5);app.setLayer('total');
    assert(isempty(dir(fullfile(out,'**','*.ray'))));
    fprintf('MAP_DEFAULT_APP_PASS\n');
end
