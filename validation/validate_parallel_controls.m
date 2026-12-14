function validate_parallel_controls(out,legacy)
% 在独立 MATLAB 会话中测试实际界面回调、进程池扩容与旧快照兼容。
    assert(isempty(gcp('nocreate')),'请在无现有进程池的独立 MATLAB 会话运行。');
    s=mono_reverb_map_environment('defaults');
    s.computation_mode='quick';s.bearing_count=6;s.rx_depth_m=100;
    s.duration_s=.75;s.display_window_s=.05;s.maximum_range_km=.6;
    s.options.ReverberationReuseProfiles=false;
    app=mono_reverb_map_app(s,'off');
    release=onCleanup(@()delete(app));
    w=findall(app.Figure,'Tag','BearingWorkers');
    b=findall(app.Figure,'Tag','ParallelBudgetMiB');
    assert(w.Value==1 && b.Value==512);
    for count=[2 3]
        w.Value=count;w.ValueChangedFcn(w,[]);
        app.run(out);
        assert(app.Result.execution.workers==count && ~app.Stale);
        fprintf('APP_WORKERS_%d_PASS\n',count);
    end
    prior=app.Result;
    buttons=findall(app.Figure,'Type','uibutton');
    stopButton=buttons(strcmp({buttons.Text},'取消计算'));
    timerObj=timer('StartDelay',.8,'TimerFcn',@(~,~)stopButton.ButtonPushedFcn(stopButton,[]));
    cleanupTimer=onCleanup(@()delete(timerObj));
    start(timerObj);
    app.run(out);
    stop(timerObj);
    assert(isequaln(prior,app.Result)&&strcmp(stopButton.Enable,'off'));
    fetchOutputs(parfevalOnAll(gcp('nocreate'),@pwd,1));
    assert(isempty(dir(fullfile(out,'**','*.ray'))));
    disp('APP_CANCEL_PASS');
    if nargin>1
        app.openResult(legacy);
        assert(w.Value==1&&b.Value==512&&~app.Stale);
        disp('APP_LEGACY_IMPORT_PASS');
    end
end
