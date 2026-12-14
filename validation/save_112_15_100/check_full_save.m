function check_full_save(wd)
    fprintf('PID=%d\n',feature('getpid'));
    s=mono_reverb_map_environment('defaults');s.rx_depth_m=100;
    s.computation_mode='quick';
    assert(isequal([s.longitude s.latitude s.tx_depth_m s.rx_depth_m s.bearing_count s.duration_s],[112 15 100 100 24 32]));
    a=mono_reverb_map_app(s,'off');
    cleanup=onCleanup(@()delete(a));
    buttons=findall(a.Figure,'Type','uibutton');
    b=buttons(strcmp({buttons.Text},'保存 MAT'));
    assert(isscalar(b) && strcmp(b.Enable,'off'));
    stopButton=buttons(strcmp({buttons.Text},'取消计算'));
    assert(isscalar(stopButton));
    watcher=timer('ExecutionMode','fixedSpacing','Period',2,'TimerFcn',@(~,~)sample_memory(stopButton));
    timerCleanup=onCleanup(@()delete(watcher));
    start(watcher);
    mem=memory;
    fprintf('LAUNCH_MB=%.2f\n',mem.MemUsedMATLAB/2^20);
    t=tic;
    a.run(wd);drawnow
    stop(watcher);
    mem=memory;
    fprintf('RUN_DONE %.2fs MB=%.2f\n',toc(t),mem.MemUsedMATLAB/2^20);
    assert(strcmp(b.Enable,'on') && ~a.Stale);
    result=a.Result;
    assert(numel(result.radials)==24 && numel(result.time_s)==3200);
    info=whos('result');fprintf('RESULT_MB=%.2f\n',info.bytes/2^20);
    assert(info.bytes<256*2^20 && mem.MemUsedMATLAB < 5*1024^3);
    file=fullfile(wd,'map_112E_15N_100m_quick.mat');
    t=tic;a.saveResult(file);mem=memory;
    fprintf('SAVE_DONE %.2fs MB=%.2f file_MB=%.3f\n',toc(t),mem.MemUsedMATLAB/2^20,dir(file).bytes/2^20);
    t=tic;a.openResult(file);drawnow;mem=memory;
    fprintf('OPEN_DONE %.2fs MB=%.2f\n',toc(t),mem.MemUsedMATLAB/2^20);
    assert(isequaln(a.Result,result));
    assert(strcmp(b.Enable,'on'));
    q=mono_reverb_map_quality(result);
    disp(q.csv.unresolved_bearings)
    for k=1:24
        r=result.radials{k};leg=r.path_quality.transmit;
        c=leg.detail_summary;
        fprintf('BEARING %d cells=%d candidates=%d events=%d kept=%d,%d unresolved=%d\n',k,numel(r.range_km),sum(structfun(@double,c.corner_counts_before_pairing)),sum(structfun(@double,c.event_counts)),numel(leg.corner_candidates),numel(leg.branch_completeness.unresolved_events),leg.unresolved_count);
    end
    o=load(fullfile(wd,'one.mat'),'r');
    p=o.r.radials{1};v=result.radials{2};
    for name={'surface_relative_db','bottom_relative_db','arrivals_count','arrivals_count_rx','range_edges_km'}
        assert(isequaln(p.(name{1}),v.(name{1})),name{1});
    end
    for name={'surface_cell_power','bottom_cell_power'}
        assert(isequaln(p.(name{1})/24,v.(name{1})),name{1});
    end
    for name={'transmit','receive'}
        x=p.path_quality.(name{1});y=v.path_quality.(name{1});c=y.detail_summary;
        assert(numel(x.corner_candidates)==sum(structfun(@double,c.corner_counts_before_pairing)));
        assert(numel(x.branch_completeness.unresolved_events)==sum(structfun(@double,c.event_counts)));
        assert(x.unresolved_count==y.unresolved_count);
    end
    disp('OLD_NEW_BEARING_EXACT')
    disp('MAP_FULL_SAVE_PASS')
end

function sample_memory(button)
    mem=memory;
    fprintf('MEM_MiB=%.1f\n',mem.MemUsedMATLAB/2^20);
    if mem.MemUsedMATLAB>5*1024^3 && strcmp(button.Enable,'on')
        button.ButtonPushedFcn(button,[]);
        disp('CANCEL_AT_MEMORY_LIMIT')
    end
end
