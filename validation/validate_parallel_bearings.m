function validate_parallel_bearings(out,reference)
% 使用真实 GEBCO、Bellhop 和本地进程池核对串并行、复用、回读、取消与异常。
    root=fileparts(fileparts(mfilename('fullpath')));
    old=path; restore=onCleanup(@()path(old));
    addpath(root,fullfile(root,'Mono_Rev_code_physical'),'-begin');
    if ~isfolder(out),mkdir(out);end
    [ok,d]=fileattrib(out);assert(ok);out=d.Name;
    s=mono_reverb_map_environment('defaults');
    if nargin>1
        d=load(reference,'snapshot');
        base=d.snapshot.result;
        s.rx_depth_m=100;s.bearing_workers=3;s.computation_mode='quick';
        assert(isequal([s.longitude s.latitude s.tx_depth_m s.bearing_count s.duration_s],[112 15 100 24 32]));
        cfg=mono_reverb_map_environment('prepare',s);
        t=tic;
        r=fun_computation_RL_Main(cfg,tempname(out),@(k,n)fprintf('PROGRESS %d/%d %.2fs\n',k,n,toc(t)));
        elapsed=toc(t);
        assert(r.execution.workers==3 && r.execution.batch_limit_mib*3<=512);
        compare(base,r);
        assert(isempty(dir(fullfile(out,'**','*.ray'))));
        fprintf('LONG24_EXACT seconds=%.2f workers=%d max_batch_MiB=%.3f\n', ...
            elapsed,r.execution.workers,max(cellfun(@(a)a.peak_batch_bytes,r.radials))/2^20);
        return
    end
    s.rx_depth_m=100;s.maximum_range_km=.6;s.duration_s=.75;s.display_window_s=.05;
    s.bearing_count=24;s.computation_mode='quick';
    s.options.ReverberationReuseProfiles=false;
    s.parallel_budget_mib=384;
    app=mono_reverb_map_app(s,'off');
    closeApp=onCleanup(@()delete(app));
    w=findall(app.Figure,'Tag','BearingWorkers');
    b=findall(app.Figure,'Tag','ParallelBudgetMiB');
    assert(isscalar(w)&&isscalar(b)&&w.Value==1&&b.Value==384);
    setNumber(w,3);setNumber(b,192);
    assert(app.Settings.bearing_workers==3&&app.Settings.parallel_budget_mib==192);
    timer=tic; app.run(out); first=toc(timer);
    r=app.Result;
    disp(r.execution);
    assert(r.execution.workers==3&&r.execution.batch_limit_mib==64);
    setNumber(w,1);assert(~app.Stale);
    setNumber(w,3);
    app.saveResult(fullfile(out,'parallel.mat'));
    app.openResult(fullfile(out,'parallel.mat'));
    assert(isequaln(r,app.Result)&&~app.Stale&&w.Value==3);
    fprintf('APP_PARALLEL_SAVE_PASS startup_and_run_s=%.3f\n',first);
    cfg=mono_reverb_map_environment('prepare',s);
    t=tic; serial=fun_computation_RL_Main(cfg,tempname(out)); st=toc(t);
    compare(serial,r);
    cfg.bearing_workers=3;cfg.parallel_budget_mib=192;
    t=tic; warm=fun_computation_RL_Main(cfg,tempname(out)); pt=toc(t);
    compare(serial,warm);
    fprintf('QUICK_24_EXACT serial_s=%.3f parallel_s=%.3f speedup=%.3f\n',st,pt,st/pt);
    s.computation_mode='balanced';s.bearing_count=6;
    s.options.ReverberationReuseProfiles=true;
    cfg=mono_reverb_map_environment('prepare',s);
    cfg.terrain_km_m{2}=cfg.terrain_km_m{1};
    t=tic; serial=fun_computation_RL_Main(cfg,tempname(out));st=toc(t);
    cfg.bearing_workers=2;cfg.parallel_budget_mib=48;
    t=tic; r=fun_computation_RL_Main(cfg,tempname(out));pt=toc(t);
    assert(r.execution.workers==2&&r.execution.batch_limit_mib==24&&r.reused_from_bearing_index(2)==1);
    compare(serial,r);
    fprintf('BALANCED_EXACT serial_s=%.3f parallel_s=%.3f speedup=%.3f\n',st,pt,st/pt);
    cfg.parallel_budget_mib=8;
    fallback=fun_computation_RL_Main(cfg,tempname(out));
    assert(fallback.execution.workers==1 && strcmp(fallback.execution.reason,'disk_budget'));
    compare(serial,fallback);
    fprintf('DISK_FALLBACK_EXACT\n');
    cfg.parallel_budget_mib=128;
    try
        fun_computation_RL_Main(cfg,tempname(out),@abort);
        error('test:CancelMissing','未取消');
    catch err
        assert(strcmp(err.identifier,'mono:AppCancelled'),'%s',err.message);
    end
    cfg.options.ReverberationDiskReserveMiB=1e12;
    try
        fun_computation_RL_Main(cfg,tempname(out));
        error('test:ErrorMissing','应触发磁盘保护');
    catch err
        assert(contains(getReport(err),'磁盘剩余') || strcmp(err.identifier,'sonar:DiskReserve'),'%s',getReport(err));
    end
    pool=gcp('nocreate');assert(~isempty(pool)&&pool.NumWorkers==3);
    fetchOutputs(parfevalOnAll(pool,@pwd,1));
    for ext={'.ray','.bty','.env','.prt','.console','.sbp'}
        assert(isempty(dir(fullfile(out,'**',['*' ext{1}]))),'存在残留 %s 文件',ext{1});
    end
    fprintf('CANCEL_DISK_ERROR_CLEANUP_PASS\nPARALLEL_BEARINGS_PASS\n');
end

function setNumber(field,value)
    field.Value=value; field.ValueChangedFcn(field,[]); drawnow;
end

function abort(~,~)
    error('mono:AppCancelled','主动取消测试');
end

function compare(a,b)
    for name={'azimuth_deg','surface_relative_db','bottom_relative_db','total_relative_db', ...
            'surface_relative_db_by_bearing','bottom_relative_db_by_bearing','time_domain_complete', ...
            'domain_status_by_bearing','reused_from_bearing_index','spatial_convergence', ...
            'surface_target_gate_relative_power','bottom_target_gate_relative_power','map_time_edges_s'}
        assert(isequaln(a.(name{1}),b.(name{1})),name{1});
    end
    for k=1:numel(a.radials)
        x=a.radials{k};y=b.radials{k};
        if isempty(x),assert(isempty(y));continue;end
        for name={'range_edges_km','surface_cell_power','bottom_cell_power','arrivals_count','arrivals_count_rx'}
            assert(isequaln(x.(name{1}),y.(name{1})),'%s 方位 %d',name{1},k);
        end
        for leg={'transmit','receive'}
            l=x.path_quality.(leg{1});r=y.path_quality.(leg{1});
            assert(isequaln(l.unresolved_count,r.unresolved_count)&&isequaln(l.mapped,r.mapped));
        end
    end
end
