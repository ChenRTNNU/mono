function [radials,converged,gate_err,time_err,info]=mono_parallel_bearings(jobs,reuse,requested,budget,progress,poll)
% 仅调度固定采样的独立方位。客户端持有回调和最终数组，最多保留一轮任务。
    n=numel(jobs);
    radials=cell(n,1);
    converged=false(1,n);
    [gate_err,time_err]=deal(NaN(1,n));
    indices=find(~cellfun(@isempty,jobs));
    info=struct('requested',requested,'workers',1,'reason','single_profile','batch_limit_mib',NaN);
    per_process=320;
    if ~isempty(indices)
        opt=jobs{indices(1)}{7};
        if isfield(opt,'ReverberationBatchLimitMiB'), per_process=opt.ReverberationBatchLimitMiB; end
        validateattributes(per_process,{'numeric'},{'real','finite','scalar','positive'});
    end
    pool=[];
    if numel(indices)>1
        % 为单条长轨迹及输入文件留出空间。各进程共享用户设置的总预算。
        limit=min([double(requested),numel(indices),max(1,floor(double(budget)/8))]);
        info.reason='disk_budget';
        if limit>1
            if ~isempty(poll), poll('正在准备本地 MATLAB 进程池'); end
            [pool,info.reason]=local_pool(limit);
            if ~isempty(poll), poll(''); end
        end
        if ~isempty(pool)
            info.workers=min(limit,pool.NumWorkers);
        end
    end
    info.batch_limit_mib=min(double(per_process),double(budget)/info.workers);
    if info.workers==1
        if ~isempty(poll), poll('本次使用串行计算'); end
        for k=1:n
            if ~isempty(poll), poll(''); end
            if ~isempty(jobs{k})
                args=jobs{k};
                args{7}.ReverberationBatchLimitMiB=info.batch_limit_mib;
                [radials{k},converged(k),gate_err(k),time_err(k)]=mono_solve_bearing(args);
            end
            if ~isempty(progress), progress(k,n); end
        end
        return
    end

    core=fileparts(fileparts(mfilename('fullpath')));
    % 复用由其他工程启动、未继承客户端搜索路径的本地进程池。
    fetchOutputs(parfevalOnAll(pool,@addpath,0,core,'-begin'));
    if ~isempty(poll), poll(sprintf('正在并行计算，最多同时计算 %d 个方位',info.workers)); end
    done=n-numel(indices)-nnz(reuse);
    if done>0 && ~isempty(progress), progress(done,n); end
    pending=parallel.FevalFuture.empty(1,0);
    order=[];
    next=1;
    % 每个清理对象只捕获自己的任务句柄，异常或取消时不影响其他任务。
    guards={};
    while next<=numel(indices) || ~isempty(pending)
        while next<=numel(indices) && numel(pending)<info.workers
            k=indices(next);
            args=jobs{k};
            args{7}.ReverberationBatchLimitMiB=info.batch_limit_mib;
            task=parfeval(pool,@mono_solve_bearing,4,args);
            guards{end+1}=onCleanup(@()stop_pending(task)); %#ok<AGROW>
            pending(end+1)=task; %#ok<AGROW>
            order(end+1)=k; %#ok<AGROW>
            next=next+1;
        end
        [slot,radial,accepted,g,t]=fetchNext(pending,0.25);
        if isempty(slot) || slot==0
            if ~isempty(poll), poll(''); end
            continue
        end
        k=order(slot);
        guards(slot)=[]; %#ok<AGROW>
        pending(slot)=[];
        order(slot)=[]; %#ok<AGROW>
        radials{k}=radial;
        converged(k)=accepted;
        gate_err(k)=g;
        time_err(k)=t;
        done=done+1+nnz(reuse==k);
        if ~isempty(progress), progress(done,n); end
    end
    assert(done==n,'mono:ParallelCount','并行结果未覆盖全部方位。');

end

function stop_pending(task)
    if isempty(task) || ~isvalid(task), return; end
    try
        if strcmp(task.State,'finished'), return; end
    catch
        return
    end
    try
        cancel(task);
    catch
    end
    try
        wait(task,'finished',5);
    catch
    end
end

function [pool,reason]=local_pool(limit)
    persistent owned
    pool=[];
    reason='pool_unavailable';
    try
        if ~license('test','Distrib_Computing_Toolbox') || isempty(which('parpool'))
            warning('mono:ParallelUnavailable','未找到 Parallel Computing Toolbox，使用串行计算。');
            return
        end
        candidate=gcp('nocreate');
        % 仅当本入口创建的池空闲、且使用者提高了并发上限时才扩容。
        % 用户预先启动的池由用户管理，即使较小也不关闭。
        if ~isempty(candidate) && ~isempty(owned) && isvalid(owned) && isequal(owned,candidate) ...
                && candidate.NumWorkers<min(limit,candidate.Cluster.NumWorkers) ...
                && isempty(candidate.FevalQueue.RunningFutures) && isempty(candidate.FevalQueue.QueuedFutures)
            delete(candidate);
            owned=[];
            candidate=[];
        end
        if isempty(candidate)
            cluster=parcluster('local');
            count=min(limit,cluster.NumWorkers);
            if count<2, return; end
            candidate=parpool(cluster,count);
            owned=candidate;
        end
        if isa(candidate,'parallel.ThreadPool') || ~isa(candidate.Cluster,'parallel.cluster.Local')
            warning('mono:ParallelPool','需要本地进程池。保留已有池并改用串行计算。');
            return
        end
        if candidate.NumWorkers<2, return; end
        pool=candidate;
        reason='local_processes';
    catch err
        warning('mono:ParallelUnavailable','无法启动本地进程池，改用串行计算。%s',err.message);
    end
end
