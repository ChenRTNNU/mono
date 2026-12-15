% 三海域混响批处理。将脚本放在 mono_reverb_map_app.m 旁，直接运行。
% 依赖本项目物理内核、GEBCO、WOA、Sediment、Bellhop 和 Parallel Computing Toolbox。
% 先跑三个快速算例，再跑三个平衡算例。只并行方位，不并行算例。
% 命令窗口和 progress.log 显示进度。Ctrl+C 中断后重跑，跳过已保存的同配置算例。
runThreeSeas(fileparts(mfilename('fullpath')));

function runThreeSeas(root)
    core=fullfile(root,'Mono_Rev_code_physical');
    oldPath=path;
    restorePath=onCleanup(@() path(oldPath));
    addpath(root,core,'-begin');

    % 每行依次为文件前缀、海域、东经、北纬。各海域的两种模式使用完全相同的输入。
    sites={'xisha',   '南海西沙附近', 112, 15; ...
           'okinawa', '东海冲绳海槽', 126, 26; ...
           'luzon',   '吕宋海峡',     121, 20.5};
    modes={'quick','balanced'};
    out=fullfile(root,'output','three_seas_36');
    s=mono_reverb_map_environment('defaults','gebco');
    % 数据和程序放在其他位置时，仅需修改以下三行。
    s.database_root=root;                         % 内含 WOA 和 Sediment
    s.gebco_file=fullfile(root,'GEBCO','GEBCO_2022.nc');
    s.bellhop_executable=fullfile(fileparts(root),'windows-bin-20201102','bellhop.exe');
    s.woa_period=0;                               % WOA18 年平均
    s.tx_depth_m=100;
    s.rx_depth_m=15;
    s.options.CenterFrequencyHz=200;
    s.options.PulseDurationS=0.1;
    s.options.ReverberationTimeStepS=0.01;
    s.bearing_count=36;                           % 0 到 350 度，间隔 10 度
    s.duration_s=30;
    s.maximum_range_km=25;
    s.range_step_km=0.1;
    s.display_window_s=0.1;
    s.options.ReverberationExtendScatteringDomain=true;
    s.options.ReverberationReduceRefinement=true;
    s.options.ReverberationReuseProfiles=true;
    s.options.ReverberationKeepIntermediateRays=false;
    s.bearing_workers=4;
    s.parallel_budget_mib=8192;                   % Bellhop 临时总预算，不含最终 MAT
    s.options.ReverberationBatchLimitMiB=s.parallel_budget_mib/s.bearing_workers;
    s.options.ReverberationDiskReserveMiB=2048;

    if ~isfolder(out), mkdir(out); end
    logFile=fullfile(out,'progress.log');
    nSites=size(sites,1);
    nCases=nSites*numel(modes);
    pending=true(1,nCases);
    jobs=cell(1,nCases);
    paths=cell(1,nCases);
    report(logFile,'开始检查 %d 个算例，输出目录 %s',nCases,out);
    for i=1:nCases
        j=mod(i-1,nSites)+1;
        s.computation_mode=modes{ceil(i/nSites)};
        s.longitude=sites{j,3};
        s.latitude=sites{j,4};
        % 约 60 km × 60 km 显示范围，留出散射圆外的底图。
        dx=0.27/cosd(s.latitude);
        s.bounds_deg=[s.longitude+[-dx dx],s.latitude+[-0.27 0.27]];
        jobs{i}=s;
        paths{i}=fullfile(out,sprintf('%s_%s_%daz_%gs_%gHz.mat', ...
            sites{j,1},s.computation_mode,s.bearing_count,s.duration_s,s.options.CenterFrequencyHz));
        if isfile(paths{i})
            % 只读取小型配置，避免将大型快照载入内存。禁止覆盖不匹配的文件。
            previous=load(paths{i},'batchSettings');
            assert(isfield(previous,'batchSettings') && isequaln(previous.batchSettings,s) && ...
                ~isempty(whos('-file',paths{i},'snapshot')), ...
                '文件已存在但配置不符或缺少快照，请更换输出目录。%s',paths{i});
            pending(i)=false;
            report(logFile,'[%d/%d] 已有同配置快照，跳过 %s',i,nCases,paths{i});
        end
    end
    if ~any(pending), report(logFile,'全部快照已存在。'); return; end
    assert(isfile(s.bellhop_executable),'未找到 Bellhop，请检查 %s',s.bellhop_executable);
    assert(license('test','Distrib_Computing_Toolbox') && ~isempty(which('parpool')), ...
        '四进程计算需要 Parallel Computing Toolbox。');
    pool=gcp('nocreate');
    if isempty(pool)
        report(logFile,'正在启动 %d 个本地 MATLAB 工作进程',s.bearing_workers);
        pool=parpool('local',s.bearing_workers);
        closePool=onCleanup(@() closeOwnedPool(pool));
    end
    assert(~isa(pool,'parallel.ThreadPool') && isa(pool.Cluster,'parallel.cluster.Local') && ...
        pool.NumWorkers>=s.bearing_workers,'现有池须为至少 4 个工作进程的本地进程池。');
    done=nnz(~pending);
    failed={};
    for i=find(pending)
        j=mod(i-1,nSites)+1;
        tag=sprintf('[%d/%d] %s %s',i,nCases,sites{j,2},jobs{i}.computation_mode);
        try
            runOne(jobs{i},paths{i},logFile,tag,core);
            done=done+1;
            report(logFile,'已保存 %d/%d，%s',done,nCases,paths{i});
        catch err
            report(logFile,'%s 失败，%s',tag,getReport(err,'basic','hyperlinks','off'));
            if any(strcmp(err.identifier,{'threeSeas:Space','sonar:DiskReserve','threeSeas:Workers'}))
                rethrow(err);
            end
            failed{end+1}=tag; %#ok<AGROW>
        end
    end
    assert(isempty(failed),'以下算例未完成，请查看 progress.log 并重跑。%s',strjoin(failed,'、'));
    report(logFile,'全部完成，共 %d 个可导入 App 的 MAT。',done);
end

function runOne(s,target,logFile,tag,core)
    started=tic;
    last=tic;
    completed=0;
    folder=fileparts(target);
    disk=java.io.File(folder);
    available=floor(double(disk.getUsableSpace())/2^20)-s.options.ReverberationDiskReserveMiB;
    budget=min(s.parallel_budget_mib,available);
    assert(budget>=8*s.bearing_workers,'threeSeas:Space','扣除保留空间后不足以进行四进程计算。');
    report(logFile,'%s 正在读取环境，东经 %.3f°，北纬 %.3f°',tag,s.longitude,s.latitude);
    bathy=mono_reverb_map_environment('map',s);
    [cfg,env]=mono_reverb_map_environment('prepare',s);
    cfg.parallel_budget_mib=budget;
    report(logFile,'%s 本轮临时预算 %d MiB，每进程最多 %.1f MiB',tag,budget,budget/s.bearing_workers);
    report(logFile,'%s 水深 %.2f m，底质 %s，方位 0/%d',tag,env.source_depth_m,env.bottom_label,s.bearing_count);
    work=tempname(folder);
    tidy=onCleanup(@() removeEmptyFolder(work));
    oldDir=pwd;
    restoreDir=onCleanup(@() cd(oldDir));
    cd(core);
    result=fun_computation_RL_Main(cfg,work,@progress,@poll);
    clear restoreDir
    assert(result.execution.workers==s.bearing_workers,'threeSeas:Workers', ...
        '实际并行上限为 %d，未达到请求的 %d。',result.execution.workers,s.bearing_workers);
    assert(isequal(result.azimuth_deg(:),cfg.azimuth_deg(:)) && ...
        numel(result.radials)==s.bearing_count && strcmp(result.computation_mode,s.computation_mode) && ...
        abs(result.time_s(end)-s.duration_s)<1e-8 && abs(result.map_time_edges_s(end)-s.duration_s)<1e-8, ...
        '方位、计算模式或时长与请求不一致。');
    quality=mono_reverb_map_quality(result);
    report(logFile,'%s %d 进程，%s。正在写入快照',tag,result.execution.workers,quality.label);
    env.radial_extent_km=result.radial_extent_km;
    env.radial_extent_reference='core_scattering_extent';
    env.radial_status=result.domain_status_by_bearing;
    saveSnapshot(target,s,env,bathy,result);
    report(logFile,'%s 完成，用时 %.1f 秒',tag,toc(started));

    function progress(k,n)
        completed=k;
        report(logFile,'%s 方位 %d/%d  %5.1f%%  已用 %.1f 秒',tag,k,n,100*k/n,toc(started));
        last=tic;
    end

    function poll(message)
        if ~isempty(message)
            report(logFile,'%s %s',tag,message);
            last=tic;
        elseif toc(last)>=30
            progress(completed,s.bearing_count);
        end
    end
end

function saveSnapshot(target,s,env,bathy,result)
    % 与 MonoReverbMapApp.openResult 的 version 1 快照一致。默认显示 7 秒所在时窗。
    edges=result.map_time_edges_s;
    idx=min(numel(edges)-1,find(edges<=7+1e-9,1,'last'));
    snapshot=struct('version',1,'settings',s,'environment',env,'result',result, ...
        'bathy',bathy,'scales',mono_reverb_map_plot('scales',result), ...
        'window_indices',[idx idx],'layer','total','theme','dark','readout',[], ...
        'viewport',s.bounds_deg);
    batchSettings=s;
    partial=[tempname(fileparts(target)) '.mat'];
    clean=onCleanup(@() removePartial(partial));
    info=whos('snapshot');
    fmt='-v7';
    if info.bytes>=2^30, fmt='-v7.3'; end
    save(partial,'snapshot','batchSettings',fmt);
    assert(~isempty(whos('-file',partial,'snapshot')) && ~isfile(target),'快照缺失或目标文件已存在。');
    [ok,msg]=movefile(partial,target);
    assert(ok,'写入快照失败。%s',msg);
end

function report(logFile,format,varargin)
    line=sprintf('[%s] %s',datestr(now,'yyyy-mm-dd HH:MM:SS'),sprintf(format,varargin{:}));
    fprintf('%s\n',line);
    f=fopen(logFile,'a','n','UTF-8');
    if f~=-1
        fprintf(f,'%s\n',line);
        fclose(f);
    end
end

function removeEmptyFolder(folder)
    if isfolder(folder), rmdir(folder); end  % 仅尝试移除本次临时空目录
end

function removePartial(file)
    if isfile(file), delete(file); end
end

function closeOwnedPool(pool)
    if isvalid(pool), delete(pool); end
end
