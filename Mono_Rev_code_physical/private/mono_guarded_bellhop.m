function [bytes,split]=mono_guarded_bellhop(folder,stem,exe,opt,can_split)
% Monitor the one child owned by this launch. No shell or background jobs.
% Limits are sampled, not a filesystem quota. Keep headroom for a final burst.
    reserve=2048; cap=2048;
    if isfield(opt,'ReverberationDiskReserveMiB'), reserve=opt.ReverberationDiskReserveMiB; end
    if isfield(opt,'ReverberationBatchLimitMiB'), cap=opt.ReverberationBatchLimitMiB; end
    validateattributes(reserve,{'numeric'},{'scalar','real','positive','finite'});
    validateattributes(cap,{'numeric'},{'scalar','real','positive','finite'});
    assert(~isempty(regexp(stem,'^[A-Za-z0-9_.-]+$','once')),'sonar:BellhopCaseName','非法文件名。');
    root=java.io.File(folder);
    extensions={'.env','.bty','.sbp','.prt','.ray','.console'};
    files=cellfun(@(s)java.io.File(folder,[stem s]),extensions,'UniformOutput',false);
    split=false;
    bytes=check_space(root,files,reserve);
    if bytes>cap*2^20
        split=retry_smaller(bytes,cap,can_split,stem);
        return
    end
    args=javaArray('java.lang.String',2);
    args(1)=java.lang.String(exe); args(2)=java.lang.String(stem);
    builder=java.lang.ProcessBuilder(args);
    builder.directory(root);
    builder.redirectErrorStream(true);
    builder.redirectOutput(files{end});
    process=builder.start();
    stop=onCleanup(@()stop_child(process));
    while ~process.waitFor(int64(100),java.util.concurrent.TimeUnit.MILLISECONDS)
        bytes=check_space(root,files,reserve);
        if bytes>cap*2^20*(1-0.15*can_split)
            stop_child(process);
            bytes=check_space(root,files,reserve);
            split=retry_smaller(bytes,cap,can_split,stem);
            return
        end
    end
    bytes=check_space(root,files,reserve);
    if bytes>cap*2^20
        split=retry_smaller(bytes,cap,can_split,stem);
        return
    end
    status=process.exitValue();
    if status~=0
        handle=fopen(fullfile(folder,[stem '.console']),'rt');
        msg='';
        if handle>=0
            closer=onCleanup(@()fclose(handle));
            msg=fread(handle,4096,'*char').';
        end
        error('sonar:BellhopFailed','Bellhop %s 退出码 %d。%s',stem,status,msg);
    end
end

function bytes=check_space(root,files,reserve)
    left=double(root.getUsableSpace())/2^20;
    assert(left>=reserve,'sonar:DiskReserve', ...
        '磁盘剩余 %.1f MiB，低于保留空间 %.1f MiB，已停止计算。',left,reserve);
    bytes=0;
    for k=1:numel(files), bytes=bytes+double(files{k}.length()); end
end

function split=retry_smaller(bytes,cap,can_split,stem)
    assert(can_split,'sonar:RayBatchLimit', ...
        'Bellhop %s 单条声线及输入文件已达到 %.3f MiB，超过单批 %.3f MiB 限制，无法继续拆分。', ...
        stem,bytes/2^20,cap);
    split=true;
end

function stop_child(process)
    if process.isAlive()
        process.destroyForcibly();
        process.waitFor();
    end
end
