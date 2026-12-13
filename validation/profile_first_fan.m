function profile_first_fan(out)
% Instrument a temporary kernel copy. Stop after the first complete angular
% evaluation. No spatial/angle refinement levels and no subsequent bearings.
    root=fileparts(fileparts(mfilename('fullpath')));
    src=fullfile(root,'Mono_Rev_code_physical');
    assert(~isfolder(out)); mkdir(out);
    [~,attr]=fileattrib(out); out=attr.Name;
    work=tempname(out); mkdir(work);
    cleanup=onCleanup(@()remove_copy(work,out));
    copyfile(fullfile(src,'*.m'),work);
    mkdir(fullfile(work,'private'));
    copyfile(fullfile(src,'private','*.m'),fullfile(work,'private'));
    p=fullfile(work,'private','mono_boundary_ray_paths.m');
    code=fileread(p);
    code=before(code,'    split_retries=0;',[
       "    pSeen=[]; pRead=0; pHit=0; pPoints=0; pHits=0; pIO=0; pLaunch=0; pBytes=0;"
       "    pSample=false; pCoords=cell(1,256); pWritten=false; pIndex=0;"
       "    fprintf('PROFILE_GEOM cells=%d terrain=%d rbox=%.6f step=%.6f\n',numel(ranges),size(terrain,1),rbox,effective_step);"]);
    code=before(code,'        first_ray=1;',[
       "        pFanClock=tic; pLaunch=0; pRead=0; pHit=0; pPoints=0; pHits=0; pBytes=0; pIO=0; pPrior=batch_count;"
       "        pDuplicate=nnz(ismember(requested_deg,pSeen)); pSeen=unique([pSeen,requested_deg]);"]);
    code=before(code,'            [report,retry]=launch_rays', ...
       "            pCallClock=tic;");
    code=before(code,'            if ~retry',[
       "            pLaunch=pLaunch+toc(pCallClock);"
       "            if ~retry, pBytes=pBytes+double(java.io.File(file).length()); end"
       "            pSample=~pWritten && endsWith(stem,'fold_02_08') && numel(ids)==256;"]);
    code=before(code,'                piece=read_ray_file_all(file);', ...
       "                pIndex=0;");
    code=before(code,'                if ~partial',[
       "                if pSample"
       "                    pExtra=tic; fprintf('SAMPLE_READ_S %.6f hits_s=%.6f launch_s=%.6f\n',pRead,pHit,pLaunch); probe_io(file,pCoords); pIO=toc(pExtra);"
       "                    pWritten=true; pSample=false; pCoords={};"
       "                end"]);
    code=before(code,'        if compact && option_value(opt,''ReverberationTraceBatches''', ...
       "        fprintf('PROFILE_FAN %s %d %d %d %d %d %d %.6f %.6f %.6f %.6f\n',stem,total,batch_count-pPrior,pBytes,pPoints,pHits,pDuplicate,pLaunch,pRead,pHit,toc(pFanClock)-pIO);");
    code=before(code,'        angle=fscanf(handle,', ...
       "        pReadClock=tic;");
    code=before(code,'        [hits,unclassified,exit_info]=trace_hits',[
       "        pRead=pRead+toc(pReadClock); pPoints=pPoints+counts(1);"
       "        if pSample, pIndex=pIndex+1; pCoords{pIndex}=coordinates; end"
       "        pHitClock=tic;"]);
    assert(isscalar(strfind(code,'amp_cutoff,zbox,rbox,speed_at);')));
    code=strrep(code,'amp_cutoff,zbox,rbox,speed_at);', ...
        ['amp_cutoff,zbox,rbox,speed_at);' newline '        pHit=pHit+toc(pHitClock); pHits=pHits+size(hits,1);']);
    local=fileread([mfilename('fullpath') '.m']);
    start=strfind(local,[newline 'function probe_io(file,coords)']);
    assert(isscalar(start));
    write_src(p,[code newline local(start:end)]);
    p=fullfile(work,'private','mono_select_boundary_sampling.m');
    code=before(fileread(p),'    coarse=evaluate(beam,step,''fan0'');',"    pStart=tic;");
    code=before(code,'    files=coarse.files;',[
       "    fprintf('FIRST_FAN_SECONDS %.6f\n',toc(pStart));"
       "    error('probe:Complete','First fan evaluated');"]);
    write_src(p,code);
    previous=path; path_guard=onCleanup(@()path(previous));
    addpath(work,'-begin');
    assert(strcmpi(which('fun_computation_RL_Main'),fullfile(work,'fun_computation_RL_Main.m')));
    data=load(fullfile(root,'validation','long24_20261213','prepared_default.mat'),'cfg');
    cfg=data.cfg;
    cfg.azimuth_deg=cfg.azimuth_deg(1); cfg.terrain_km_m=cfg.terrain_km_m{1};
    if iscell(cfg.ssp_m_mps),cfg.ssp_m_mps=cfg.ssp_m_mps{1};end
    assert(~cfg.options.ReverberationKeepIntermediateRays);
    cfg.options.ReverberationBatchLimitMiB=320;
    try
        fun_computation_RL_Main(cfg,fullfile(out,'scratch'));
    catch err
        if ~strcmp(err.identifier,'probe:Complete'),rethrow(err);end
        clear path_guard
        disp('PROFILE_COMPLETE');return
    end
    error('Expected the instrumentation stop');
end

function txt=before(txt,needle,lines)
    idx=strfind(txt,needle); assert(isscalar(idx),'Missing or ambiguous probe anchor %s',needle);
    txt=[txt(1:idx-1) char(join(lines,newline)) newline txt(idx:end)];
end

function write_src(p,code)
    fid=fopen(p,'w','n','UTF-8'); assert(fid>=0);
    close=onCleanup(@()fclose(fid));
    fprintf(fid,'%s',code);
end

function remove_copy(work,out)
    if strcmp(fileparts(work),out) && isfolder(work),rmdir(work,'s');end
end

function probe_io(file,coords)
    % Time a warm raw read and a lossless double-coordinate round trip.
    data=vertcat(coords{:});
    tmp=[tempname(fileparts(file)) '.bin'];
    cleanup=onCleanup(@()remove_tmp(tmp));
    t=tic; fid=fopen(file,'rb'); assert(fid>=0);
    raw=fread(fid,Inf,'*uint8'); fclose(fid); raw_s=toc(t);
    t=tic; fid=fopen(tmp,'wb'); assert(fid>=0);
    fwrite(fid,data,'double'); fclose(fid); write_s=toc(t);
    t=tic; fid=fopen(tmp,'rb'); assert(fid>=0);
    restored=fread(fid,size(data),'*double'); fclose(fid); read_s=toc(t);
    assert(isequal(typecast(data(:),'uint64'),typecast(restored(:),'uint64')));
    fprintf('IO_BYTES %d %d raw_s=%.6f write_s=%.6f read_s=%.6f\n', ...
        numel(raw),8*numel(data),raw_s,write_s,read_s);
end

function remove_tmp(p)
    f=java.io.File(p); if f.isFile(),assert(f.delete());end
end
