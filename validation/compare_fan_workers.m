function compare_fan_workers(out)
% Small scheduling benchmark using a captured list of 256 real refinement angles.
% No full fan evaluation. Only launch, parse and reconstruct hits.
    root=fileparts(fileparts(mfilename('fullpath')));
    input=fullfile(root,'validation','long24_20261213');
    data=load(fullfile(input,'prepared_default.mat'),'cfg');
    cfg=data.cfg;
    cfg.azimuth_deg=cfg.azimuth_deg(1); cfg.terrain_km_m=cfg.terrain_km_m{1};
    if iscell(cfg.ssp_m_mps), cfg.ssp_m_mps=cfg.ssp_m_mps{1};end
    cfg.options.ReverberationBatchLimitMiB=320;
    assert(~cfg.options.ReverberationKeepIntermediateRays);
    angles=readmatrix(fullfile(fileparts(mfilename('fullpath')),'profile_angles_deg.csv'));
    assert(numel(angles)==256 && all(diff(angles)>0));
    assert(~isfolder(out) && isempty(gcp('nocreate')));
    mkdir(out); [~,info]=fileattrib(out); out=info.Name;
    src=fullfile(root,'Mono_Rev_code_physical');
    work=tempname(out); mkdir(work);
    cleanup=onCleanup(@()remove_copy(work,out));
    copyfile(fullfile(src,'*.m'),work);
    mkdir(fullfile(work,'private'));
    copyfile(fullfile(src,'private','*.m'),fullfile(work,'private'));
    file=fullfile(work,'private','mono_boundary_ray_paths.m');
    code=fileread(file);
    needle='[rays,primary_limit]=trace_fan(name,beam);';
    assert(isscalar(strfind(code,needle)));
    replacement=join(["[rays,primary_limit]=trace_fan(name,opt.ProbeAngles);"
        "    assert(~primary_limit && batch_count==1);"
        "    opt.Capture(rays);"
        "    error('probe:Captured','Isolated trace complete');"],newline);
    fid=fopen(file,'w','n','UTF-8');assert(fid>=0);
    fprintf(fid,'%s',strrep(code,needle,char(replacement)));fclose(fid);
    cluster=parcluster('local');
    cluster.JobStorageLocation=out;
    start=tic;
    pool=parpool(cluster,3,'AutoAddClientPath',true);
    shutdown=onCleanup(@()delete(pool));
    fprintf('POOL_START_S %.4f\n',toc(start));
    previous=path; paths=onCleanup(@()path(previous));
    addpath(work,'-begin');
    run_one(cfg,angles(1:4),out,work);
    cold=parfevalOnAll(pool,@run_one,1,cfg,angles(1:4),out,work);
    fetchOutputs(cold);
    timer=tic;
    reference=run_one(cfg,angles,out,work);
    fprintf('UNSPLIT_S %.6f\n',toc(timer));
    for workers=[1 3 3 1]
        pieces=cell(1,3);
        timer=tic;
        if workers==1
            for k=1:3
                pieces{k}=run_one(cfg,angles(chunk(k)),out,work);
            end
        else
            parfor k=1:3
                pieces{k}=run_one(cfg,angles(chunk(k)),out,work);
            end
        end
        rays=[pieces{:}];
        elapsed=toc(timer);
        assert(isequaln(rays,reference) && numel(rays)==256);
        fprintf('WORKERS %d seconds=%.6f rays=%d hits=%d exact=1\n',workers,elapsed, ...
            numel(rays),sum(arrayfun(@(r)size(r.hits,1),rays)));
    end
    clear shutdown
    clear paths
    disp('COMPARE_WORKERS_PASS')
end

function idx=chunk(k)
    idx=(floor((k-1)*256/3)+1):floor(k*256/3);
end

function rays=run_one(cfg,angles,out,work)
    addpath(work,'-begin');
    assert(strcmpi(which('fun_computation_RL_Main'),fullfile(work,'fun_computation_RL_Main.m')));
    cfg.options.ProbeAngles=angles(:).';
    cfg.options.Capture=@capture;
    directory=tempname(out);
    previous=pwd;
    rays=[];
    try
        fun_computation_RL_Main(cfg,directory);
    catch err
        if ~strcmp(err.identifier,'probe:Captured'), rethrow(err);end
        assert(numel(rays)==numel(angles));
        cd(previous);
        assert(isempty(dir(fullfile(directory,'*.ray'))));
        return
    end
    error('Missing early exit');
    function capture(values)
        rays=values;
    end
end

function remove_copy(work,out)
    if strcmp(fileparts(work),out) && isfolder(work),rmdir(work,'s');end
end
