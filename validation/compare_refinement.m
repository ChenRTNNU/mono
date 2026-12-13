function compare_refinement(out,aux,range_km,single_pass)
% Single-bearing ablation. Capture native intermediate solutions BEFORE
% acceptance; never turn an unchecked solution into a successful result.
    root=fileparts(fileparts(mfilename('fullpath')));
    src=fullfile(root,'Mono_Rev_code_physical');
    if ~isfolder(out),mkdir(out);end
    [~,info]=fileattrib(out);out=info.Name;
    if nargin<4, single_pass=false; end
    if aux, tag='full';else,tag='primary';end
    if single_pass
        if aux,tag='no_refine';else,tag='neither';end
    end
    run=fullfile(out,tag);
    assert(~isfolder(run) && ~isfile([run '.mat']));
    previous=path; work=tempname(out); mkdir(work);
    restore=onCleanup(@()cleanup(work,out,previous));
    addpath(root,'-begin');
    s=mono_reverb_map_environment('defaults');
    s.bearing_count=1; s.maximum_range_km=.25; s.duration_s=.5;
    s.display_window_s=.05;
    long_test=nargin>=3;
    if long_test
        validateattributes(range_km,{'numeric'},{'scalar','positive','finite'});
        s.maximum_range_km=range_km;
        env=mono_reverb_map_environment('preview',s);
        speed=max(env.ssp_m_mps(:,2));
        s.duration_s=floor(2000*range_km/speed/s.display_window_s)*s.display_window_s;
        % Use warn to measure a failed solution without changing any tolerance.
        s.options.BoundaryUnresolvedAction='warn';
        cfg=mono_reverb_map_environment('prepare',s,env);
        fprintf('CASE %s radius_km=%g duration_s=%.3f max_c=%.7f\n',tag,range_km,s.duration_s,speed);
    else
        cfg=mono_reverb_map_environment('prepare',s,[]);
    end
    assert(~cfg.options.ReverberationKeepIntermediateRays);
    cfg.options.ReverberationBatchLimitMiB=320;
    cfg.options.ReverberationTraceBatches=true;
    copyfile(fullfile(src,'*.m'),work);
    mkdir(fullfile(work,'private'));
    copyfile(fullfile(src,'private','*.m'),fullfile(work,'private'));
    if ~aux
        cfg.options.AutoExtendNearVertical=false;
        cfg.options.MaxTransitionRefinementRounds=0;
        cfg.options.MaxFoldRefinementRounds=0;
        cfg.options.EnableNonlinearBracketRefinement=false;
        cfg.options.BoundaryUnresolvedAction='warn';
        % Retain the two original nodes. Never interpolate across a corner.
        f=fullfile(work,'private','mono_refine_boundary_corners.m');
        modify(f,'    files={};',"    files={}; return");
    end
    f=fullfile(work,'fun_computation_RL_TimeAngle_ForMon2.m');
    modify(f,'        trace_settings=settings;', ...
        "        probeTimer=tic; trace_settings=settings;");
    if single_pass
        assert(long_test);
        cfg.options.ReverberationMaxSpatialRefinements=0;
        selector=fullfile(work,'private','mono_select_boundary_sampling.m');
        modify(selector,'    files=coarse.files;',join([
            "    files=coarse.files; chosen=coarse;"
            "    quality=struct('method','unchecked_primary_fan','accepted',false,'history',[], ..."
            "        'final_beam_count',coarse.beam_count,'final_ray_step_m',coarse.ray_step_m);"
            "    return"],newline));
        modify(f,'            if ~quality.accepted', ...
            "            if ~quality.accepted && ~strcmp(quality.method,'unchecked_primary_fan')");
    else
        modify(f,'            if ~quality.accepted',join([
            "            opt.ProbeQuality(base,quality);"
            "            if ~quality.accepted"],newline));
    end
    needle="'beam_count',fan(4),'ray_step_m',step,'files',{ray_files});";
    modify(f,char(needle),join([needle
        "        slim=rmfield(sample,{'transmit','receive','files'});"
        "        slim.unresolved=src.unresolved_count;"
        "        slim.extra_groups=numel(ray_files)-1;"
        "        slim.n_rays=src.ray_count;"
        "        slim.peak=src.peak_batch_bytes;"
        "        slim.edges=edges/1000;"
        "        slim.elapsed=toc(probeTimer);"
        "        opt.ProbeCollect(base,label,slim);"],newline));
    addpath(work,'-begin');
    assert(strcmpi(which('fun_computation_RL_Main'),fullfile(work,'fun_computation_RL_Main.m')));
    samples=struct();checks=struct();
    cfg.options.ProbeCollect=@collect;
    cfg.options.ProbeQuality=@capture_quality;
    timer=tic;
    result=fun_computation_RL_Main(cfg,run);
    elapsed=toc(timer);
    cfg.options=rmfield(cfg.options,{'ProbeCollect','ProbeQuality'});
    r=result.radials{1};
    q=r.path_quality;
    history=q.history;
    if ~isempty(history),history=rmfield(history,{'density_budget','shift_budget','step_budget'});end
    check=struct('checked',~single_pass,'ray',q.accepted,'spatial',result.spatial_convergence.converged, ...
        'pass',result.boundary_sampling_passed,'domain',result.domain_complete, ...
        'gate_db',result.spatial_convergence.max_gate_error_db, ...
        'time_db',result.spatial_convergence.max_time_error_db, ...
        'history',history, ...
        'cells',numel(r.range_km),'beam',q.final_beam_count,'step',q.final_ray_step_m);
    fields=fieldnames(samples); final=samples.(fields{end});
    assert(isequaln(10*log10(final.power(1,:)),r.surface_relative_db));
    assert(isequaln(10*log10(final.power(2,:)),r.bottom_relative_db));
    assert(isequaln(final.map_power(:,:,1),r.surface_cell_power));
    assert(isequaln(final.map_power(:,:,2),r.bottom_cell_power));
    assert(isempty(dir(fullfile(run,'*.ray'))));
    assert(abs(final.edges(end)-result.radial_extent_km(1))<1e-10);
    save([run '.mat'],'samples','check','checks','elapsed','cfg','s');
    fprintf('DONE %s seconds=%.3f cells=%d beam=%d step=%.6f ray=%d spatial=%d gate_db=%.6g time_db=%.6g domain=%d\n', ...
        tag,elapsed,check.cells,check.beam,check.step,check.ray,check.spatial,check.gate_db,check.time_db,check.domain);
    if aux && ~long_test,assert(check.pass && check.domain);end
    function collect(base,label,slim)
        grid=regexp(base,'s\d+$','match','once');
        if single_pass, grid='s0';end
        key=[grid '_' label];
        assert(~isfield(samples,key));
        if ~aux, assert(slim.extra_groups==0 && slim.beam_count==slim.n_rays);end
        slim.wall=toc(timer);
        samples.(key)=slim;
        fprintf('SAMPLE %s %s cells=%d rays=%d extras=%d unresolved=%d seconds=%.4f\n',tag,key, ...
            size(slim.counts,1),slim.beam_count,slim.extra_groups,slim.unresolved,slim.elapsed);
    end
    function capture_quality(base,quality)
        grid=regexp(base,'s\d+$','match','once');
        h=quality.history(end);
        record=struct('accepted',quality.accepted,'beam',quality.final_beam_count, ...
            'density_db',h.density_db,'shift_db',h.shift_db,'step_db',h.step_db, ...
            'support_changes',h.support_changes,'unresolved',h.unresolved_counts,'wall',toc(timer));
        checks.(grid)=record;
        fprintf('QUALITY %s %s pass=%d density=%.6g shift=%.6g step=%.6g seconds=%.3f\n',...
            tag,grid,quality.accepted,h.density_db,h.shift_db,h.step_db,record.wall);
    end
end

function modify(file,needle,replacement)
    txt=fileread(file);
    assert(isscalar(strfind(txt,needle)),needle);
    fid=fopen(file,'w','n','UTF-8'); assert(fid>=0);
    close=onCleanup(@()fclose(fid));
    fprintf(fid,'%s',strrep(txt,needle,char(replacement)));
end

function cleanup(work,out,previous)
    path(previous);
    if strcmp(fileparts(work),out) && isfolder(work),rmdir(work,'s');end
end
