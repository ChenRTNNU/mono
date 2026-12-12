function validate_gebco_strict_bearings(output_root,action,indices,keep_ray_files,replay)
%VALIDATE_GEBCO_STRICT_BEARINGS 在默认 App 严格运行提前停止时逐方位记录结果。
% 先用 'prepare' 保存一份默认 App 计算参数。再用 'run' 执行一个或多个
% 方位索引。可用互不重叠的索引并行。最后用 'report' 读取已有结果。
% 第五个参数可选。scratch_root 为算例工作区，archives 含 index、
% ray_dir 和 sidecar_dir。复用时按字节核对新旧传播输入并保留新 sidecar。
    action=validatestring(action,{'prepare','run','report'});
    if nargin<3, indices=1:24; end
    if nargin<4, keep_ray_files=false; end
    if nargin<5, replay=[]; end
    root=fileparts(fileparts(mfilename('fullpath')));
    old_path=path;
    restore_path=onCleanup(@()path(old_path));
    addpath(root,fullfile(root,'Mono_Rev_code_physical'),'-begin');
    prepared_file=fullfile(output_root,'prepared_default.mat');
    if strcmp(action,'prepare')
        assert(~isfolder(output_root) && ~isfile(output_root),'请使用新的验证目录。');
        mkdir(output_root);
        settings=mono_reverb_map_environment('defaults');
        [cfg,environment]=mono_reverb_map_environment('prepare',settings);
        assert(numel(cfg.azimuth_deg)==24 && strcmp(cfg.options.BoundaryUnresolvedAction,'error'));
        save(prepared_file,'cfg','settings','environment');
        fprintf('GEBCO_STRICT_BEARINGS_PREPARED bearings=24 duration_s=%.9g\n',cfg.duration_s);
        return;
    end

    data=load(prepared_file,'cfg');
    full_cfg=data.cfg;
    if strcmp(action,'run')
        validateattributes(indices,{'numeric'},{'vector','integer','>=',1,'<=',24,'nonempty'});
        validateattributes(keep_ray_files,{'logical'},{'scalar'});
        if ~isempty(replay)
            assert(isfolder(replay.scratch_root),'请先建立传播工作区。');
            assert(all(isfield(replay.archives,{'index','ray_dir','sidecar_dir'})));
            replay_code=tempname(output_root);
            gebco_ray_replay('install',root,replay_code);
            addpath(replay_code,'-begin');
            assert(strcmpi(which('fun_computation_RL_Main'),fullfile(replay_code,'fun_computation_RL_Main.m')));
        end
        for k=unique(indices(:).','stable')
            evaluate_bearing(full_cfg,k,output_root,keep_ray_files,replay);
            report_bearings(full_cfg,output_root,true);
        end
    else
        report_bearings(full_cfg,output_root,false);
    end
end

function evaluate_bearing(full_cfg,k,output_root,keep_ray_files,replay)
    output_dir=fullfile(output_root,sprintf('bearing_%02d',k));
    checkpoint=fullfile(output_dir,'case.mat');
    if isfile(checkpoint)
        fprintf('GEBCO_STRICT_BEARING_SKIP index=%d already_recorded=1\n',k);
        return;
    end
    if ~isfolder(output_dir), mkdir(output_dir); end
    rays_dir=tempname(output_dir);
    cfg=full_cfg;
    cfg.azimuth_deg=full_cfg.azimuth_deg(k);
    cfg.terrain_km_m=full_cfg.terrain_km_m{k};
    if iscell(full_cfg.ssp_m_mps), cfg.ssp_m_mps=full_cfg.ssp_m_mps{k}; end
    cfg.options.ReverberationKeepIntermediateRays=keep_ray_files;
    if ~isempty(replay)
        candidates=replay.archives([replay.archives.index]==k);
        assert(numel(candidates)<=1,'同一方位只能指定一份原始传播归档。');
        scratch=fullfile(replay.scratch_root,sprintf('continuation_%03d',cfg.azimuth_deg));
        if ~isfolder(scratch), mkdir(scratch); end
        rays_dir=tempname(scratch);
        cfg.options.ReverberationKeepIntermediateRays=true;
        cfg.options.ReverberationDiscardParsedRays=true;
        if isempty(candidates)
            archive=struct('index',k,'ray_dir','','sidecar_dir','');
        else
            archive=candidates;
            assert(isfolder(archive.ray_dir) && isfolder(archive.sidecar_dir),'请核实归档路径。');
        end
        archive.output_dir=rays_dir;
        archive.expected_executable=cfg.bellhop_executable;
        gebco_ray_replay('begin',archive);
    end
    fprintf('GEBCO_STRICT_BEARING_BEGIN index=%d bearing_deg=%.9g rays=%s\n', ...
        k,cfg.azimuth_deg,rays_dir);
    case_data=struct('index',k,'bearing_deg',cfg.azimuth_deg,'status','exception', ...
        'error_identifier','','error_message','','ray_output_dir',rays_dir,'elapsed_s',NaN);
    result=[];
    started=tic;
    try
        result=fun_computation_RL_Main(cfg,rays_dir);
        if result.boundary_sampling_passed
            case_data.status='pass';
        else
            case_data.status='sampling_or_spatial_unconverged';
        end
    catch err
        case_data.error_identifier=err.identifier;
        case_data.error_message=err.message;
        fprintf(2,'%s\n',getReport(err,'extended','hyperlinks','off'));
    end
    case_data.elapsed_s=toc(started);
    if ~isempty(replay)
        case_data.replay=gebco_ray_replay('finish');
        fprintf('GEBCO_RAY_REPLAY_SUMMARY index=%d hits=%d misses=%d invalid=%d\n', ...
            k,case_data.replay.hits,case_data.replay.misses,case_data.replay.invalid);
    end
    if ~isempty(result)
        case_data.quality=measure_gebco_map_power(result);
    end
    temporary_checkpoint=[tempname(output_dir) '.mat'];
    save(temporary_checkpoint,'case_data','result','-v7.3');
    movefile(temporary_checkpoint,checkpoint);
    fprintf('GEBCO_STRICT_BEARING_END index=%d bearing_deg=%.9g status=%s elapsed_s=%.9g\n', ...
        k,cfg.azimuth_deg,case_data.status,case_data.elapsed_s);
end

function report_bearings(cfg,output_root,status_only)
    n=numel(cfg.azimuth_deg);
    bearing_deg=cfg.azimuth_deg(:);
    index=(1:n).';
    status=repmat("pending",n,1);
    [error_id,error_message,ray_dir,diagnostic_file]=deal(strings(n,1));
    [elapsed_s,final_rays,density_db,shift_db,step_db,unresolved_comparisons,support_changes, ...
        replay_hits,replay_misses,replay_invalid]=deal(NaN(n,1));
    available=cell(n,1);
    quality_rows=cell(n,1);
    for k=1:n
        checkpoint=fullfile(output_root,sprintf('bearing_%02d',k),'case.mat');
        if ~isfile(checkpoint), continue; end
        if status_only
            data=load(checkpoint,'case_data');
        else
            data=load(checkpoint,'case_data','result');
        end
        c=data.case_data;
        assert(c.index==k && c.bearing_deg==bearing_deg(k));
        status(k)=c.status;
        error_id(k)=c.error_identifier;
        error_message(k)=c.error_message;
        ray_dir(k)=c.ray_output_dir;
        elapsed_s(k)=c.elapsed_s;
        if isfield(c,'replay')
            replay_hits(k)=c.replay.hits;
            replay_misses(k)=c.replay.misses;
            replay_invalid(k)=c.replay.invalid;
        end
        if strcmp(c.status,'exception')
            diagnostics=dir(fullfile(c.ray_output_dir,'*_boundary_quality.mat'));
            if isempty(diagnostics), continue; end
            diagnostic_file(k)=fullfile(diagnostics(1).folder,diagnostics(1).name);
            stored=load(diagnostic_file(k),'quality');
            quality=stored.quality;
            sample=quality.history(end);
            final_rays(k)=quality.final_beam_count;
            density_db(k)=sample.density_db;
            shift_db(k)=sample.shift_db;
            step_db(k)=sample.step_db;
            unresolved_comparisons(k)=sum(sample.unresolved_counts);
            support_changes(k)=sum(sample.support_changes);
        elseif ~status_only || isfield(c,'quality')
            if isfield(c,'quality')
                q=c.quality;
            else
                q=measure_gebco_map_power(data.result);
            end
            if ~status_only, available{k}=data.result; end
            quality_rows{k}=q;
            final_rays(k)=q.final_rays;
            density_db(k)=q.density_db;
            shift_db(k)=q.shift_db;
            step_db(k)=q.step_db;
            unresolved_comparisons(k)=q.unresolved_comparisons;
            support_changes(k)=q.support_changes;
        end
    end
    temporary_status=[tempname(output_root) '.csv'];
    writetable(table(index,bearing_deg,status,final_rays,density_db,shift_db,step_db, ...
        unresolved_comparisons,support_changes,replay_hits,replay_misses,replay_invalid, ...
        error_id,error_message,elapsed_s,ray_dir,diagnostic_file),temporary_status);
    movefile(temporary_status,fullfile(output_root,'strict_run_status.csv'),'f');
    if status_only, return; end

    active=~cellfun(@isempty,available);
    if any(active)
        rows=vertcat(quality_rows{active});
        writetable(rows,fullfile(output_root,'bearing_quality.csv'));
    end
    fprintf('GEBCO_STRICT_BEARINGS_SUMMARY completed=%d pass=%d with_result=%d expected=%d\n', ...
        nnz(status~="pending"),nnz(status=="pass"),nnz(active),n);
    if ~all(active), return; end

    % 每次单方位计算输出整圆等效功率，拼接时按默认方位总数折算。
    aggregated=available{1};
    aggregated.params=cfg;
    aggregated.azimuth_deg=cfg.azimuth_deg;
    aggregated.sector_weight=1/n;
    for k=1:n
        r=available{k};
        assert(isequal(r.time_s,aggregated.time_s) && isequal(r.map_time_edges_s,aggregated.map_time_edges_s));
        radial=r.radials{1};
        if ~isempty(radial)
            radial.surface_cell_power=radial.surface_cell_power*aggregated.sector_weight;
            radial.bottom_cell_power=radial.bottom_cell_power*aggregated.sector_weight;
        end
        aggregated.radials{k,1}=radial;
        aggregated.radial_extent_km(k)=r.radial_extent_km;
        aggregated.required_scattering_range_km(k)=r.required_scattering_range_km;
        aggregated.domain_status_by_bearing(k)=r.domain_status_by_bearing;
        aggregated.time_domain_complete=aggregated.time_domain_complete & r.time_domain_complete;
        aggregated.surface_relative_db_by_bearing(k,:)=r.surface_relative_db_by_bearing;
        aggregated.bottom_relative_db_by_bearing(k,:)=r.bottom_relative_db_by_bearing;
    end
    surface=mean(10.^(aggregated.surface_relative_db_by_bearing/10),1);
    bottom=mean(10.^(aggregated.bottom_relative_db_by_bearing/10),1);
    aggregated.surface_relative_db=10*log10(surface);
    aggregated.bottom_relative_db=10*log10(bottom);
    aggregated.total_relative_db=10*log10(surface+bottom);
    aggregated=reverberation_map_areas(aggregated);
    [rows,window_table,closure]=measure_gebco_map_power(aggregated);
    writetable(rows,fullfile(output_root,'bearing_quality.csv'));
    writetable(window_table,fullfile(output_root,'map_window_power.csv'));
    max_error=max([closure.global_error(:);closure.bearing_error(:)]);
    save(fullfile(output_root,'combined_closure.mat'),'closure','max_error');
    fprintf('GEBCO_STRICT_BEARINGS_CLOSURE windows=%d max_relative_error=%.9g\n',height(window_table),max_error);
    assert(max_error<5e-12,'合成的默认 24 方位地图功率核对未通过。');
end
