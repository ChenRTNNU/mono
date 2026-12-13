function validate_workspace_limits(out)
% Short, isolated cases. Never reuse or purge an existing output directory.
    assert(~isfolder(out) && ~isfile(out));
    mkdir(out);
    [~,info]=fileattrib(out); out=info.Name;
    root=fileparts(fileparts(mfilename('fullpath')));
    previous=path; restore=onCleanup(@()path(previous));
    addpath(root,fullfile(root,'Mono_Rev_code_physical'),'-begin');
    s=mono_reverb_map_environment('defaults','flat');
    s.duration_s=.4; s.maximum_range_km=.3; s.display_window_s=.1;
    cfg=mono_reverb_map_environment('prepare',s,[]);
    assert(~cfg.options.ReverberationKeepIntermediateRays && cfg.options.ReverberationReuseProfiles);
    fast=fun_computation_RL_Main(cfg,fullfile(out,'cache'));
    assert(isequal(fast.reused_from_bearing_index,[0 ones(1,7)]));
    cfg.options.ReverberationReuseProfiles=false;
    slow=fun_computation_RL_Main(cfg,fullfile(out,'recompute'));
    match_results(fast,slow);
    cfg.options.ReverberationReuseProfiles=true;
    cfg.terrain_km_m=repmat({cfg.terrain_km_m},1,8);
    cfg.terrain_km_m{4}(:,2)=175;
    varied=fun_computation_RL_Main(cfg,fullfile(out,'varied'));
    assert(~varied.reused_from_bearing_index(4) && ~varied.reused_from_bearing_index(5));
    fprintf('PASS exact reuse, changed geometry invalidation, eight-sector normalization\n');

    s.bearing_count=1; s.maximum_range_km=.15; s.duration_s=.2;
    s.options.PulseDurationS=.5; s.options.ReverberationTimeStepS=.001;
    s.options.ReverberationBottomRoughness=0; s.options.ReverberationSurfaceMuDb=-Inf;
    s.options.WaterAbsorptionModel='none';
    cfg=mono_reverb_map_environment('prepare',s,[]);
    cfg.terrain_km_m=[0 180;.15 181.5];
    cfg.ssp_m_mps=[0 1500;300 1500];
    fail=cfg;
    fail.options.ReverberationDiskReserveMiB=1e12;
    expect_failure(fail,fullfile(out,'reserve'),'sonar:DiskReserve');
    fail=cfg;
    fail.options.ReverberationBatchLimitMiB=.01;
    expect_failure(fail,fullfile(out,'cap'),'sonar:RayBatchLimit');
    fast=fun_computation_RL_Main(cfg,fullfile(out,'slope'));
    assert(fast.boundary_sampling_passed && fast.radials{1}.peak_batch_bytes>0);
    assert_empty(fast.output_dir);
    fprintf('PASS slope peak %.4f MiB, %d batches, no intermediate files\n', ...
        fast.radials{1}.peak_batch_bytes/2^20,numel(fast.radials{1}.ray_files));
    tiny=cfg;
    tiny.options.ReverberationBatchLimitMiB=1;
    split=fun_computation_RL_Main(tiny,fullfile(out,'split'));
    assert_empty(split.output_dir);
    match_results(fast,split);
    assert(isequaln(fast.radials{1}.arrivals_count,split.radials{1}.arrivals_count));
    assert(isequaln(fast.radials{1}.path_quality.history,split.radials{1}.path_quality.history));
    assert(split.radials{1}.path_quality.transmit.bellhop_launches> ...
        fast.radials{1}.path_quality.transmit.bellhop_launches);
    fprintf('PASS split fan: peak %.4f MiB, %d launches, %d retries in selected fan, exact power and history\n', ...
        split.radials{1}.peak_batch_bytes/2^20,split.radials{1}.path_quality.transmit.bellhop_launches, ...
        split.radials{1}.path_quality.transmit.batch_retries);
    fail=cfg;
    fail.options.BoundaryMaxRefinements=1;
    fail.options.ReverberationBoundaryToleranceDb=1e-12;
    expect_failure(fail,fullfile(out,'rejected'),'sonar:BoundarySamplingUnresolved');
    filename='bearing_000001_s0_boundary_quality.mat';
    full=load(fullfile(out,'rejected',filename),'quality');
    assert(isfield(full.quality,'transmit'));
    fail.options.ReverberationDiagnosticLimitMiB=.01;
    expect_failure(fail,fullfile(out,'summary'),'sonar:BoundarySamplingUnresolved');
    small=load(fullfile(out,'summary',filename),'quality');
    assert(small.quality.diagnostic_detail_omitted && ~isfield(small.quality,'transmit'));
    assert(isequaln(small.quality.history,rmfield(full.quality.history, ...
        {'density_budget','shift_budget','step_budget'})));
    fprintf('PASS compact failure summary retained convergence and integrity checks\n');
    fprintf('WORKSPACE_LIMITS_PASS\n');
end

function match_results(a,b)
    for field={'surface_relative_db','bottom_relative_db','total_relative_db', ...
            'total_target_gate_relative_power','spatial_convergence','time_domain_complete'}
        assert(isequaln(a.(field{1}),b.(field{1})),field{1});
    end
    for k=1:numel(a.radials)
        for field={'bottom_cell_power','surface_cell_power','range_edges_km','bottom_cell_area_m2'}
            assert(isequaln(a.radials{k}.(field{1}),b.radials{k}.(field{1})),field{1});
        end
    end
end

function expect_failure(cfg,out,id)
    try
        fun_computation_RL_Main(cfg,out);
    catch err
        if ~strcmp(err.identifier,id), rethrow(err); end
        assert_empty(out);
        fprintf('PASS %s, no residual batch files\n',id);
        return
    end
    error('Expected %s',id);
end

function assert_empty(out)
    items=dir(out); files={items(~[items.isdir]).name};
    assert(all(endsWith(files,'_boundary_quality.mat')),'Unexpected intermediate files in %s',out);
end
