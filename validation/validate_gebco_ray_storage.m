function validate_gebco_ray_storage(output_root)
%VALIDATE_GEBCO_RAY_STORAGE 对照原始射线保留与逐批释放的数值结果。
    assert(~isfolder(output_root) && ~isfile(output_root),'请使用新的验证目录。');
    mkdir(output_root);
    root=fileparts(fileparts(mfilename('fullpath')));
    original_path=path;
    restore_path=onCleanup(@()path(original_path));
    addpath(fullfile(root,'Mono_Rev_code_physical'),'-begin');

    cfg=reverberation_param();
    cfg.source_depth_m=40;
    cfg.ssp_m_mps=[0 1500;260 1500];
    cfg.terrain_km_m=[0 200;.6 260];
    cfg.maximum_range_km=.6;
    cfg.range_step_km=.6;
    cfg.duration_s=.65;
    cfg.map_window_s=.12;
    cfg.options.PulseDurationS=.01;
    cfg.options.ReverberationTimeStepS=.001;
    cfg.options.BeamRayCount=1441;
    cfg.options.ReverberationAdaptiveRangeGrid=false;
    cfg.options.BottomSoundSpeedMps=1500;
    cfg.options.BottomDensityGcm3=1;
    cfg.options.BottomAttenuationDbPerWavelength=0;
    cfg.options.ReverberationBottomRoughness=0;
    cfg.options.WaterAbsorptionModel='none';
    cfg.options.ReverberationKeepIntermediateRays=true;

    original=fun_computation_RL_Main(cfg,fullfile(output_root,'retain'));
    cfg.options.ReverberationDiscardParsedRays=true;
    streamed=fun_computation_RL_Main(cfg,fullfile(output_root,'stream'));
    assert(original.boundary_sampling_passed && streamed.boundary_sampling_passed);
    for name={'surface_relative_db','bottom_relative_db','total_relative_db','map_time_edges_s'}
        assert(isequaln(original.(name{1}),streamed.(name{1})));
    end
    for name={'surface_cell_power','bottom_cell_power'}
        assert(isequaln(original.radials{1}.(name{1}),streamed.radials{1}.(name{1})));
    end
    expected=dir(fullfile(original.output_dir,'*.ray'));
    assert(~isempty(expected) && isempty(dir(fullfile(streamed.output_dir,'*.ray'))));
    assert(isequal({expected.name},sort_ray_sidecars(streamed.output_dir)));
    fprintf('GEBCO_RAY_STORAGE_PASS parsed_files=%d identical_curves_and_cells=1\n',numel(expected));
end

function names=sort_ray_sidecars(output_dir)
    files=dir(fullfile(output_dir,'*.prt'));
    names=sort(strrep({files.name},'.prt','.ray'));
    for name={'*.env','*.bty','*.sbp'}
        assert(numel(dir(fullfile(output_dir,name{1})))==numel(files));
    end
end
