function metrics=validate_mono_reverberation_revised(output_dir,bellhop_executable)
%VALIDATE_MONO_REVERBERATION_REVISED 核对独立混响目录的物理路径与原报告反例。
% 将 Mono_Rev_code_physical 加入路径后可独立运行；项目外运行时可通过第二参数或
% 环境变量 MONO_REVERBERATION_BELLHOP 指定外部 Bellhop 绝对路径。
    if nargin<1 || isempty(output_dir), output_dir=tempname; end
    if nargin<2, bellhop_executable=''; end
    assert(~isfolder(output_dir) && ~isfile(output_dir),'请使用新的验证目录。');
    mkdir(output_dir);
    [~,info]=fileattrib(output_dir);
    output_dir=info.Name;
    suite=fileparts(mfilename('fullpath'));
    assert(strcmpi(which('fun_computation_RL_Main'),fullfile(suite,'fun_computation_RL_Main.m')));
    executable=project_bellhop_executable(bellhop_executable);

    test_mono_reverberation_revised();
    flat=test_flat_fan_invariance(output_dir,executable);
    down=test_plane(output_dir,'descending_plane',200,0.1,40,300,executable);
    up=test_plane(output_dir,'rising_plane',190,-0.25,140,300,executable);
    steep=test_plane(output_dir,'near_vertical_plane',200,-0.03,100,0.5,executable);
    refracted=test_linear_profile(output_dir,executable);
    test_prior_reflection_and_absorption(output_dir,executable);
    test_rejection(output_dir,executable);
    test_narrow_fan(output_dir,executable);
    metrics=struct2table([flat;down;up;steep;refracted]);
    writetable(metrics,fullfile(output_dir,'boundary_reference_metrics.csv'));
    fprintf('PHYSICAL_BOUNDARY_VALIDATION_PASS cases=%d max_error_db=%.9g\n',height(metrics), ...
        max(abs(metrics.level_error_db)));
end

function m=test_flat_fan_invariance(out,executable)
    % 报告中的近底 20 m 测点对应真实底面。本验证的解析值用真实界面深度。
    cfg=base_config(200,0.04,40,executable);
    cfg.options.BoundaryInsetM=1;
    cfg.options.BeamRayCount=181;
    first=fun_computation_RL_Main(cfg,fullfile(out,'flat_181'));
    cfg.options.BeamRayCount=721;
    offset=0.5*(178/(721-1));
    cfg.options.BeamMinAngleDeg=-89+offset;
    cfg.options.BeamMaxAngleDeg=89+offset;
    cfg.options.BoundaryInsetM=0.5;
    finer=fun_computation_RL_Main(cfg,fullfile(out,'flat_721_shift'));
    assert(isequaln(first.surface_relative_db,finer.surface_relative_db) && ...
        isequaln(first.bottom_relative_db,finer.bottom_relative_db), ...
        '平底等声速镜像路径不应依赖角扇或水侧内缩参数。');
    length_m=hypot(20,160);
    expected=pi*40^2*10^(-27/10)*(160/length_m)^2/length_m^4;
    m=check_direct(first,'flat_true_boundary',2*length_m/1500,expected,1e-9);
end

function m=test_plane(out,name,depth_origin,slope,source_depth,r_m,executable)
    r_end=2*r_m;
    bottom_depth=depth_origin+slope*r_m;
    depth_end=depth_origin+slope*r_end;
    cfg=base_config(max(depth_origin,depth_end),r_end/1000,source_depth,executable);
    cfg.terrain_km_m=[0 depth_origin;r_end/1000 depth_end];
    cfg.options.BeamRayCount=1441;
    result=fun_computation_RL_Main(cfg,fullfile(out,name));
    length_m=hypot(r_m,bottom_depth-source_depth);
    grazing=atan2d(bottom_depth-source_depth,r_m)-atand(slope);
    area=pi*r_end^2*hypot(1,slope);
    expected=area*10^(-27/10)*sind(grazing)^2/length_m^4;
    m=check_direct(result,name,2*length_m/1500,expected,0.025);
end

function m=test_linear_profile(out,executable)
    h=200; depth=40; gradient=0.5;
    c_source=1500; c_bottom=c_source+gradient*(h-depth);
    launch=45;
    p=cosd(launch)/c_source;
    us=p*c_source; ub=p*c_bottom;
    vs=sqrt(1-us^2); vb=sqrt(1-ub^2);
    r_m=(vs-vb)/(p*gradient);
    dr_dalpha=abs(1/vb-1/vs)*sind(launch)/(p^2*gradient*c_source);
    delay=log((ub/(1+vb))/(us/(1+vs)))/gradient;
    cfg=base_config(h,2*r_m/1000,depth,executable);
    cfg.ssp_m_mps=[0 c_source-gradient*depth;h c_bottom];
    cfg.options.BottomSoundSpeedMps=c_bottom;
    cfg.options.BeamRayCount=1441;
    result=fun_computation_RL_Main(cfg,fullfile(out,'linear_sound_speed'));
    pressure_power=(c_bottom/c_source)*cosd(launch)/(r_m*dr_dalpha*vb);
    expected=pi*(2*r_m)^2*10^(-27/10)*vb^2*pressure_power^2;
    m=check_direct(result,'linear_sound_speed',2*delay,expected,0.025);
end

function test_prior_reflection_and_absorption(out,executable)
    h=200; c=1500; r=150; source=70;
    cfg=base_config(h,.3,source,executable);
    opt=cfg.options;
    opt.CenterFrequencyHz=15000;
    opt.BottomDensityGcm3=3;
    opt.WaterAbsorptionModel='thorp';
    opt.BeamRayCount=5761;
    opt.RayStepM=5;
    opt.BoundaryMaxTravelTimeS=.30;
    [bottom,beam]=sonar_bellhop_settings(h,opt);
    [image,~]=mono_flat_boundary_paths(r/1000,h,c,source,opt,bottom,opt.BoundaryMaxTravelTimeS);
    [native,q]=mono_boundary_ray_paths(fullfile(out,'reflected_thorp'),cfg.terrain_km_m, ...
        cfg.ssp_m_mps.',h,source,r/1000,opt,bottom,beam,executable);
    length_m=hypot(r,2*h-source);
    alpha=sonar_thorp_absorption(opt.CenterFrequencyHz);
    % 等声速且密度比为 3，途中底面压力反射幅值 1/2，末次海面撞击不乘反射系数。
    expected=0.25/length_m^2*10^(-alpha*length_m/10000);
    a=one_bottom_bounce_power(image(1,1),opt.CenterFrequencyHz,length_m/c);
    b=one_bottom_bounce_power(native(1,1),opt.CenterFrequencyHz,length_m/c);
    error_db=10*log10(b/expected);
    chosen=native(1,1).NumTopBnc==0 & native(1,1).NumBotBnc==1;
    fprintf('PHYSICAL_REFLECTION_CONTROL expected=%.9g computed=%.9g amplitude=%.9g delay=%.9g%+.9gi angle=%.9g\n', ...
        expected,b,abs(native(1,1).A(chosen)),real(native(1,1).delay(chosen)), ...
        imag(native(1,1).delay(chosen)),native(1,1).SrcDeclAngle(chosen));
    assert(abs(a/expected-1)<1e-12 && abs(error_db)<0.025 && q.unresolved_count==0, ...
        '反射/吸收测试结果为镜像功率比 %.9g，Bellhop 误差 %.9g dB，未解 %d。', ...
        a/expected,error_db,q.unresolved_count);
    fprintf('PHYSICAL_PRIOR_REFLECTION_THORP_PASS level_error_db=%.9g\n',error_db);
end

function power=one_bottom_bounce_power(arr,frequency,delay)
    select=arr.NumTopBnc==0 & arr.NumBotBnc==1;
    assert(nnz(select)==1 && abs(real(arr.delay(select))-delay)<.001);
    power=abs(arr.A(select)).^2.*exp(4*pi*frequency*imag(arr.delay(select)));
end

function test_rejection(out,executable)
    cfg=base_config(260,.6,40,executable);
    cfg.terrain_km_m=[0 200;.6 260];
    cfg.options.BoundaryRelativeTolerance=1e-12;
    cfg.options.BoundaryMaxRefinements=1;
    try
        fun_computation_RL_Main(cfg,fullfile(out,'strict_rejection'));
    catch err
        assert(strcmp(err.identifier,'sonar:BoundarySamplingUnresolved'),'%s',getReport(err));
        fprintf('PHYSICAL_BOUNDARY_REJECTION_PASS\n');
        return
    end
    error('sonar:Validation','过严的容差应当拒绝未满足抽样判据的算例。');
end

function test_narrow_fan(out,executable)
    cfg=base_config(200,.001,100,executable);
    cfg.terrain_km_m=[0 200;.001 199.97];
    cfg.options.BeamMinAngleDeg=-45;
    cfg.options.BeamMaxAngleDeg=45;
    cfg.options.BoundaryMaxRefinements=1;
    try
        fun_computation_RL_Main(cfg,fullfile(out,'narrow_fan_rejection'));
    catch err
        assert(strcmp(err.identifier,'sonar:BoundarySamplingUnresolved'),'%s',getReport(err));
        fprintf('PHYSICAL_NARROW_FAN_REJECTION_PASS\n');
        return
    end
    error('sonar:Validation','角扇漏掉近垂直路径时，全零曲线不应通过抽样检查。');
end

function cfg=base_config(h,rmax,z,executable)
    cfg=reverberation_param();
    cfg.bellhop_executable=executable;
    cfg.source_depth_m=z;
    cfg.terrain_km_m=[0 h;rmax h];
    cfg.ssp_m_mps=[0 1500;h 1500];
    cfg.maximum_range_km=rmax;
    cfg.range_step_km=rmax;
    cfg.duration_s=.65;
    opt=cfg.options;
    opt.CenterFrequencyHz=400;
    opt.BottomSoundSpeedMps=1500;
    opt.BottomDensityGcm3=1;
    opt.BottomAttenuationDbPerWavelength=0;
    opt.WaterAbsorptionModel='none';
    opt.ReverberationBottomRoughness=0;
    % 解析参考使用一个固定环带的中点采样与面积。
    opt.ReverberationAdaptiveRangeGrid=false;
    opt.ReverberationExtendScatteringDomain=false;
    opt.PulseDurationS=.01;
    opt.ReverberationTimeStepS=.001;
    cfg.options=opt;
end

function metric=check_direct(result,name,arrival_time,expected,max_db)
    assert(result.boundary_sampling_passed,'算例 %s 未通过抽样检查。',name);
    [~,idx]=min(abs(result.time_s-(arrival_time+.005)));
    actual=result.bottom_relative_db(idx);
    theory=10*log10(expected);
    first=find(isfinite(result.bottom_relative_db),1);
    onset_delta=result.time_s(first)-arrival_time;
    assert(abs(actual-theory)<=max_db && abs(onset_delta)<=.0015, ...
        '算例 %s 未通过解析对照。平台误差 %.6g dB，首达差 %.6g s。',name,actual-theory,onset_delta);
    metric=struct('scenario',string(name),'backend',string(result.radials{1}.path_quality.method), ...
        'expected_level_db',theory,'computed_level_db',actual,'level_error_db',actual-theory, ...
        'theory_arrival_s',arrival_time,'time_bin_right_edge_s',result.time_s(first));
    fprintf('PHYSICAL_BOUNDARY_REFERENCE %s level_error_db=%.9g first_bin_s=%.9g\n', ...
        name,metric.level_error_db,metric.time_bin_right_edge_s);
end

