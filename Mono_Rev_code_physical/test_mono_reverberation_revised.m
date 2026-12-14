function test_mono_reverberation_revised(legacy_mat_file, legacy_dat_file)
% 使用人工到达和镜像路径核对散射几何、功率和时间积分。测试不启动 Bellhop。
% 可选传入旧 MAT/DAT 路径，供项目外独立副本核对历史数据导入一致性。
    if nargin < 1, legacy_mat_file = ''; end
    if nargin < 2, legacy_dat_file = ''; end
    test_rectangular_pulse();
    test_surface_path_pairs();
    test_bottom_slopes();
    test_bottom_slope_break();
    test_corner_secant_sampling();
    test_near_source_range_grid();
    test_rough_bottom_signed_tangent();
    test_disabled_boundaries();
    test_rough_bottom_reciprocity();
    test_rough_bottom_original_strength();
    test_rough_bottom_original_path_sum();
    test_rough_bottom_hemisphere();
    test_flat_single_path();
    test_flat_near_boundary_sources();
    test_plot_status();
    test_legacy_parameters(legacy_mat_file, legacy_dat_file);
    fprintf('MONO_REVERBERATION_ANALYTIC_PASS\n');
end

function test_plot_status()
    % 旧结果没有 checked 字段，仍按原始通过标志解释。
    r=struct('boundary_sampling_passed',true);
    assert(isempty(mono_reverberation_status_text(r)));
    r.boundary_sampling_passed=false;
    assert(contains(mono_reverberation_status_text(r),'抽样检查未通过'));
    r.boundary_sampling_checked=true;
    assert(contains(mono_reverberation_status_text(r),'抽样检查未通过'));
    r.boundary_sampling_checked=false;
    r.computation_mode='quick';
    assert(strcmp(mono_reverberation_status_text(r),'（快速模式，未做收敛检查）'));
    r.computation_mode='balanced';
    r.time_domain_complete=[true false];
    assert(strcmp(mono_reverberation_status_text(r), ...
        '（平衡模式，未做收敛检查）（部分时窗散射域不完整）'));
    fprintf('PLOT_SAMPLING_STATUS_PASS\n');
end

function test_rectangular_pulse()
    dt = 0.1;
    times = dt * (1:10);
    pulse_s = 0.25;
    delay = [0; 0.072; 0.245; 0.86; 0.95; 1.05];
    weight = [1; 2; 5; 3; 4; 100];
    expected = overlap_power(delay, weight, times, dt, pulse_s);
    got = mono_reverberation_pulse_bins(delay, weight, dt, pulse_s, numel(times));
    assert(max(abs(got - expected)) < 1e-12, '分数时间格的脉冲功率不符。');
    contained_s = max(0, min(pulse_s, times(end) - delay));
    assert(abs(dt * sum(got) - sum(weight .* contained_s)) < 1e-12, ...
        '给定时间窗内的脉冲能量不守恒。');
    got = mono_reverberation_pulse_bins(0.95, 4, dt, pulse_s, numel(times));
    assert(max(abs(got - [zeros(1, 9), 2])) < 1e-12, '窗尾单格裁剪不符。');
    got = mono_reverberation_pulse_bins(0.86, 3, dt, pulse_s, numel(times));
    assert(max(abs(got - [zeros(1, 8), 1.2, 3])) < 1e-12, '窗尾双格裁剪不符。');
    got = mono_reverberation_pulse_bins([], [], dt, pulse_s, numel(times));
    assert(isequal(got, zeros(size(times))), '空路径应给出零功率。');
    % 强路径结束后，仍在窗内的弱路径必须保留其本来的功率。
    got = mono_reverberation_pulse_bins([0; 0.45], [1e20; 1], dt, 2, 30);
    assert(max(abs(got(21:30) - [ones(1, 4), 0.5, zeros(1, 5)])) < 1e-12, ...
        '强路径结束后仍应保留完整的弱路径功率。');
    fprintf('PULSE_OVERLAP_AND_ENERGY_PASS\n');
end

function test_surface_path_pairs()
    opt = analytic_options();
    opt.ReverberationSurfaceMuDb = -20;
    times = opt.ReverberationTimeStepS * (1:10);
    terrain = [0 180; 0.1 180];
    tx = arrival([2i, -3, 0.5, 50], [0.18, 0.34, 0.745, 0.10], ...
        [-6e-5, -2e-5, -9e-5, 0], [-30, -60, -25, 10]);
    rx = arrival(4i, 0.19, -12e-5, -45);
    bottom_tx = arrival(5, 0.15, 0, 25);
    bottom_rx = arrival([], [], [], []);
    receiver_gain_db = 10 * log10(2);
    radial = run_radial(terrain, opt, times, [tx bottom_tx], [rx bottom_rx], receiver_gain_db);

    area_m2 = pi * 100^2;
    scatter = 0.01 * sind([30; 60; 25]).^2 * sind(45)^2;
    two_leg_loss = exp(4 * pi * opt.CenterFrequencyHz * [-18e-5; -14e-5; -21e-5]);
    weight = 2 * area_m2 * 16 * [4; 9; 0.25] .* scatter .* two_leg_loss;
    expected = overlap_power([0.37; 0.53; 0.935], weight, times, ...
        opt.ReverberationTimeStepS, opt.PulseDurationS);
    assert_curve(radial.surface_relative_db, expected);
    assert(all(radial.bottom_relative_db == -Inf), '海底回程无到达时该分量应为零。');
    assert(radial.surface_receiver_depth_m == 0 && radial.bottom_receiver_depth_m == 180, ...
        '单元路径应取自实际海面与海底。');
    fprintf('SURFACE_INDEPENDENT_PATHS_AND_TWO_LEG_LOSS_PASS\n');
end

function test_bottom_slopes()
    opt = analytic_options();
    times = opt.ReverberationTimeStepS * (1:10);
    empty = arrival([], [], [], []);
    expected_power = pi * 100^2 / cosd(60) * 10^(opt.ReverberationBottomMuDb / 10) ...
        * sind(20) * sind(10) * 2^2 * 3^2;
    expected = overlap_power(0.37, expected_power, times, opt.ReverberationTimeStepS, opt.PulseDurationS);
    for slope_deg = [-60, 60]
        terrain = [0 400; 0.1 400 + 100 * tand(slope_deg)];
        tx = arrival([2, 100], [0.18, 0.12], [0, 0], slope_deg + [20, -5]);
        rx = arrival(3, 0.19, 0, slope_deg + 10);
        radial = run_radial(terrain, opt, times, [empty tx], [empty rx], 0);
        assert_curve(radial.bottom_relative_db, expected);
        assert(all(radial.surface_relative_db == -Inf), '海面无到达时该分量应为零。');
    end
    fprintf('BOTTOM_SIGNED_GRAZING_AND_STEEP_AREA_PASS\n');
end

function test_bottom_slope_break()
    opt = analytic_options();
    times = opt.ReverberationTimeStepS * (1:10);
    terrain = [0 180; 0.04 180; 0.1 240];
    empty = arrival([], [], [], []);
    tx = arrival(2, 0.18, 0, 65);
    rx = arrival(3, 0.19, 0, 55);
    radial = run_radial(terrain, opt, times, [empty tx], [empty rx], 0);
    area_m2 = pi * 40^2 + pi * (100^2 - 40^2) * sqrt(2);
    power = area_m2 * 10^(opt.ReverberationBottomMuDb / 10) * sind(20) * sind(10) * 2^2 * 3^2;
    expected = overlap_power(0.37, power, times, opt.ReverberationTimeStepS, opt.PulseDurationS);
    assert_curve(radial.bottom_relative_db, expected);
    fprintf('PIECEWISE_BOTTOM_AREA_PASS\n');
end

function test_corner_secant_sampling()
    % GEBCO 北向失败时，折点近侧角度扎堆，右侧只剩一个足够远的割线端点。
    bounds=[-10.86291666667,-10.80048611111];
    corner_m=190.52281650195;
    collision_tolerance=2.125e-5;
    crossing=-10.80449;
    bracket=struct('angles',bounds,'first_hit',1,'corner_m',corner_m, ...
        'hits',{{make_hits(bounds(1)),make_hits(bounds(2))}});
    [branch,files]=mono_refine_boundary_corners(bracket,@shoot,collision_tolerance);
    assert(branch.valid && any(strcmp(files,'probe_06')));
    [limit,guard,info]=mono_boundary_corner_limit(branch.nodes{2},1,2,corner_m,collision_tolerance);
    assert(strcmp(info.reason,'ok') && abs(limit-303.46)<1e-9 && guard>0);
    [invalid,~]=mono_refine_boundary_corners(bracket,@shoot_other_plane,collision_tolerance);
    assert(~invalid.valid && strcmp(invalid.reason,'same_side_probe_topology_mismatch'));
    fprintf('CORNER_SECANT_SAMPLING_PASS\n');

    function [sample,file]=shoot(angles,round_number)
        sample=arrayfun(@make_hits,angles,'UniformOutput',false);
        file=sprintf('probe_%02d',round_number);
    end

    function [sample,file]=shoot_other_plane(angles,round_number)
        [sample,file]=shoot(angles,round_number);
        if round_number==6
            sample{1}(1,8)=3;
        end
    end

    function hits=make_hits(alpha)
        right=alpha>crossing;
        distance=17.3*(alpha-crossing);
        hits=zeros(2,12);
        hits(1,[1,7,8])=[corner_m+distance,2,1+right];
        hits(2,[1,7])=[302.08+1.38*right+1.59*distance,1];
    end
end

function test_near_source_range_grid()
    % 直达 Lambert 平底的环带近场积分，与独立解析值比较。
    clearance_km=.0075;
    extent=.381;
    flat=[0 22.5;extent 22.5];
    [coarse,coarse_edges]=sonar_reverberation_range_grid(flat,extent,.1,.5,1517,true);
    [ranges,edges,info]=sonar_reverberation_range_grid(flat,extent,.1,.5,1517,true,[],clearance_km);
    assert(info.near_source_added_cells>0 && all(ismember(coarse_edges,edges)));
    assert(all(diff(asinh(edges/clearance_km))<=.25+1e-12));
    expected=(pi/2)*clearance_km^2*(clearance_km^-4-(extent^2+clearance_km^2)^-2);
    coarse_power=integrate_direct_bottom(coarse,coarse_edges);
    power=integrate_direct_bottom(ranges,edges);
    assert(abs(10*log10(coarse_power/expected))>3);
    assert(abs(10*log10(power/expected))<.1);
    fprintf('NEAR_SOURCE_RANGE_GRID_PASS error_db=%.9g\n',10*log10(power/expected));

    function value=integrate_direct_bottom(centres,ring_edges)
        area=pi*diff(ring_edges.^2);
        value=sum(area.*clearance_km^2./(centres.^2+clearance_km^2).^3);
    end
end

function test_rough_bottom_signed_tangent()
    opt=analytic_options();
    opt.ReverberationBottomMuDb=-Inf;
    times=opt.ReverberationTimeStepS*(1:10);
    slope_deg=-40;
    terrain=[0 180;0.1 180+100*tand(slope_deg)];
    bottom=[180,1,1500,1.2,0,0,0,0,0,0];
    empty=arrival([],[],[],[]);
    a=arrival(2,0.18,0,70);
    b=arrival(3,0.19,0,30);
    radial=run_radial(terrain,opt,times,[empty a],[empty b],0,0.2,bottom);

    % 局地有向角为 110° 和 70°，切向投影互相抵消，q=0（镜面微元法向入射，theta_loc=90°）。
    % 校验新 S4 Kirchhoff/GO + Smith 遮蔽模型：sigma = S_bi * |V(90)|^2 / (8*pi*s^2)。
    sigma_ref=v2_bottom_strength(1500,bottom,70,70,0.2,-Inf,-cosd(70),cosd(70));
    area=pi*100^2/cosd(slope_deg);
    expected=overlap_power(0.37,area*2^2*3^2*sigma_ref,times, ...
        opt.ReverberationTimeStepS,opt.PulseDurationS);
    assert_curve(radial.bottom_relative_db,expected);
    fprintf('ROUGH_BOTTOM_SIGNED_TANGENT_PASS\n');
end

function test_disabled_boundaries()
    opt = analytic_options();
    opt.ReverberationSurfaceMuDb = -Inf;
    opt.ReverberationBottomMuDb = -Inf;
    times = opt.ReverberationTimeStepS * (1:10);
    terrain = [0 180; 0.1 180];
    top = arrival(3, 0.13, 0, -30);
    bottom = arrival(3, 0.17, 0, 30);
    radial = run_radial(terrain, opt, times, [top bottom], [top bottom], 0);
    assert(all(radial.surface_relative_db == -Inf) && all(radial.bottom_relative_db == -Inf), ...
        '关闭散射后，各分量应为零功率（负无穷 dB）。');
    fprintf('ZERO_BOUNDARY_SCATTERING_PASS\n');
end

function test_rough_bottom_reciprocity()
    opt=analytic_options();
    opt.ReverberationBottomMuDb=-Inf;
    times=opt.ReverberationTimeStepS*(1:10);
    terrain=[0 180;0.1 180];
    empty=arrival([],[],[],[]);
    a=arrival(2,0.18,0,80);
    b=arrival(3,0.19,0,70);
    forward=run_radial(terrain,opt,times,[empty a],[empty b],0,0.2);
    reverse=run_radial(terrain,opt,times,[empty b],[empty a],0,0.2);
    finite=isfinite(forward.bottom_relative_db);
    assert(any(finite) && isequal(finite,isfinite(reverse.bottom_relative_db)));
    assert(max(abs(forward.bottom_relative_db(finite)-reverse.bottom_relative_db(finite)))<1e-12);
    fprintf('ROUGH_BOTTOM_RECIPROCITY_PASS\n');
end

function test_rough_bottom_original_strength()
    cfg = reverberation_param();
    opt = cfg.options;
    assert(opt.ReverberationBottomRoughness == 0.2, '海底粗糙度默认值应沿用 0.2。');
    water_speed = 1492;
    bottom = [180, 1, 1630, 1.7, 1.6, 0, 0, 0, 0, 0];
    angle = 78;
    expected = v2_bottom_strength(water_speed, bottom, angle, angle, 0.2, -27, cosd(angle), cosd(angle));
    actual = fun_Scatter_intensity_Lambert3D_bot(water_speed, bottom, angle, angle, ...
        opt.ReverberationBottomRoughness, opt.ReverberationBottomMuDb);
    assert(abs(actual / expected - 1) < 1e-12, '新 S4 海底散射核应与 Kirchhoff/GO/Smith 公式一致。');
    % 验证 roughness==0 退化为纯 Lambert 漫散射
    lam = fun_Scatter_intensity_Lambert3D_bot(water_speed, bottom, angle, angle, 0, -27);
    assert(abs(lam - 10^(-27/10)*sind(angle)^2) < 1e-14, 'roughness==0 须关闭粗糙项。');
    fprintf('ROUGH_BOTTOM_V2_FORMULA_PASS\n');
end

function test_rough_bottom_original_path_sum()
    opt = analytic_options();
    times = opt.ReverberationTimeStepS * (1:10);
    terrain = [0 180; 0.1 180];
    empty = arrival([], [], [], []);
    angles = [65; 86];
    delay = [0.18; 0.34];
    amplitude = [0.8; 1.6];
    paths = arrival(amplitude, delay, [0; 0], angles);
    radial = run_radial(terrain, opt, times, [empty paths], [empty paths], 0, 0.2);

    bottom = [180, 1, 1600, 1.6, 0, 0, 0, 0, 0, 0];
    [incident, reciprocal] = ndgrid(angles);
    strength = arrayfun(@(a,b)v2_bottom_strength(1500, bottom, a, b, 0.2, ...
        opt.ReverberationBottomMuDb, cosd(a), cosd(b)), incident, reciprocal);
    one_leg_power = amplitude.^2;
    pair_power = pi * 100^2 * (one_leg_power * one_leg_power.') .* strength;
    pair_delay = delay + delay.';
    expected = overlap_power(pair_delay, pair_power, times, ...
        opt.ReverberationTimeStepS, opt.PulseDurationS);
    assert_curve(radial.bottom_relative_db, expected);
    fprintf('ROUGH_BOTTOM_V2_PATH_SUM_PASS\n');
end

function strength = v2_bottom_strength(water_speed, bottom, incident, reciprocal, roughness, mu_db, ti, tr)
    mu = 0;
    if mu_db > -Inf, mu = 10^(mu_db / 10); end
    diffuse = mu * sind(incident) * sind(reciprocal);
    if roughness == 0
        strength = diffuse;
        return;
    end
    vz = sind(incident) + sind(reciprocal);
    vpar_sq = (ti + tr)^2;
    q = vpar_sq / (vz^2);
    sin_loc = min(1, max(0, 0.5 * vz * sqrt(1 + q)));
    R2 = sonar_bottom_reflection_power(water_speed, sin_loc, bottom);
    S_bi = 1 / (1 + smith_lambda(incident, roughness) + smith_lambda(reciprocal, roughness));
    rough = (1 - pi * mu) * S_bi * (R2 / (8 * pi * roughness^2)) * (1 + q)^2 * exp(-q / (2 * roughness^2));
    strength = diffuse + rough;
end

function lam = smith_lambda(theta_deg, s)
    if theta_deg >= 90
        lam = 0;
        return;
    end
    v = tand(theta_deg) / (sqrt(2) * s);
    if v > 27
        lam = 0;
    else
        lam = 0.5 * (exp(-v^2) / (sqrt(pi) * v) - erfc(v));
    end
end

function test_rough_bottom_hemisphere()
    c=1500;
    bottom=[180,1,1600,1.6,1.6,0,0,0,0,0];
    grazing=linspace(1e-3,90,4001);
    cosine=cosd(grazing);
    radians=deg2rad(grazing);
    roughness=[0.2,0.5,1.0];
    fluxes=zeros(size(roughness));
    for k=1:numel(roughness)
        sigma=roughness(k);
        actual=fun_Scatter_intensity_Lambert3D_bot(c,bottom,90,grazing,sigma,-Inf,0,cosine);
        fluxes(k)=2*pi*trapz(radians,actual.*cosine);
        assert(fluxes(k)>0 && fluxes(k)<=1+1e-6, 'S4 粗糙散射半球通量须满足被动能量守恒。');
        combined=fun_Scatter_intensity_Lambert3D_bot(c,bottom,90,grazing,sigma,-27,0,cosine);
        assert(2*pi*trapz(radians,combined.*cosine)<=1+1e-6, '漫散射与粗糙散射合成通量须 ≤ 1。');
    end
    invalid=false;
    try
        fun_Scatter_intensity_Lambert3D_bot(c,bottom,90,90,0,-4);
    catch err
        assert(strcmp(err.identifier,'sonar:ScatteringEnergy'));
        invalid=true;
    end
    assert(invalid,'超过能量上限的海底漫散射输入应被拒绝。');
    fprintf('ROUGH_BOTTOM_HEMISPHERE_ENERGY_PASS flux=%.6f,%.6f,%.6f\n',fluxes);
end

function test_flat_single_path()
    opt=analytic_options();
    opt.CenterFrequencyHz=3000;
    opt.WaterAbsorptionModel='none';
    c=1500;
    r=300;
    source=40;
    depth=source+r*tand(17.25);
    bottom=[depth,1,c,1,0];
    path_length=hypot(r,depth-source);
    top_reflected_length=hypot(r,depth+source);
    window=(path_length+top_reflected_length)/(2*c);
    opt.BeamRayCount=181;
    [first,info]=mono_flat_boundary_paths(r/1000,depth,c,source,opt,bottom,window);
    opt.BeamRayCount=361;
    opt.BeamMinAngleDeg=-88.5;
    opt.BeamMaxAngleDeg=89.5;
    second=mono_flat_boundary_paths(r/1000,depth,c,source,opt,bottom,window);
    assert(isequaln(first,second) && info.ray_fan_independent, '物理路径不应随数值射线扇变化。');
    direct=first(1,2);
    assert(direct.Narr==1 && direct.NumTopBnc==0 && direct.NumBotBnc==0);
    assert(abs(abs(direct.A)^2*path_length^2-1)<1e-12 && abs(direct.delay-path_length/c)<1e-14, ...
        '唯一直达路径应具有精确的球面扩展功率及几何时延。');
    assert(abs(direct.SrcDeclAngle-17.25)<1e-12 && abs(direct.RcvrDeclAngle-17.25)<1e-12);
    fprintf('FLAT_SINGLE_PHYSICAL_PATH_FAN_INVARIANT_PASS\n');
end

function test_flat_near_boundary_sources()
    opt=analytic_options();
    opt.WaterAbsorptionModel='none';
    opt.PulseDurationS=0.022;
    opt.ReverberationTimeStepS=0.001;
    opt.BottomSoundSpeedMps=1500;
    opt.BottomDensityGcm3=1;
    opt.BottomAttenuationDbPerWavelength=0;
    c=1500;
    h=100;
    r=20;
    bottom=[h,1,c,1,0];
    for source=[0.5,99.5]
        [paths,info]=mono_flat_boundary_paths(r/1000,h,c,source,opt,bottom,0.3);
        lengths=hypot(r,[source,h-source,h+source]);
        expected_amp=[1,1,-1]./lengths;
        expected_launch=atan2d([-source,h-source,-(h+source)],r);
        expected_incidence=atan2d([-source,h-source,h+source],r);
        assert(isequal(info.boundary_depth_m,[0,h]) && isequal([paths.Narr],[1,2]));
        assert(max(abs([paths(1).A;paths(2).A].'./expected_amp-1))<1e-12);
        assert(max(abs([paths(1).delay;paths(2).delay].'-lengths/c))<1e-14);
        assert(max(abs([paths(1).SrcDeclAngle;paths(2).SrcDeclAngle].'-expected_launch))<1e-12);
        assert(max(abs([paths(1).RcvrDeclAngle;paths(2).RcvrDeclAngle].'-expected_incidence))<1e-12);
        assert(isequal([paths(1).NumTopBnc;paths(2).NumTopBnc].',[0,0,1]) && ...
            all([paths(1).NumBotBnc;paths(2).NumBotBnc]==0));
    end

    % 两端均靠近真边界，沿独立镜像几何直接算出海面整条时序。
    [ship,pattern]=radial_fixture(0.5,99.5,0);
    terrain=[0 h;0.04 h];
    ssp=[0 h;c c];
    times=opt.ReverberationTimeStepS*(1:300);
    flat=fun_computation_RL_TimeAngle_ForMon2('',terrain,r/1000,ssp,h,ship,opt,pattern,pattern,0,times);
    lengths=hypot(r,[0.5,99.5]);
    assert(flat.surface_receiver_depth_m==0 && flat.bottom_receiver_depth_m==h && ...
        strcmp(flat.path_quality.method,'flat_image_paths'));
    scatter=10^(opt.ReverberationSurfaceMuDb/10)*prod(([0.5,99.5]./lengths).^2);
    peak_power=pi*40^2*scatter/prod(lengths.^2);
    expected=overlap_power(sum(lengths)/c,peak_power,times,opt.ReverberationTimeStepS,opt.PulseDurationS);
    assert_curve(flat.surface_relative_db,expected);
    opt.BeamRayCount=181;
    opt.BeamMinAngleDeg=-10;
    opt.BeamMaxAngleDeg=10;
    opt.BoundaryInsetM=10;
    opt.RayStepM=2;
    alternate=fun_computation_RL_TimeAngle_ForMon2('',terrain,r/1000,ssp,h,ship,opt,pattern,pattern,0,times);
    assert(isequaln(flat,alternate),'平底真边界解不依赖数值扇角、内缩量或积分步长。');
    fprintf('FLAT_TRUE_BOUNDARIES_NEAR_SOURCE_PASS\n');
end

function test_legacy_parameters(mat_file, dat_file)
    explicit = ~isempty(mat_file) || ~isempty(dat_file);
    if ~explicit
        project=fileparts(fileparts(mfilename('fullpath')));
        historical=fullfile(project,'Mono_Rev_code');
        mat_file=fullfile(historical,'reverberation_param.mat');
        dat_file=fullfile(historical,'sound_field_workspace','reverberation_param.dat');
    end
    if ~isfile(mat_file) || ~isfile(dat_file)
        assert(~explicit, 'sonar:LegacyParameterFile', ...
            '显式指定的历史参数文件不存在：%s / %s', string(mat_file), string(dat_file));
        fprintf('LEGACY_DAT_MAT_FIXTURE_UNAVAILABLE\n');
        return
    end
    mat=read_legacy_reverberation_params(mat_file);
    dat=read_legacy_reverberation_params(dat_file);
    assert(isequal(mat,dat) && numel(mat)==3 && all(arrayfun(@(p)size(p.terrain,1)==36,dat)), ...
        '旧 DAT 与 MAT 导入的逐平台配置不一致。');
    fprintf('LEGACY_DAT_MAT_PARAMETER_PARITY_PASS\n');
end

function opt = analytic_options()
    cfg = reverberation_param();
    opt = cfg.options;
    opt.CenterFrequencyHz = 400;
    opt.PulseDurationS = 0.24;
    opt.ReverberationTimeStepS = 0.1;
    opt.ReverberationBottomMuDb = -20;
end

function radial = run_radial(terrain, opt, times, transmit, receive, receiver_gain_db, roughness, bottom)
    if nargin<7, roughness=0; end
    depth_m = max(terrain(:, 2));
    ssp = [0 depth_m; 1500 1500];
    [ship,pattern]=radial_fixture(40,60,receiver_gain_db);
    if nargin<8, bottom=[depth_m,1,1600,1.6,0,0,0,0,0,0]; end
    r=terrain(end,1)/2;
    local_depth=interp1(terrain(:,1),terrain(:,2),r,'linear');
    reference=struct('bottom',bottom,'roughness',roughness, ...
        'load_arrivals',@(rd)injected_arrivals(rd,local_depth,transmit,receive));
    radial=fun_computation_RL_TimeAngle_ForMon2('',terrain,r, ...
        ssp,depth_m,ship,opt,pattern,pattern,0,times,reference);
end

function [ship,pattern]=radial_fixture(source_depth,receive_depth,receiver_gain_db)
    ship = struct('depth_m', source_depth, 'receive_depth_m', receive_depth, ...
        'transmit_yaw_deg', 0, 'transmit_pitch_deg', 0, 'transmit_roll_deg', 0, ...
        'yaw_deg', 0, 'pitch_deg', 0, 'roll_deg', 0, 'receiver_gain_db', receiver_gain_db);
    pattern = struct('azimuth_deg', [0 360], 'elevation_deg', [-90; 90], ...
        'gain_db', zeros(2), 'null_floor_db', 0);
end

function [transmit, receive, files] = injected_arrivals(rd, local_depth, transmit, receive)
    assert(isequal(rd(:),[0;local_depth]), '模拟两腿应使用同一组实际界面深度。');
    files = {};
end

function item = arrival(amplitude, delay_s, imaginary_delay_s, angle_deg)
    n = numel(amplitude);
    item = struct('Narr', n, 'A', amplitude, 'delay', complex(delay_s, imaginary_delay_s), ...
        'SrcDeclAngle', angle_deg, 'RcvrDeclAngle', angle_deg, ...
        'NumTopBnc', zeros(1, n), 'NumBotBnc', zeros(1, n));
end

function power = overlap_power(delay_s, weight, right_s, dt, pulse_s)
    overlap_s = max(0, min(delay_s(:) + pulse_s, right_s) - max(delay_s(:), right_s - dt));
    power = sum(weight(:) .* overlap_s, 1) / dt;
end

function assert_curve(level_db, expected)
    assert(isequal(isfinite(level_db), expected > 0), '曲线的有效时间格不符。');
    assert(all(level_db(expected == 0) == -Inf), '零功率时间格应为负无穷 dB。');
    actual = 10.^(level_db(expected > 0) / 10);
    assert(max(abs(actual ./ expected(expected > 0) - 1)) < 1e-10, '线性功率与手算结果不符。');
end
