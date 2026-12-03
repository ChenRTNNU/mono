function test_mono_reverberation_revised(legacy_directory)
% 用人工到达路径核对散射、功率和时间积分。测试不启动 Bellhop。
    if nargin<1 || isempty(legacy_directory)
        project=fileparts(fileparts(mfilename('fullpath')));
        legacy_directory=fullfile(project,'Mono_Rev_code');
        if ~isfolder(legacy_directory)
            legacy_directory=fullfile(fileparts(project),'act2','Mono_Rev_code');
        end
    end
    test_rectangular_pulse();
    test_surface_path_pairs();
    test_bottom_slopes();
    test_bottom_slope_break();
    test_disabled_boundaries();
    test_rough_bottom_reciprocity();
    test_rough_bottom_original_strength();
    test_rough_bottom_original_path_sum();
    if isfolder(legacy_directory)
        test_legacy_parameters(legacy_directory);
    else
        fprintf('LEGACY_DAT_MAT_PARAMETER_PARITY_SKIPPED (%s)\n',legacy_directory);
    end
    fprintf('MONO_REVERBERATION_ANALYTIC_PASS\n');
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
    assert(radial.surface_receiver_depth_m > 0 && radial.bottom_receiver_depth_m < 180 && ...
        radial.surface_receiver_depth_m < radial.bottom_receiver_depth_m, ...
        '界面两侧的采样深度必须位于水内。');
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
    assert(opt.ReverberationBottomRoughness == 0.2, '海底粗糙度默认值应沿用原模型的 0.2。');
    water_speed = 1492;
    bottom = [180, 1, 1630, 1.7, 1.6, 0, 0, 0, 0, 0];
    angle = 78;
    expected = original_bottom_strength(water_speed, bottom, angle, angle, 0.2, -27);
    actual = fun_Scatter_intensity_Lambert3D_bot(water_speed, bottom, angle, angle, ...
        opt.ReverberationBottomRoughness, opt.ReverberationBottomMuDb);
    assert(abs(actual / expected - 1) < 1e-12, '相同掠射角下应保持原粗糙散射强度。');
    fprintf('ROUGH_BOTTOM_ORIGINAL_EQUAL_ANGLE_PASS\n');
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
    strength = arrayfun(@(a,b)original_bottom_strength(1500, bottom, a, b, 0.2, ...
        opt.ReverberationBottomMuDb), incident, reciprocal);
    one_leg_power = amplitude.^2;
    pair_power = pi * 100^2 * (one_leg_power * one_leg_power.') .* strength;
    pair_delay = delay + delay.';
    % 两程路径集合相同时，互换的路径对在同一时格贡献等权功率。
    expected = overlap_power(pair_delay, pair_power, times, ...
        opt.ReverberationTimeStepS, opt.PulseDurationS);
    assert_curve(radial.bottom_relative_db, expected);
    fprintf('ROUGH_BOTTOM_ORIGINAL_PATH_SUM_PASS\n');
end

function strength = original_bottom_strength(water_speed, bottom, incident, reciprocal, roughness, mu_db)
    % 原式只使用入射侧反射幅值。单基地时的角度比可写成平均掠射角的余切。
    loss = bottom(5) * log(10) / (40 * pi);
    index = water_speed / bottom(3) * (1 - 1i * loss);
    normal = sqrt(index^2 - cosd(incident)^2);
    impedance = bottom(4) * sind(incident);
    reflection = abs((impedance - normal) / (impedance + normal));
    angular_ratio_sq = cotd((incident + reciprocal) / 2)^2;
    shape = (1 + angular_ratio_sq)^2 * exp(-angular_ratio_sq / (2 * roughness^2));
    strength = 10^(mu_db / 10) * sind(incident) * sind(reciprocal) + reflection * shape;
end

function test_legacy_parameters(historical)
    mat=read_legacy_reverberation_params(fullfile(historical,'reverberation_param.mat'));
    dat=read_legacy_reverberation_params(fullfile(historical,'sound_field_workspace','reverberation_param.dat'));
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

function radial = run_radial(terrain, opt, times, transmit, receive, receiver_gain_db, roughness)
    if nargin<7, roughness=0; end
    depth_m = max(terrain(:, 2));
    ssp = [0 depth_m; 1500 1500];
    ship = struct('depth_m', 40, 'receive_depth_m', 60, ...
        'transmit_yaw_deg', 0, 'transmit_pitch_deg', 0, 'transmit_roll_deg', 0, ...
        'yaw_deg', 0, 'pitch_deg', 0, 'roll_deg', 0, 'receiver_gain_db', receiver_gain_db);
    pattern = struct('azimuth_deg', [0 360], 'elevation_deg', [-90; 90], ...
        'gain_db', zeros(2), 'null_floor_db', 0);
    bottom = [depth_m, 1, 1600, 1.6, 0, 0, 0, 0, 0, 0];
    reference = struct('bottom', bottom, 'roughness', roughness, ...
        'load_arrivals', @(rd) injected_arrivals(rd, transmit, receive));
    radial = fun_computation_RL_TimeAngle_ForMon2('', terrain, terrain(end, 1)/2, ...
        ssp, depth_m, ship, opt, pattern, pattern, 0, times, reference);
end

function [transmit, receive, files] = injected_arrivals(rd, transmit, receive)
    % 单径向点只有一组海面和海底深度。两程使用同一坐标轴。
    assert(issorted(rd) && numel(rd) == 2, '模拟到达应使用同一组水侧深度。');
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
