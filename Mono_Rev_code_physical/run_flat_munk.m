%% 平底 Munk 深海声道，发射与接收位于同一点
% 在 Mono_Rev_code_physical 下运行。变声速传播需要外部 Bellhop。
assert(strcmpi(which('reverberation_result'), ...
    fullfile(fileparts(mfilename('fullpath')),'reverberation_result.m')), ...
    '请切换到此脚本所在目录，避免调用其他版本的混响程序。');

%% 水深、声速与收发几何
water_depth_m = 5000;
depth_step_m = 10;
cfg = reverberation_param();
cfg.source_depth_m = 1300;
cfg.receiver_depth_m = cfg.source_depth_m;
cfg.azimuth_deg = 0;                  % 水平各向同性，一条剖面代表整圆
cfg.maximum_range_km = 10;
cfg.range_step_km = 0.05;
cfg.duration_s = 12;
cfg.terrain_km_m = [0 water_depth_m; cfg.maximum_range_km water_depth_m];
% c0 = 1500 m/s，声道轴和尺度均为 1300 m，epsilon = 0.00737。
cfg.ssp_m_mps = munk_sound_speed_profile(water_depth_m,depth_step_m).';

%% 声学参数和计算模式
cfg.options.ReverberationMode = 'balanced';   % 可改为 'quick'
cfg.options.CenterFrequencyHz = 200;
cfg.options.PulseDurationS = 0.5;
cfg.options.ReverberationTimeStepS = 0.01;
cfg.options.ReverberationSurfaceMuDb = -40;
cfg.options.ReverberationBottomMuDb = -27;
cfg.options.ReverberationBottomRoughness = 0.2;
cfg.options.BottomSoundSpeedMps = 1600;
cfg.options.BottomDensityGcm3 = 1.6;
cfg.options.BottomAttenuationDbPerWavelength = 1.6;
cfg.options.WaterAbsorptionModel = 'thorp';
cfg.options.ReverberationKeepIntermediateRays = false;  % 分批清理中间文件
cfg.bellhop_executable = '';          % 跨目录使用时可填 Bellhop 绝对路径

%% 保存单位源相对混响级的 MAT、CSV 和 PNG
result = reverberation_result(cfg);
disp(result.output_dir)
