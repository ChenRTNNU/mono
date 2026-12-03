function cfg = reverberation_param()
%REVERBERATION_PARAM 独立单基地混响算例的默认输入，可在调用前覆盖字段。
    cfg.source_depth_m = 100;                 % 同一声呐的发射和接收深度
    cfg.ssp_m_mps = [0 1500; 180 1500];        % 两列分别为深度 (m) 和声速 (m/s)
    cfg.terrain_km_m = [0 180; 30 180];        % 两列分别为距离 (km) 和水深 (m)
    cfg.azimuth_deg = 0;                      % 平底全向时，一条剖面代表整圆
    cfg.maximum_range_km = 30;
    cfg.range_step_km = 0.05;
    cfg.duration_s = 50;

    cfg.transmit_pattern_file = '';           % 空值表示全向，可填项目格式的 MAT
    cfg.receive_pattern_file = '';
    cfg.transmit_attitude_deg = [0 0 0];       % 艏向、俯仰、横滚
    cfg.receive_attitude_deg = [0 0 0];
    cfg.receiver_gain_db = 0;

    cfg.options = struct('CenterFrequencyHz',200,'PulseDurationS',0.5, ...
        'ReverberationTimeStepS',0.01,'ReverberationSurfaceMuDb',-40, ...
        'ReverberationBottomMuDb',-27,'BottomSoundSpeedMps',1600, ...
        'BottomDensityGcm3',1.6,'BottomAttenuationDbPerWavelength',1.6, ...
        'BeamMinAngleDeg',-89,'BeamMaxAngleDeg',89,'BeamRayCount',721, ...
        'BoundaryInsetM',1,'ReverberationBottomRoughness',0.2, ...
        'WaterAbsorptionModel','thorp','RayStepM',0);
end
