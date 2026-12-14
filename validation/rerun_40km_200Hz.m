function app = rerun_40km_200Hz(visible)
% 将本文件复制到并行版混响地图项目根目录，在该目录运行 rerun_40km_200Hz。
% 原文件 default__40km_2000hz_balance.mat 内的实际频率为 200 Hz。
% 仅打开 App，不自动计算。计算完成后选择总混响图，应用 7 到 7.1 s 时窗。
    if nargin<1, visible='on'; end
    s=mono_reverb_map_environment('defaults','gebco');
    assert(isfield(s,'bearing_workers') && isfield(s,'parallel_budget_mib'), ...
        '请使用带并行进程和磁盘预算设置的混响地图版本。');
    % 默认路径随项目位置生成。非标准目录可在此处填写本机路径。
    % s.database_root = 'D:data';  % 内含 WOA 和 Sediment
    % s.gebco_file = 'D:dataGEBCOGEBCO_2022.nc';
    % s.bellhop_executable = 'D:	oolsellhop.exe';
    s.bounds_deg=[111.72 112.28 14.75 15.25];
    s.longitude=112;
    s.latitude=15;
    s.tx_depth_m=100;
    s.rx_depth_m=15;
    s.woa_period=0;
    s.ssp_file='';
    s.bottom_override=[];
    s.computation_mode='balanced';
    s.maximum_range_km=40;
    s.bearing_count=36;
    s.range_step_km=0.1;
    s.duration_s=50;
    s.display_window_s=0.1;
    s.bearing_workers=4;
    s.parallel_budget_mib=4096;
    s.options.CenterFrequencyHz=200;
    s.options.PulseDurationS=0.1;
    s.options.ReverberationTimeStepS=0.01;
    s.options.ReverberationSurfaceMuDb=-40;
    s.options.ReverberationBottomMuDb=-27;
    s.options.ReverberationBottomRoughness=0.2;
    s.options.WaterAbsorptionModel='thorp';
    s.options.BeamMinAngleDeg=-89.9;
    s.options.BeamMaxAngleDeg=89.9;
    s.options.RayStepM=0;
    s.options.ReverberationExtendScatteringDomain=true;
    s.options.ReverberationReduceRefinement=true;
    s.options.MaxAuxRaysPerRound=512;
    s.options.ReverberationBatchLimitMiB=320;
    s.options.ReverberationKeepIntermediateRays=false;
    s.options.ReverberationReuseProfiles=true;
    s.options.ReverberationDetailLimitPerKind=16;
    app=mono_reverb_map_app(s,visible);
    if nargout==0, assignin('base','monoReverbMapApp',app); end
end
