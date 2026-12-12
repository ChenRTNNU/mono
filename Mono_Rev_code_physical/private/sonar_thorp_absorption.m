function alpha_db_per_km = sonar_thorp_absorption(frequency_hz)
% 功能  计算 Thorp 水体吸收系数。
% 输入  frequency_hz 为正、有限的频率标量或数组（Hz）。
% 输出  alpha_db_per_km 为同形的吸收系数数组（dB/km）。
% 逻辑  转为 kHz 后逐元素代入工程所用的 Thorp 经验关系，结果用于记录。
%SONAR_THORP_ABSORPTION 与本机 Acoustics Toolbox AttenMod.f90 一致，仅用于记录。
% 实际吸收由 Bellhop CVWT 沿声线积分，不能再将此值乘距离加到 TL。
    validateattributes(frequency_hz,{'numeric'},{'real','finite','positive'});
    f2=(frequency_hz/1000).^2;
    alpha_db_per_km=0.0033+0.11*f2./(1+f2)+44*f2./(4100+f2)+0.0003*f2;
end
