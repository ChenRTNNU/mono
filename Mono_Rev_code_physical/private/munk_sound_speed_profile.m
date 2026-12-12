function ssp = munk_sound_speed_profile(max_depth_m, depth_step_m)
% 功能  采样固定参数的理想深海 Munk 声速剖面。
% 输入  max_depth_m 为正的最大深度（m），depth_step_m 为可选正步长（m），默认 10。
% 输出  ssp 为 2×N 数值矩阵，第一行深度（m），第二行声速（m/s）。
% 逻辑  构造含海面和最大深度的采样网格，用固定声道尺度、声道轴和基准声速求剖面。
%MUNK_SOUND_SPEED_PROFILE 生成理想深海 Munk 声速剖面，供 Bellhop 水体环境使用。
%   max_depth_m：剖面终止深度（m）；depth_step_m：采样步长（m），默认 10。
%   输出 ssp 为 2×N 数组，第一行为向下为正的深度（m），第二行为声速（m/s）。
%   使用固定的典型声道参数，并保证包含 max_depth_m 端点；这不是实测温盐深剖面。

    if nargin < 2
        depth_step_m = 10;
    end
    validateattributes(max_depth_m, {'numeric'}, {'real','finite','positive','scalar'});
    validateattributes(depth_step_m, {'numeric'}, {'real','finite','positive','scalar'});

    depth_m = unique([0:depth_step_m:max_depth_m, max_depth_m]);
    % c0 为基准声速，epsilon 为扰动强度；声道轴深度与尺度深度均取 1300 m。
    c0 = 1500;
    epsilon = 0.00737;
    axis_depth_m = 1300;
    scale_depth_m = 1300;
    eta = 2 * (depth_m - axis_depth_m) / scale_depth_m;
    sound_speed_mps = c0 * (1 + epsilon * (eta + exp(-eta) - 1));
    ssp = [depth_m; sound_speed_mps];
end
