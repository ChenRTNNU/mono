function ssp = sound_speed_profile_for_depth(profile, max_depth_m, munk_step_m)
% 功能  将声速剖面裁到指定计算水深。
% 输入  profile 为已载入的剖面配置结构体，max_depth_m 为正的计算水深（m），munk_step_m 为 Munk 采样正步长（m）。
% 输出  ssp 为 2×N 矩阵，行分别为覆盖 0 至最大水深的深度（m）和声速（m/s）。
% 逻辑  按 Munk 标记生成默认剖面。外部剖面保留内部采样点，端点线性插值或使用最邻近样本值。
%SOUND_SPEED_PROFILE_FOR_DEPTH 将所选剖面适配到当前 Bellhop 环境深度。
%   profile 由 load_sound_speed_profile 返回。自定义剖面在线性插值范围外使用
%   最近端点声速恒值延伸，并保证输出包含 0 m 和 max_depth_m 两个端点。

    validateattributes(max_depth_m, {'numeric'}, ...
        {'real','finite','positive','scalar'});
    validateattributes(munk_step_m, {'numeric'}, ...
        {'real','finite','positive','scalar'});
    if profile.is_munk
        ssp = munk_sound_speed_profile(max_depth_m, munk_step_m);
        return;
    end

    source_depth = profile.data(:,1);
    source_speed = profile.data(:,2);
    inside = source_depth > 0 & source_depth < max_depth_m;
    output_depth = unique([0; source_depth(inside); max_depth_m]);
    output_speed = interp1(source_depth, source_speed, output_depth, ...
        'linear', NaN);
    output_speed(output_depth <= source_depth(1)) = source_speed(1);
    output_speed(output_depth >= source_depth(end)) = source_speed(end);
    ssp = [output_depth.'; output_speed.'];
end
