function gain_db = directivity_gain_3d_db(pattern, azimuth_deg, elevation_deg, ...
    yaw_deg, pitch_deg, roll_deg)
% 功能  查询给定世界方向在阵体方向图上的增益。
% 输入  pattern 为方向图结构体，azimuth_deg 和 elevation_deg 为标量或尺寸兼容数组（度），可选 yaw_deg、pitch_deg、roll_deg 为姿态角标量（度，默认均为 0）。
% 输出  gain_db 为对应查询角形状的增益数组（dB）。
% 逻辑  将方位归一并限幅仰角，非零姿态时用逆旋转转到本体坐标，再在 dB 表上双线性插值并施加零陷下限。
%DIRECTIVITY_GAIN_3D_DB 将世界来波观察方向转到本体坐标，再插值查询接收增益。
%   pattern：load_3d_directivity_pattern 返回的三维方向图结构体。
%   azimuth_deg：世界水平观察方位，正北为 0°、顺时针为正。
%   elevation_deg：沿来波路径反向看向声源的观察仰角，水平为 0°、向下为正。
%   yaw_deg/pitch_deg/roll_deg：可选姿态角，默认均为 0°；依次以顺时针、
%   低头、右侧下沉为正。俯仰和观察仰角均以向下为正。
%   输出 gain_db 为 dB 增益；对路径能量应用时应使用 10.^(gain_db/10)。
%   查询角可为标量或兼容尺寸的数组，增益下限取 pattern.null_floor_db。

    if nargin < 4, yaw_deg = 0; end
    if nargin < 5, pitch_deg = 0; end
    if nargin < 6, roll_deg = 0; end
    body_to_world = directivity_rotation_matrix(yaw_deg, pitch_deg, roll_deg);

    azimuth_query_deg = mod(double(azimuth_deg), 360);
    elevation_query_deg = max(-90, min(90, double(elevation_deg)));
    if ~isequal(body_to_world, eye(3))
        % 先将方位/仰角转为北—东—下单位向量，再乘逆旋转矩阵 R.'。
        % 将标量方位/仰角扩展到查询数组尺寸，旋转后恢复原有数组形状。
        north = cosd(elevation_query_deg) .* cosd(azimuth_query_deg);
        east = cosd(elevation_query_deg) .* sind(azimuth_query_deg);
        down = sind(elevation_query_deg) + zeros(size(north));
        body = body_to_world.' * [north(:).'; east(:).'; down(:).'];
        azimuth_query_deg = reshape(mod(atan2d(body(2,:), body(1,:)), 360), ...
            size(north));
        elevation_query_deg = reshape(atan2d(body(3,:), ...
            hypot(body(1,:), body(2,:))), size(north));
    end
    % 零姿态跳过坐标变换，保留原始查询结果；在 dB 表上进行双线性插值。
    gain_db = interp2(pattern.azimuth_deg, pattern.elevation_deg, ...
        pattern.gain_db, azimuth_query_deg, elevation_query_deg, ...
        'linear', pattern.null_floor_db);
    gain_db = max(gain_db, pattern.null_floor_db);
end
