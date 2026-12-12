function body_to_world = directivity_rotation_matrix(yaw_deg, pitch_deg, roll_deg)
% 功能  把艏向、俯仰与横滚转换成坐标旋转矩阵。
% 输入  yaw_deg、pitch_deg、roll_deg 为有限实数标量（度），分别以北向东转、低头和右侧下沉为正。
% 输出  body_to_world 为 3×3 正交矩阵，将本体前、右、下坐标转为世界北、东、下坐标。
% 逻辑  归一化姿态角后，依次构造绕下轴、右轴和前轴的旋转矩阵并相乘。
%DIRECTIVITY_ROTATION_MATRIX 根据三个姿态角生成本体到世界坐标的旋转矩阵。
%   输入：yaw_deg 为水平偏转角，北向东转为正；pitch_deg 为俯仰角，低头为正、抬头为负；
%   roll_deg 为横滚角，右侧下沉为正。单位均为度，要求有限实数标量。
%   输出：body_to_world 为 3×3 正交矩阵，本体坐标为“前、右、下”，
%   世界坐标为“北、东、下”；零姿态时两套坐标重合。
%   采用内禀艏向—俯仰—横滚顺序；若 Ry 使用数学右手正角定义，
%   R = Rz(yaw)*Ry(-pitch)*Rx(roll)。
%   艏向绕下轴，俯仰绕转向后的右轴，横滚绕倾斜后的前轴。
%   列向量转换：世界方向 = R*本体方向；本体方向 = R.'*世界方向。

    validateattributes(yaw_deg, {'numeric'}, {'real','finite','scalar'}, ...
        mfilename, 'yaw_deg');
    validateattributes(pitch_deg, {'numeric'}, {'real','finite','scalar'}, ...
        mfilename, 'pitch_deg');
    validateattributes(roll_deg, {'numeric'}, {'real','finite','scalar'}, ...
        mfilename, 'roll_deg');
    % 各角度先独立转为 double，避免整数与小数混合输入时丢失小数部分。
    angles = mod([double(yaw_deg), double(pitch_deg), double(roll_deg)], 360);
    c = cosd(angles);
    s = sind(angles);
    yaw = [c(1), -s(1), 0; s(1), c(1), 0; 0, 0, 1];
    % 世界坐标第三轴向下，因此正俯仰应把本体前轴转向世界“下”轴。
    pitch = [c(2), 0, -s(2); 0, 1, 0; s(2), 0, c(2)];
    roll = [1, 0, 0; 0, c(3), -s(3); 0, s(3), c(3)];
    body_to_world = yaw * pitch * roll;
end
