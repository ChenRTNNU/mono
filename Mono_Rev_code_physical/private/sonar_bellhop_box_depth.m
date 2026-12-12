function zbox_m = sonar_bellhop_box_depth(physical_bottom_depth_m, ...
    source_depth_m, receiver_depth_m)
% 功能  确定 Bellhop 计算框的深度下界。
% 输入  physical_bottom_depth_m 为正的海底深度标量，source_depth_m、receiver_depth_m 为非空非负深度数组，单位均为 m。
% 输出  zbox_m 为计算框深度标量（m）。
% 逻辑  取海底和所有收发点的最大深度，向上取整至厘米并加 10 m 的数值裕量。
%SONAR_BELLHOP_BOX_DEPTH 生成与物理海底分离的 Bellhop 深度计算边界。
%   计算框必须覆盖海底、声源和接收点，并在最深点下方保留数值裕量。
%   该裕量只控制射线追踪终止位置，不改变物理海底或声速剖面。

    validateattributes(physical_bottom_depth_m, {'numeric'}, ...
        {'real','finite','positive','scalar'});
    validateattributes(source_depth_m, {'numeric'}, ...
        {'real','finite','nonnegative','nonempty'});
    validateattributes(receiver_depth_m, {'numeric'}, ...
        {'real','finite','nonnegative','nonempty'});

    depth_margin_m = 10;
    deepest_required_m = max([physical_bottom_depth_m; ...
        source_depth_m(:); receiver_depth_m(:)]);
    zbox_m = ceil(deepest_required_m * 100) / 100 + depth_margin_m;
end
