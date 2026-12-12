function total_db = sum_levels_db(level_db, dimension)
% 功能  沿给定维度按功率合成 dB 声级。
% 输入  level_db 为声级数组（dB），dimension 为求和维度的正整数。
% 输出  total_db 为沿 dimension 求和后的 dB 数组。
% 逻辑  先减去每组峰值以提高指数运算稳定性，再在功率域求和并还原 dB。
%SUM_LEVELS_DB 在能量域稳定叠加 dB 级，-Inf 表示零能量，不会被误当成 0 dB。
%   dimension 指定求和维度；使用最大值平移，避免高声级直接指数运算溢出。
    peak = max(level_db, [], dimension);
    shift = peak;
    shift(~isfinite(shift)) = 0;
    total_db = shift + 10*log10(sum(10.^((level_db-shift)/10), dimension));
end
