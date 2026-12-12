function [gate_power, in_window] = sonar_reverberation_gate_average(bin_power, dt, gate_start_s, pulse_s)
% 功能  对等间隔时间格的平均功率曲线，在完整目标门 [tg, tg+tau] 上做精确线性功率平均。
% 输入  bin_power 为长度为 N 的非负线性功率向量（格 j 对应 [(j-1)*dt, j*dt]），
%       dt 为时间格长（s），gate_start_s 为目标门起始时刻数组（s），pulse_s 为脉宽（s）。
% 输出  gate_power 为与 gate_start_s 同形的线性平均功率数组（窗外目标门为 NaN），
%       in_window 为同形逻辑数组，指示目标门 [tg, tg+tau] 是否完全落在 [0, N*dt] 内。
% 逻辑  按首末格精确重叠比例与内部整格非负累加求积分再除以 pulse_s，无差分抵消。
    validateattributes(bin_power, {'numeric'}, {'vector','nonempty','real','nonnan','>=',0});
    validateattributes(dt, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(gate_start_s, {'numeric'}, {'real','finite','nonnegative'});
    validateattributes(pulse_s, {'numeric'}, {'scalar','real','finite','positive'});

    bp = double(bin_power(:));
    n = numel(bp);
    dt = double(dt);
    tau = double(pulse_s);
    out_size = size(gate_start_s);
    tg = double(gate_start_s(:));

    window_end = n * dt;
    in_window_vec = (tg >= 0) & (tg + tau <= window_end + 1e-12 * max(1, window_end));
    gp = NaN(size(tg));

    active = find(in_window_vec);
    if ~isempty(active)
        a = tg(active) / dt;
        b = min((tg(active) + tau) / dt, n);
        first = floor(a) + 1;
        last = ceil(b);
        % 防浮点误差把刚好落在右端点的 last 推成 0 或 > n。
        first = min(max(first, 1), n);
        last = min(max(last, first), n);
        scale = dt / tau;
        for k = 1:numel(active)
            f = first(k);
            l = last(k);
            if f == l
                gp(active(k)) = bp(f);
            else
                w_first = f - a(k);
                w_last = b(k) - (l - 1);
                total = w_first * bp(f) + w_last * bp(l);
                if l - f > 1
                    total = total + sum(bp(f + 1:l - 1));
                end
                gp(active(k)) = total * scale;
            end
        end
    end

    gate_power = reshape(gp, out_size);
    in_window = reshape(in_window_vec, out_size);
end
