function gate_power = sonar_reverberation_event_gates(delay, weights, gate_times_s, pulse_s, is_sorted)
% 功能  直接对路径对脉冲事件求目标门 [tg, tg+tau] 内的精确平均线性混响功率（与显示 dt 无关）。
% 输入  delay、weights 为等长到达时延（s）与非负线性功率数组；
%       gate_times_s 为目标门起始时刻数组（s）；pulse_s 为矩形脉宽（s）；
%       可选 is_sorted 为逻辑标量，指示 gate_times_s 已按升序排列（加速重复调用）。
% 输出  gate_power 为与 gate_times_s 同形的线性平均功率数组：
%       P_gate(tg) = (1/tau) * integral_{tg}^{tg+tau} sum_i w_i * 1_{[d_i, d_i+tau]}(t) dt
%                  = sum_i w_i * max(0, 1 - |tg - d_i| / tau)。
% 逻辑  全程仅做非负加法，杜绝强弱脉冲差分抵消；按有序目标门二分定位交叠区间以加速大网格。
    validateattributes(pulse_s, {'numeric'}, {'scalar','real','finite','positive'});
    out_size = size(gate_times_s);
    n_gates = numel(gate_times_s);
    if n_gates == 0
        gate_power = zeros(out_size);
        return;
    end
    d = double(delay(:));
    w = double(weights(:));
    assert(numel(d) == numel(w), 'sonar:ReverberationGateEvents', '时延与权重数组长度必须一致。');
    keep = isfinite(d) & isfinite(w) & (w > 0);
    d = d(keep);
    w = w(keep);
    if isempty(w)
        gate_power = zeros(out_size);
        return;
    end

    tau = double(pulse_s);
    if nargin >= 5 && is_sorted
        tg_sorted = double(gate_times_s(:));
        inv_idx = [];
    else
        [tg_sorted, ~, inv_idx] = unique(double(gate_times_s(:)));
    end
    m = numel(tg_sorted);
    acc = zeros(m, 1);

    d_min = min(d);
    d_max = max(d);
    % 仅与 (d_min - tau, d_max + tau) 相交的目标门才可能有非零交叠。
    lo = binary_search_gt(tg_sorted, d_min - tau);
    hi = binary_search_lt(tg_sorted, d_max + tau);
    if lo <= hi
        tg_win = tg_sorted(lo:hi).';
        nw = numel(tg_win);
        ne = numel(d);
        % 限制临时矩阵内存峰值（每次不超过约 1e6 个双精度元素）。
        chunk = max(1, floor(1e6 / max(1, nw)));
        for start_i = 1:chunk:ne
            end_i = min(ne, start_i + chunk - 1);
            dc = d(start_i:end_i);
            wc = w(start_i:end_i);
            overlap = max(0, 1 - abs(tg_win - dc) / tau);
            acc(lo:hi) = acc(lo:hi) + (wc.' * overlap).';
        end
    end

    if isempty(inv_idx)
        gate_power = reshape(acc, out_size);
    else
        gate_power = reshape(acc(inv_idx), out_size);
    end
end

function idx = binary_search_gt(sorted_vec, target)
    % 返回首个严格大于 target 的索引；若不存在则返回 numel+1。
    n = numel(sorted_vec);
    if n == 0 || sorted_vec(end) <= target, idx = n + 1; return; end
    if sorted_vec(1) > target, idx = 1; return; end
    l = 1; r = n;
    while l < r
        mid = floor((l + r) / 2);
        if sorted_vec(mid) <= target
            l = mid + 1;
        else
            r = mid;
        end
    end
    idx = l;
end

function idx = binary_search_lt(sorted_vec, target)
    % 返回末个严格小于 target 的索引；若不存在则返回 0。
    n = numel(sorted_vec);
    if n == 0 || sorted_vec(1) >= target, idx = 0; return; end
    if sorted_vec(end) < target, idx = n; return; end
    l = 1; r = n;
    while l < r
        mid = ceil((l + r) / 2);
        if sorted_vec(mid) >= target
            r = mid - 1;
        else
            l = mid;
        end
    end
    idx = l;
end
