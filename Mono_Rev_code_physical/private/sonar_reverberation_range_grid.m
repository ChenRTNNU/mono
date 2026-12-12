function [ranges_km, edges_km, info] = sonar_reverberation_range_grid(bty_km_m, extent_km, max_step_km, pulse_s, min_sound_speed_mps, adaptive, max_cells, source_clearance_km, roughness) 
% 功能  生成混响径向散射环带网格（对齐地形坡折点并按脉宽时延跨度自适应细分）。
% 输入  bty_km_m 为 N×2 距离（km）与水深（m）剖面（从 0 起递增），extent_km 为散射域半径（km），
%       max_step_km 为最大允许环宽（km，对应 ReverberationRangeStepKm），pulse_s 为脉宽（s），
%       min_sound_speed_mps 为水体最小声速（m/s），adaptive 为逻辑标量（默认 true），
%       可选 max_cells 为单径向环带预算上限（默认 25000）。
%       可选 roughness 为粗糙微元单轴 RMS 斜率，0 不增加粗糙项角宽细分。
%       可选 source_clearance_km 为源处收发端距海面或海底的最小垂向间距（km）。
% 输出  ranges_km 为 1×M 各环带中点距离（km），edges_km 为 1×(M+1) 环带边界（km），
%       info 为结构体，记录模式、实际最大环宽、直达时延跨度上界、坡折对齐数及预算状态。
% 逻辑  adaptive=true 时以 max_step_km 为上限，将初始直达双程时延跨度控制在 <= pulse_s/8
%       （斜坡段计入 sec(beta) 斜距因子），并把全部内部坡折点设为精确环带边界以避免中点压角。
    if nargin < 9 || isempty(roughness), roughness=0; end
    validateattributes(roughness,{'numeric'},{'real','finite','scalar','nonnegative'});
    if nargin < 6 || isempty(adaptive), adaptive = true; end
    if nargin < 7 || isempty(max_cells), max_cells = 25000; end
    if nargin < 8 || isempty(source_clearance_km), source_clearance_km = Inf; end
    validateattributes(bty_km_m, {'numeric'}, {'real','finite','2d','ncols',2});
    assert(size(bty_km_m, 1) >= 2 && bty_km_m(1, 1) == 0 && all(diff(bty_km_m(:, 1)) > 0), ...
        'sonar:ReverberationRangeGrid', '地形剖面须从 0 km 起递增且至少包含两点。');
    validateattributes(extent_km, {'numeric'}, {'scalar','real','finite','positive'});
    assert(extent_km <= bty_km_m(end, 1) + 1e-12, ...
        'sonar:ReverberationRangeGrid', '散射域半径不得超出地形剖面终点。');
    validateattributes(max_step_km, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(pulse_s, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(min_sound_speed_mps, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(adaptive, {'logical'}, {'scalar'});
    validateattributes(max_cells, {'numeric'}, {'scalar','integer','positive'});
    validateattributes(source_clearance_km, {'numeric'}, {'real','scalar','positive'});

    extent_km = min(double(extent_km), double(bty_km_m(end, 1)));
    max_step_km = double(max_step_km);
    pulse_s = double(pulse_s);
    c_min = double(min_sound_speed_mps);

    if ~adaptive
        intervals = extent_km / max_step_km;
        n = max(1, ceil(intervals - 8 * eps(intervals)));
        edges_km = linspace(0, extent_km, n + 1);
        edges_km(end) = extent_km;
        ranges_km = 0.5 * (edges_km(1:end-1) + edges_km(2:end));
        max_width_km = max(diff(edges_km));
        info = struct('mode', 'fixed_uniform', 'cell_count', numel(ranges_km), ...
            'max_step_km', max_step_km, 'target_step_km', max_step_km, ...
            'actual_max_width_km', max_width_km, ...
            'max_direct_delay_span_s', 2 * max_width_km * 1000 / c_min, ...
            'corner_count', 0, 'budget_limited', false);
        return;
    end

    % 初始目标：直达双程时延跨度 <= pulse_s / 8（即 dr <= c_min * pulse_s / 16），且不超过 max_step_km。
    delay_step_km = (c_min * pulse_s) / (16 * 1000);
    target_step_km = min(max_step_km, delay_step_km);

    % 提取散射域内的真实物理坡折点作为精确环带边界，避免环带跨坡折或中点压角。
    seg_r = double(bty_km_m(:, 1));
    seg_z = double(bty_km_m(:, 2));
    slopes = diff(seg_z) ./ (1000 * diff(seg_r));
    corner_mask = abs(diff(slopes)) > 1e-10;
    raw_corners = seg_r(find(corner_mask) + 1);
    raw_corners = raw_corners(raw_corners > 1e-6 & raw_corners < extent_km - 1e-6);
    breakpoints = merge_breakpoints([0; raw_corners(:); extent_km], 1e-6);
    n_seg = numel(breakpoints) - 1;

    seg_slopes = zeros(n_seg, 1);
    for j = 1:n_seg
        mid_r = 0.5 * (breakpoints(j) + breakpoints(j + 1));
        idx = find(seg_r <= mid_r, 1, 'last');
        idx = min(max(idx, 1), numel(slopes));
        seg_slopes(j) = slopes(idx);
    end
    seg_lengths = diff(breakpoints);
    seg_factors = hypot(1, seg_slopes);

    [counts, budget_limited, effective_step_km] = allocate_segment_counts( ...
        seg_lengths, seg_factors, target_step_km, max_cells);

    total_cells = sum(counts);
    edges_km = zeros(1, total_cells + 1);
    cursor = 1;
    for j = 1:n_seg
        sub = linspace(breakpoints(j), breakpoints(j + 1), counts(j) + 1);
        edges_km(cursor:cursor + counts(j)) = sub;
        cursor = cursor + counts(j);
    end
    edges_km(1) = 0;
    edges_km(end) = extent_km;
    cell_factors = repelem(seg_factors(:).', counts(:).');
    [edges_km,cell_factors,near_source_budget_limited] = refine_near_source( ...
        edges_km,cell_factors,source_clearance_km,max_cells,roughness);
    ranges_km = 0.5 * (edges_km(1:end-1) + edges_km(2:end));

    widths_km = diff(edges_km);
    % 计算每个环带的斜坡修正直达时延跨度上界。
    max_delay_span_s = max(2 * widths_km * 1000 .* cell_factors / c_min);
    info = struct('mode', 'adaptive_delay_corner_aligned', ...
        'cell_count', numel(ranges_km), ...
        'max_step_km', max_step_km, ...
        'target_step_km', target_step_km, ...
        'effective_step_km', effective_step_km, ...
        'actual_max_width_km', max(widths_km), ...
        'max_direct_delay_span_s', max_delay_span_s, ...
        'corner_count', max(0, numel(breakpoints) - 2), ...
        'budget_limited', budget_limited || near_source_budget_limited, ...
        'source_clearance_km', source_clearance_km, ...
        'roughness',roughness, ...
        'near_source_added_cells',numel(ranges_km)-total_cells);
end

function [edges,factors,budget_limited] = refine_near_source(edges,factors,clearance,max_cells,roughness)
% 近源扩展和入射角在斜距尺度上快速变化。用 u=asinh(r/clearance)
% 细分已有环带使 du<=1/4；dr/du 为当前斜距，网格可随距离逐渐放宽。
    budget_limited=false;
    if ~isfinite(clearance), return; end
    scaled=asinh(edges/clearance);
    du=0.25;
    % The GO exponential has angular width s. asinh spacing resolves h*s
    % near normal incidence without imposing that spacing at large ranges.
    if roughness>0, du=min(du,roughness/4); end
    counts=max(1,ceil(diff(scaled).*factors.^2/du));
    if all(counts==1), return; end
    if sum(counts)>max_cells
        budget_limited=true;
        return;
    end
    refined=zeros(1,sum(counts)+1);
    refined(1)=edges(1);
    last=cumsum(counts)+1;
    refined(last)=edges(2:end);
    for k=find(counts>1)
        u=linspace(scaled(k),scaled(k+1),counts(k)+1);
        refined(last(k)-counts(k)+1:last(k)-1)=clearance*sinh(u(2:end-1));
    end
    edges=refined;
    factors=repelem(factors,counts);
end

function bp = merge_breakpoints(points, min_gap_km)
    points = sort(points(:));
    bp = points(1);
    for k = 2:numel(points) - 1
        if points(k) - bp(end) >= min_gap_km && points(end) - points(k) >= min_gap_km
            bp(end + 1, 1) = points(k); %#ok<AGROW>
        end
    end
    bp(end + 1, 1) = points(end);
end

function [counts, budget_limited, effective_step_km] = allocate_segment_counts(seg_lengths, seg_factors, target_step_km, max_cells)
    effective_step_km = target_step_km;
    raw = (seg_lengths .* seg_factors) / effective_step_km;
    counts = max(1, ceil(raw - 8 * eps(raw)));
    budget_limited = false;
    if sum(counts) <= max_cells, return; end

    budget_limited = true;
    % 若受单径向单元数预算约束，按总斜距弧长重新标定步长。
    available = max(numel(seg_lengths), max_cells);
    effective_step_km = sum(seg_lengths .* seg_factors) / max(1, available - numel(seg_lengths));
    raw = (seg_lengths .* seg_factors) / effective_step_km;
    counts = max(1, ceil(raw - 8 * eps(raw)));
    while sum(counts) > max_cells && any(counts > 1)
        excess = sum(counts) - max_cells;
        reducible = find(counts > 1);
        [~, order] = sort(counts(reducible), 'descend');
        take = reducible(order(1:min(numel(order), excess)));
        counts(take) = counts(take) - 1;
    end
end
