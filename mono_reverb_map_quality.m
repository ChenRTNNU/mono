function quality = mono_reverb_map_quality(result)
%MONO_REVERB_MAP_QUALITY 地图、回放和 CSV 共用内核诊断；旧文件未知值保留 NaN。
    csv = struct('spatial_status',"unknown",'spatial_checked',NaN, ...
        'spatial_converged',NaN,'spatial_gate_checked',NaN, ...
        'spatial_gate_converged',NaN,'spatial_surface_time_converged',NaN, ...
        'spatial_bottom_time_converged',NaN,'spatial_total_time_converged',NaN, ...
        'spatial_max_gate_error_db',NaN,'spatial_max_time_error_db',NaN, ...
        'spatial_max_surface_time_error_db',NaN,'spatial_max_bottom_time_error_db',NaN, ...
        'spatial_max_total_time_error_db',NaN,'spatial_resolution_budget_limited',NaN, ...
        'spatial_comparison_budget_limited',NaN);
    label = '空间收敛状态未记录';
    if isfield(result,'spatial_convergence')
        s = result.spatial_convergence;
        fields = {'checked','converged','gate_converged','surface_time_converged', ...
            'bottom_time_converged','total_time_converged','max_gate_error_db','max_time_error_db'};
        for k = 1:numel(fields)
            if isfield(s,fields{k}), csv.(['spatial_' fields{k}]) = double(s.(fields{k})); end
        end
        if isequal(csv.spatial_checked,1)
            csv.spatial_status = "failed";
            label = '空间收敛未通过';
            if isequal(csv.spatial_converged,1)
                csv.spatial_status = "passed";
                label = '空间收敛通过';
            end
        elseif isequal(csv.spatial_checked,0)
            csv.spatial_status = "unchecked";
            label = '空间收敛未检查';
        end
    end
    radial = {};
    if isfield(result,'radials')
        radial = result.radials(~cellfun(@isempty,result.radials));
        if ~isempty(radial)
            states = cellfun(@(r)getfield_or(r,'spatial_convergence',struct()),radial,'UniformOutput',false);
            csv.spatial_gate_checked = all_field(states,'gate_checked');
            for name = {'surface','bottom','total'}
                csv.(['spatial_max_' name{1} '_time_error_db']) = max_field(states,[name{1} '_time_error_db']);
            end
            grid = cellfun(@(r)getfield_or(r,'spatial_grid_info',struct()),radial,'UniformOutput',false);
            csv.spatial_resolution_budget_limited = any_field(grid,'budget_limited');
            enabled = isfield(result,'params') && isfield(result.params,'options') && ...
                getfield_or(result.params.options,'ReverberationAdaptiveRangeGrid',false) && ...
                getfield_or(result.params.options,'ReverberationMaxSpatialRefinements',0)>0;
            if enabled
                limits = cellfun(@(r)comparison_budget(r,result.params.options),radial);
                if all(~isnan(limits)), csv.spatial_comparison_budget_limited = double(any(limits)); end
            end
        end
    end
    % Some historical results called an unchecked grid converged. Preserve
    % their curves while declining to export that as numerical verification.
    if isequal(csv.spatial_checked,0)
        csv.spatial_gate_checked = 0;
        for name = {'converged','gate_converged','surface_time_converged', ...
                'bottom_time_converged','total_time_converged'}
            field = ['spatial_' name{1}];
            if ~isnan(csv.(field)), csv.(field) = 0; end
        end
        for name = {'gate','time','surface_time','bottom_time','total_time'}
            csv.(['spatial_max_' name{1} '_error_db']) = NaN;
        end
    end
    if isequal(csv.spatial_resolution_budget_limited,1)
        label = [label '；角宽/时延网格预算不足'];
    elseif isequal(csv.spatial_comparison_budget_limited,1)
        label = [label '；二分比较预算不足'];
    end
    if isfield(result,'computation_mode')
        csv.computation_mode=string(result.computation_mode);
        csv.boundary_sampling_checked=double(result.boundary_sampling_checked);
        mode='快速预览';
        if strcmp(result.computation_mode,'balanced'), mode='平衡计算'; end
        label=[mode ' · 未做收敛比较'];
        if isequal(csv.spatial_resolution_budget_limited,1), label=[label ' · 网格预算不足']; end
        if ~isempty(radial)
            tx=cellfun(@(r)unresolved(r,'transmit'),radial);
            rx=cellfun(@(r)unresolved(r,'receive'),radial);
            csv.unresolved_bearings=sum(tx>0 | rx>0);
            csv.max_unresolved_tx=max(tx);
            csv.max_unresolved_rx=max(rx);
            if csv.unresolved_bearings>0
                label=sprintf('%s · %d 方位有未解析事件',label,csv.unresolved_bearings);
            end
        end
        % 只描述输出序列。末段零值可能来自采样、几何或数值下溢。
        names={'海面','海底'};
        components={'surface','bottom'};
        for j=1:2
            component=components{j};
            last=find(isfinite(result.([component '_relative_db'])),1,'last');
            field=[component '_last_nonzero_s'];
            csv.(field)=NaN;
            if isempty(last), continue; end
            csv.(field)=result.time_s(last);
            if result.time_s(end)-result.time_s(last)>=result.params.options.PulseDurationS
                label=sprintf('%s · %s %.6g s 后为零',label,names{j},result.time_s(last));
            end
        end
    elseif isfield(result,'boundary_sampling_passed') && ~result.boundary_sampling_passed
        label = [label '；抽样或加密未通过'];
    end
    flags = [csv.spatial_surface_time_converged,csv.spatial_bottom_time_converged,csv.spatial_total_time_converged];
    if isequal(csv.spatial_checked,1) && any(flags==0)
        if isequal(csv.spatial_converged,1)
            label = strrep(label,'空间收敛通过','目标门判据通过');
        end
        names = {'海面','海底','总量'};
        label = [label '；' strjoin(names(flags==0),'、') '逐格未通过'];
    end
    if isfield(result,'domain_status_by_bearing')
        csv.scattering_domain_status = string(strjoin(unique(result.domain_status_by_bearing,'stable'),';'));
    end
    quality = struct('label',label,'csv',csv);
end

function count=unresolved(r,side)
    count=getfield_or(getfield_or(r.path_quality,side,struct()),'unresolved_count',0);
end

function limited = comparison_budget(radial,opt)
    limited = NaN;
    if ~isfield(radial,'range_km') || ~isfield(radial,'spatial_grid_info') || ...
            ~isfield(radial.spatial_grid_info,'cell_count') || ...
            ~isfield(radial,'spatial_convergence') || ~isfield(radial.spatial_convergence,'converged')
        return;
    end
    initial = radial.spatial_grid_info.cell_count;
    final = numel(radial.range_km);
    levels = log2(final/initial);
    if initial<=0 || abs(levels-round(levels))>1e-8, return; end
    % A skipped next level is budget-limited only if configured refinements
    % remained. Exhausting the user's level limit is a different diagnosis.
    limited = double(final>12500 && round(levels)<opt.ReverberationMaxSpatialRefinements && ...
        ~radial.spatial_convergence.converged);
end

function value = getfield_or(s,name,fallback)
    value = fallback;
    if isfield(s,name), value = s.(name); end
end

function value = all_field(states,name)
    value = NaN;
    if all(cellfun(@(s)isfield(s,name),states))
        value = double(all(cellfun(@(s)s.(name),states)));
    end
end

function value = any_field(states,name)
    value = NaN;
    if all(cellfun(@(s)isfield(s,name),states))
        value = double(any(cellfun(@(s)s.(name),states)));
    end
end

function value = max_field(states,name)
    value = NaN;
    if all(cellfun(@(s)isfield(s,name),states))
        values = cellfun(@(s)s.(name),states);
        if all(~isnan(values)), value = max(values); end
    end
end
