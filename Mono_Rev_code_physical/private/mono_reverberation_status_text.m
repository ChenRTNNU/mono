function suffix = mono_reverberation_status_text(result)
% 计算导出和 MAT 重绘共用的标题后缀。旧结果可能没有单独的检查标记。
    suffix='';
    if isfield(result,'boundary_sampling_checked') && ~result.boundary_sampling_checked
        mode='';
        if isfield(result,'computation_mode')
            switch char(result.computation_mode)
                case 'quick'
                    mode='快速模式，';
                case 'balanced'
                    mode='平衡模式，';
            end
        end
        suffix=['（' mode '未做收敛检查）'];
    elseif isfield(result,'boundary_sampling_passed') && ~result.boundary_sampling_passed
        suffix='（抽样检查未通过）';
    end
    if (isfield(result,'domain_complete') && ~all(result.domain_complete(:))) || ...
            (isfield(result,'time_domain_complete') && ~all(result.time_domain_complete(:)))
        suffix=[suffix '（部分时窗散射域不完整）'];
    end
end
