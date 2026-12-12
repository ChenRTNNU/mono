function diagnostics=mono_boundary_pair_windows(diagnostics,other_paths,window_end,other_complete)
% 功能  用另一腿的已解析路径标记折点候选的双程时间窗相关性。
% 输入  diagnostics 为单腿诊断，other_paths 为另一腿各界面单元路径，window_end 为时间窗右端（s），
%       可选 other_complete 指明另一腿路径集合是否已完整（默认 true）。
% 输出  diagnostics 附各根最早配对时间。只有对腿完整且全部已求根的最早配对均在时窗外才标记 outside_window。
% 逻辑  路径保留原功率、时延和抽样验收状态。实际曲线仍由两腿配对及矩形脉冲分箱计算。
    if nargin<4 || isempty(other_complete)
        other_complete=true;
    end
    for k=1:numel(diagnostics.corner_candidates)
        entry=diagnostics.corner_candidates(k);
        if isempty(entry.root_delay_s), continue; end
        other=other_paths(entry.cell_index,entry.boundary);
        if other.Narr==0, continue; end
        entry.earliest_pair_s=entry.root_delay_s+min(real(other.delay));
        if other_complete && strcmp(entry.status,'root') && all(entry.earliest_pair_s>=window_end)
            entry.status='outside_window';
        end
        diagnostics.corner_candidates(k)=entry;
    end
end
