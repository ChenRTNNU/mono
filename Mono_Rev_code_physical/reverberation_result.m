function result = reverberation_result(varargin)
%REVERBERATION_RESULT 计算独立混响算例，并保存 MAT、CSV 和三分量曲线。
%   参数与 fun_computation_RL_Main 相同。直接运行可计算默认平底算例。
    result=fun_computation_RL_Main(varargin{:});
    out=result.output_dir;
    save(fullfile(out,'reverberation_result.mat'),'result');
    curves=table(result.time_s(:),result.surface_relative_db(:), ...
        result.bottom_relative_db(:),result.total_relative_db(:),result.time_domain_complete(:), ...
        'VariableNames',{'time_s','surface_relative_db','bottom_relative_db','total_relative_db','time_domain_complete'});
    writetable(curves,fullfile(out,'reverberation_result.csv'));

    fig=figure('Visible','off','Color','w','Position',[100 100 900 750]);
    close_fig=onCleanup(@()close(fig));
    data=curves{:,2:4};
    data(~isfinite(data))=NaN;
    layout=tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
    labels={'海面','海底','总混响'};
    colors=[0.10 0.38 0.74; 0.78 0.18 0.16; 0.20 0.23 0.27];
    for k=1:3
        ax=nexttile(layout);
        plot(ax,curves.time_s,data(:,k),'-','Color',colors(k,:),'LineWidth',1.25);
        xlim(ax,[0 result.time_s(end)]);
        grid(ax,'on');
        title(ax,labels{k});
    end
    xlabel(layout,'发射后时间 (s)'); ylabel(layout,'单位源相对混响级 (dB)');
    heading=sprintf('%g Hz 单基地边界混响',result.params.options.CenterFrequencyHz);
    if ~result.boundary_sampling_passed, heading=[heading '（抽样检查未通过）']; end
    if ~result.domain_complete || any(~result.time_domain_complete)
        heading=[heading '（部分时窗散射域不完整）'];
    end
    title(layout,heading);
    exportgraphics(fig,fullfile(out,'reverberation_result.png'),'Resolution',150);
    fprintf('混响计算完成。结果目录 %s\n',out);
end
