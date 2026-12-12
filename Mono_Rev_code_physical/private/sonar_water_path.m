function [wet_bty,status] = sonar_water_path(bty)
% 功能  提取从声源开始的连续水域。
% 输入  bty 为 N×2 径向剖面，列为距离（km）及水深（m），非正水深表示陆地。
% 输出  wet_bty 为首个陆地点之前的剖面，status 为 'water' 或 'blocked_by_land'。
% 逻辑  在第一个陆地点截断，若截断前有缺失或无穷深度则抛出地形缺测错误。
%SONAR_WATER_PATH 保留首个陆地点前的已知连续水域；缺测不作为陆地。
    stop=find(bty(:,2)<=0,1);
    if isempty(stop), stop=size(bty,1)+1; end
    if any(~isfinite(bty(1:stop-1,2)))
        error('sonar:MissingBathymetry','Missing bathymetry before the end of the connected water path.');
    end
    wet_bty=bty(1:stop-1,:);
    status='water';
    if stop<=size(bty,1), status='blocked_by_land'; end
end
