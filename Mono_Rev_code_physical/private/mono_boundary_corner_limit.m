function [limit,guard,info]=mono_boundary_corner_limit(nodes,first,tail,corner,collision_tolerance)
% 功能  估计同一物理分支在海底折点处的单侧距离极限。
% 输入  nodes 为该分支上按发射角排列的射线，first/tail 为撞击序号。
% 输出  limit 和 guard 为米，info 记录诊断原因。缺少近折点节点、非单调或不稳定时返回 NaN。
% 逻辑  按距折点的底面撞击距离检查单调性。用邻近样本测得的斜率估计极限，
%       给未采样区留出测量保护区。保护区中的候选继续记为未解析。
    limit=NaN;
    guard=NaN;
    info=struct('reason','too_few_nodes','min_corner_distance_m',NaN,'secant_rel_diff',NaN);
    if numel(nodes)<3, return; end
    first_range=arrayfun(@(node)node.hits(first,1),nodes);
    tail_range=arrayfun(@(node)node.hits(tail,1),nodes);
    [distance,order]=sort(abs(first_range-corner));
    info.min_corner_distance_m=distance(1);
    same_side=all(first_range<corner) || all(first_range>corner);
    if ~same_side
        info.reason='mixed_corner_sides';
        return
    end
    if distance(1)>max(0.02,16*collision_tolerance)
        info.reason='nearest_node_too_far_from_corner';
        return
    end
    tail_range=tail_range(order);
    changes=diff(tail_range);
    if ~(all(changes>0) || all(changes<0))
        info.reason='non_monotonic_tail_range';
        return
    end

    % 选择与最近节点有可分辨间隔的样本，避免在补射线分辨率以下估导数。
    offsets=distance-distance(1);
    j=find(offsets>=max(.002,4*collision_tolerance),1);
    if isempty(j) || j==numel(distance)
        info.reason='insufficient_secant_offset';
        return
    end
    next=j+1;
    secant=(tail_range([j,next])-tail_range(1))./offsets([j,next]);
    scale=max(abs(secant));
    if scale>0
        info.secant_rel_diff=abs(diff(secant))/scale;
    else
        info.secant_rel_diff=0;
    end
    if abs(diff(secant))>.15*scale
        info.reason='unstable_secant_slope';
        return
    end
    limit=tail_range(1)-distance(1)*secant(1);
    guard=2*abs(limit-tail_range(1))+ ...
        8*collision_tolerance*(1+scale)+distance(1)*abs(diff(secant));
    info.reason='ok';
end
