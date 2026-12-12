function [branches,files]=mono_refine_boundary_corners(brackets,shoot,collision_tolerance)
% 功能  在海底折点两侧追踪各自的实射线，逐级压缩跨面的角区间。
% 输入  brackets 为原相邻角和几何撞击前缀，shoot 批量输出指定角的撞击序列。
% 输出  branches 为带原拓扑及角度的两侧节点，files 为原生诊断 RAY 文件。
% 逻辑  只接纳拓扑前缀一致的相邻平面。遇到第三分支或节点顺序混杂则标记未通过。
    count=numel(brackets);
    branches=repmat(struct('nodes',{{}},'valid',true,'reason','ok'),size(brackets));
    for k=1:count
        b=brackets(k);
        branches(k).nodes={struct('alpha',b.angles(1),'hits',b.hits{1}), ...
            struct('alpha',b.angles(2),'hits',b.hits{2})};
    end

    files={};
    target_dist=max(0.02,16*collision_tolerance);
    for round_number=1:5
        requests=cell(1,count);
        for k=1:count
            if ~branches(k).valid, continue; end
            nodes=branches(k).nodes;
            if nodes{2}(1).alpha-nodes{1}(end).alpha<=1e-11, continue; end
            if round_number>3
                idx=brackets(k).first_hit;
                d1=abs(nodes{1}(end).hits(idx,1)-brackets(k).corner_m);
                d2=abs(nodes{2}(1).hits(idx,1)-brackets(k).corner_m);
                if d1<=target_dist && d2<=target_dist
                    continue
                end
            end
            angles=linspace(nodes{1}(end).alpha,nodes{2}(1).alpha,17);
            requests{k}=angles(2:end-1);
        end
        angles=unique([requests{:}]);
        if isempty(angles), break; end
        [samples,files{end+1}]=shoot(angles,round_number); %#ok<AGROW>
        for k=1:count
            [~,ids]=ismember(requests{k},angles);
            if isempty(ids), continue; end
            b=brackets(k);
            index=b.first_hit;
            nodes=branches(k).nodes;
            crossed=false;
            for id=ids
                hit=samples{id};
                if size(hit,1)<index || ~isequal(hit(1:index-1,7:12),b.hits{1}(1:index-1,7:12)) || ...
                        ~isequal(hit(index,[7,9:12]),b.hits{1}(index,[7,9:12]))
                    branches(k).valid=false;
                    branches(k).reason='prefix_or_topology_mismatch';
                    break
                end
                plane=hit(index,8);
                if isnan(plane) && abs(hit(index,1)-b.corner_m)<=8*collision_tolerance
                    continue
                end
                node=struct('alpha',angles(id),'hits',hit);
                if plane==b.hits{1}(index,8) && ~crossed
                    nodes{1}(end+1)=node;
                elseif plane==b.hits{2}(index,8)
                    nodes{2}(end+1)=node;
                    crossed=true;
                else
                    branches(k).valid=false;
                    if plane==b.hits{1}(index,8)
                        branches(k).reason='non_monotonic_plane_order';
                    else
                        branches(k).reason='third_plane_or_corner_hit';
                    end
                    break
                end
            end
            for side=1:2
                [~,order]=sort([nodes{side}.alpha]);
                nodes{side}=nodes{side}(order);
            end
            branches(k).nodes=nodes;
        end
    end

    % 缩小跨坡面角窗有时只在折点极近处留下密集样本，距折点较远的
    % 同侧只有原角扇端点。补测中间间隔，使单侧极限可用两个可分辨的割线。
    offset_min=max(.002,4*collision_tolerance);
    requests=nan(count,2);
    for k=1:count
        if ~branches(k).valid, continue; end
        b=brackets(k);
        for side=1:2
            nodes=branches(k).nodes{side};
            [distance,order]=sort(arrayfun(@(node)abs(node.hits(b.first_hit,1)-b.corner_m),nodes));
            offsets=distance-distance(1);
            if distance(1)>target_dist || nnz(offsets>=offset_min)~=1 || ...
                    abs(order(end)-order(end-1))~=1, continue; end
            min_probe_offset=max(offset_min,offsets(end-1));
            if offsets(end)<=min_probe_offset, continue; end
            probe_offset=(min_probe_offset+offsets(end))/2;
            fraction=(probe_offset-offsets(end-1))/(offsets(end)-offsets(end-1));
            endpoints=[nodes(order(end-1)).alpha,nodes(order(end)).alpha];
            alpha=endpoints(1)+fraction*diff(endpoints);
            if min(endpoints)<alpha && alpha<max(endpoints), requests(k,side)=alpha; end
        end
    end
    angles=unique(requests(isfinite(requests))).';
    if isempty(angles), return; end
    [samples,files{end+1}]=shoot(angles,6);
    for k=1:count
        b=brackets(k);
        index=b.first_hit;
        for side=1:2
            alpha=requests(k,side);
            if ~isfinite(alpha), continue; end
            hit=samples{angles==alpha};
            if size(hit,1)<index || ~isequal(hit(1:index,7:12),b.hits{side}(1:index,7:12))
                branches(k).valid=false;
                branches(k).reason='same_side_probe_topology_mismatch';
                continue
            end
            nodes=branches(k).nodes{side};
            nodes(end+1)=struct('alpha',alpha,'hits',hit);
            [~,order]=sort([nodes.alpha]);
            branches(k).nodes{side}=nodes(order);
        end
    end
end
