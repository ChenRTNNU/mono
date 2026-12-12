function power=mono_reverberation_pulse_bins(delay,weights,dt,pulse_s,n)
% 功能  在等间隔时间格内累积矩形脉冲的平均功率。
% 输入  delay 和 weights 是等长的到达时延（s）及线性功率数组，dt 为格长（s），pulse_s 为脉宽（s），n 为时间格数。
% 输出  power 为 1×n 线性平均功率行向量。
% 逻辑  裁剪到时间窗，按覆盖比例累计首尾格。用区间树为整格累加功率，避免强弱脉冲差分抵消。
%MONO_REVERBERATION_PULSE_BINS 各时间格内的矩形脉冲平均功率。
    start=delay(:)/dt;
    stop=min(start+pulse_s/dt,n);
    w=weights(:);
    keep=start<stop & w>0;
    start=start(keep);
    stop=stop(keep);
    w=w(keep);
    if isempty(w), power=zeros(1,n); return; end

    first=floor(start)+1;
    last=ceil(stop);
    same=first==last;
    split=~same;
    bins=[first(same);first(split);last(split)];
    parts=[w(same).*(stop(same)-start(same)); ...
        w(split).*(first(split)-start(split));w(split).*(stop(split)-last(split)+1)];
    power=accumarray(bins,parts,[n,1]).';

    % 将完整覆盖的范围拆成二叉树区间。叶节点沿祖先累加，避免强脉冲
    % 结束时用差分抵消掉仍有效的弱脉冲。
    interior=last-first>1;
    if ~any(interior), return; end
    leaves=2^nextpow2(n);
    left=leaves+first(interior);
    right=leaves+last(interior)-2;
    w=w(interior);
    node_power=zeros(2*leaves-1,1);
    while ~isempty(w)
        take_left=mod(left,2)==1;
        take_right=mod(right,2)==0;
        nodes=[left(take_left);right(take_right)];
        values=[w(take_left);w(take_right)];
        if ~isempty(nodes)
            node_power=node_power+accumarray(nodes,values,size(node_power));
        end
        left=floor((left+take_left)/2);
        right=floor((right-take_right)/2);
        keep=left<=right;
        left=left(keep);
        right=right(keep);
        w=w(keep);
    end
    block=1;
    while block<leaves
        parents=node_power(block:2*block-1);
        children=2*block:4*block-1;
        node_power(children)=node_power(children)+repelem(parents,2,1);
        block=2*block;
    end
    power=power+node_power(leaves:leaves+n-1).';
end
