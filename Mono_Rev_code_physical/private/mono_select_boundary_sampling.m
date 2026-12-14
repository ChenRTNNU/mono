function [chosen,quality,files]=mono_select_boundary_sampling(beam,opt,env_depth,evaluate)
%MONO_SELECT_BOUNDARY_SAMPLING 分别检查角密度、角扇移相和积分步长的分层误差预算。
%   Step 2 (S5.1 / RT-4a):
%     - 保留全局相对线性 L1 作为总能量诊断与历史容差兼容门限（BoundaryRelativeTolerance）；
%     - 新增显式局部 dB 误差门限（ReverberationBoundaryToleranceDb，默认 0.1 dB），
%       按海面/海底、脉冲尺度时间窗、距离单元/距离段及目标门分别核验，
%       对近零区采用有单位、可解释的绝对功率底（而非全局峰值 -40 dB 截断）；
%     - 路径完整性、角域覆盖、域截断、焦散与支持掩膜全部通过才允许 accepted=true。
    rel_tolerance=opt.BoundaryRelativeTolerance;
    db_tolerance=option_value(opt,'ReverberationBoundaryToleranceDb',0.1);
    pulse_s=option_value(opt,'PulseDurationS',0.1);
    dt=option_value(opt,'ReverberationTimeStepS',0.01);
    abs_power_floor=option_value(opt,'ReverberationFloorRelativePower',0);
    win_bins=max(1,round(pulse_s/max(dt,1e-9)));

    step=opt.RayStepM;
    if step==0, step=env_depth/10; end
    if isfield(opt,'ReverberationMode')
        if strcmp(opt.ReverberationMode,'balanced'), step=step/2; end
        chosen=evaluate(beam,step,'fan0');
        files=chosen.files;
        % 单次采样保留覆盖与未解析事件，不能宣称角度或步长收敛。
        quality=struct('method','bellhop_boundary_ray_tubes','mode',opt.ReverberationMode, ...
            'checked',false,'accepted',false,'history',[],'final_beam_count',chosen.beam_count, ...
            'final_ray_step_m',chosen.ray_step_m,'transmit',chosen.transmit,'receive',chosen.receive, ...
            'paired_support',chosen.paired_support,'possible_support',chosen.possible_support, ...
            'geometric_support',chosen.geometric_support,'pairable_support',chosen.pairable_support, ...
            'window_overlap_support',chosen.window_overlap_support, ...
            'nonzero_power_support',chosen.nonzero_power_support);
        return;
    end
    coarse=evaluate(beam,step,'fan0');
    files=coarse.files;
    history=cell(1,opt.BoundaryMaxRefinements);
    accepted=false;
    for level=1:opt.BoundaryMaxRefinements
        % 仅在上一轮角密度与移相均已满足且仅步长未收敛时跳过角加密，否则加倍角密度
        refine_angle=true;
        if level>1 && history{level-1}.density_db<=db_tolerance && ...
                history{level-1}.shift_db<=db_tolerance && ...
                history{level-1}.density_error<=rel_tolerance && ...
                history{level-1}.shift_error<=rel_tolerance && ...
                ~any(history{level-1}.unresolved_counts) && ...
                ~any(history{level-1}.support_changes)
            refine_angle=false;
        end
        if refine_angle
            beam(4)=2*beam(4)-1;
            fine=evaluate(beam,step,sprintf('fan%d',level));
            files=[files,fine.files]; %#ok<AGROW>
        else
            % Last iteration's selected fan already has this exact beam and step.
            fine=coarse;
        end
        delta=diff(beam(2:3))/(beam(4)-1);
        shifted_beam=beam+[0,delta/2,-delta/2,-1];
        shifted=evaluate(shifted_beam,step,sprintf('fan%d_shift',level));
        chosen=evaluate(beam,step/2,sprintf('fan%d_step',level));
        files=[files,shifted.files,chosen.files]; %#ok<AGROW>

        unresolved=[unresolved_paths(fine),unresolved_paths(shifted),unresolved_paths(chosen)];
        cmp_density=compare_layered(coarse,fine,win_bins,pulse_s,abs_power_floor);
        cmp_shift=compare_layered(fine,shifted,win_bins,pulse_s,abs_power_floor);
        cmp_step=compare_layered(fine,chosen,win_bins,pulse_s,abs_power_floor);

        density_error=cmp_density.global_l1;
        shift_error=cmp_shift.global_l1;
        step_error=cmp_step.global_l1;

        density_db=cmp_density.max_local_db;
        shift_db=cmp_shift.max_local_db;
        step_db=cmp_step.max_local_db;

        support_changes=[support_change(coarse,fine),support_change(fine,shifted),support_change(fine,chosen)];
        no_resolved_pairs=any(any(chosen.possible_support,1) & ~any(chosen.paired_support,1));

        history{level}=struct('beam_count',beam(4),'initial_step_m',step, ...
            'density_error',density_error,'shift_error',shift_error,'step_error',step_error, ...
            'density_db',density_db,'shift_db',shift_db,'step_db',step_db, ...
            'density_budget',cmp_density,'shift_budget',cmp_shift,'step_budget',cmp_step, ...
            'unresolved_counts',unresolved,'support_changes',support_changes, ...
            'no_resolved_pairs',no_resolved_pairs);

        rel_ok=max([density_error,shift_error,step_error])<=rel_tolerance;
        db_ok=max([density_db,shift_db,step_db])<=db_tolerance;
        integrity_ok=~any(unresolved) && ~any(support_changes) && ~no_resolved_pairs;
        accepted=rel_ok && db_ok && integrity_ok;
        if accepted, break; end
        coarse=chosen;
        step=step/2;
    end

    last_hist=history{level};
    error_budget=struct('db_tolerance',db_tolerance,'relative_l1_tolerance',rel_tolerance, ...
        'abs_power_floor_rel',abs_power_floor,'time_window_bins',win_bins, ...
        'max_density_db',last_hist.density_db,'max_shift_db',last_hist.shift_db, ...
        'max_step_db',last_hist.step_db, ...
        'density',last_hist.density_budget,'shift',last_hist.shift_budget,'step',last_hist.step_budget);

    quality=struct('method','bellhop_boundary_ray_tubes','accepted',accepted, ...
        'relative_tolerance',rel_tolerance,'db_tolerance',db_tolerance, ...
        'error_budget',error_budget, ...
        'history',[history{1:level}],'final_beam_count',chosen.beam_count, ...
        'comparison_unresolved_events',struct('density',path_events(fine), ...
            'shift',path_events(shifted),'step',path_events(chosen)), ...
        'final_ray_step_m',chosen.ray_step_m,'transmit',chosen.transmit,'receive',chosen.receive, ...
        'paired_support',chosen.paired_support,'possible_support',chosen.possible_support, ...
        'geometric_support',option_value(chosen,'geometric_support',chosen.paired_support), ...
        'pairable_support',option_value(chosen,'pairable_support',chosen.paired_support), ...
        'window_overlap_support',option_value(chosen,'window_overlap_support',chosen.paired_support), ...
        'nonzero_power_support',option_value(chosen,'nonzero_power_support',chosen.paired_support));
end

function n=unresolved_paths(sample)
    n=sample.transmit.unresolved_count+sample.receive.unresolved_count;
end

function events=path_events(sample)
    events=struct('transmit',sample.transmit.branch_completeness.unresolved_events, ...
        'receive',sample.receive.branch_completeness.unresolved_events);
end

function n=support_change(a,b)
    n=nnz(xor(a.paired_support,b.paired_support));
    if isfield(a,'nonzero_power_support') && isfield(b,'nonzero_power_support')
        n=max(n,nnz(xor(a.nonzero_power_support,b.nonzero_power_support)));
    end
end

function out=compare_layered(a,b,win_bins,pulse_s,abs_power_floor)
    l1_p=relative_l1(a.power,b.power);
    l1_c=relative_l1(a.cell_integral,b.cell_integral);
    global_l1=max([l1_p,l1_c]);

    % 1) 脉冲尺度时间窗局部 dB 误差（分别记录海面/海底）
    [tw_db,tw_idx,tw_fz]=window_db_error(a.power,b.power,win_bins,abs_power_floor);

    % 2) 距离段与逐距离单元能量局部 dB 误差（无时间箱边界微秒抖动，直接捕捉远场漏路径与锯齿）
    cell_floor=abs_power_floor*pulse_s;
    [rb_db,rb_idx]=range_band_db_error(a.cell_integral,b.cell_integral,cell_floor);
    [cl_db,cl_idx,cl_fz]=cell_db_error(a.cell_integral,b.cell_integral,cell_floor);

    % 3) 目标门局部 dB 误差（若调用方传入目标门，分别核验海面/海底及合功率）
    tg_db=[0,0,0];
    tg_idx=[0,0,0];
    tg_fz=0;
    if isfield(a,'target_gate_power') && isfield(b,'target_gate_power') && ...
            ~isempty(a.target_gate_power) && ~isempty(b.target_gate_power)
        pa_g=[a.target_gate_power;sum(a.target_gate_power,1)];
        pb_g=[b.target_gate_power;sum(b.target_gate_power,1)];
        [tg_db,tg_idx,tg_fz]=vector_db_error(pa_g,pb_g,abs_power_floor);
    end

    max_local_db=max([tw_db(:);rb_db(:);cl_db(:);tg_db(:)]);
    out=struct('global_l1',global_l1,'global_l1_power',l1_p,'global_l1_cell',l1_c, ...
        'max_local_db',max_local_db, ...
        'time_window_db',tw_db,'time_window_worst_bin',tw_idx,'time_window_false_zero',tw_fz, ...
        'range_band_db',rb_db,'range_band_worst',rb_idx, ...
        'cell_db',cl_db,'cell_worst',cl_idx,'cell_false_zero',cl_fz, ...
        'target_gate_db',tg_db,'target_gate_worst',tg_idx,'target_gate_false_zero',tg_fz);
end

function [max_db,worst_idx,false_zero]=window_db_error(pa,pb,win_bins,abs_floor)
    nt=size(pa,2);
    max_db=zeros(1,2);
    worst_idx=zeros(1,2);
    false_zero=0;
    if nt==0, return; end
    w=min(win_bins,nt);
    step=max(1,floor(w/2));
    starts=1:step:(nt-w+1);
    if isempty(starts), starts=1; end
    if starts(end)<nt-w+1, starts(end+1)=nt-w+1; end
    nw=numel(starts);
    wa=zeros(2,nw);
    wb=zeros(2,nw);
    for k=1:nw
        seg=starts(k):(starts(k)+w-1);
        wa(:,k)=mean(pa(:,seg),2);
        wb(:,k)=mean(pb(:,seg),2);
    end
    [max_db,wi,false_zero]=vector_db_error(wa,wb,abs_floor);
    for s=1:2
        if wi(s)>0, worst_idx(s)=starts(wi(s)); end
    end
end

function [max_db,worst_band]=range_band_db_error(ea,eb,cell_floor)
    n=size(ea,2);
    max_db=zeros(1,2);
    worst_band=zeros(1,2);
    if n==0, return; end
    nb=min(n,8);
    edges=round(linspace(0,n,nb+1));
    ba=zeros(2,nb);
    bb=zeros(2,nb);
    for k=1:nb
        idx=(edges(k)+1):edges(k+1);
        ba(:,k)=sum(ea(:,idx),2);
        bb(:,k)=sum(eb(:,idx),2);
    end
    [max_db,worst_band,~]=vector_db_error(ba,bb,cell_floor);
end

function [max_db,worst_cell,false_zero]=cell_db_error(ea,eb,cell_floor)
    n=size(ea,2);
    per_cell_floor=cell_floor/max(1,n);
    [max_db,worst_cell,false_zero]=vector_db_error(ea,eb,per_cell_floor);
end

function [max_db,worst_idx,false_zero]=vector_db_error(va,vb,abs_floor)
    nr=size(va,1);
    max_db=zeros(1,nr);
    worst_idx=zeros(1,nr);
    false_zero=0;
    for r=1:nr
        a=va(r,:);
        b=vb(r,:);
        pk=max([a,b,0]);
        if pk<=0, continue; end
        if abs_floor>0
            fl=abs_floor;
        else
            % 独立单位源模式：相对该边界峰值 -80 dB 以上的全部中远场分量均纳入局部 dB 检验
            fl=pk*1e-8;
        end
        active=max(a,b)>fl;
        if ~any(active), continue; end
        % 用带物理单位底的平滑对数比度量：有意义区等价于 |10log10(a/b)|，近零区自然过渡为绝对底
        diffs=zeros(size(a));
        diffs(active)=abs(10*log10((a(active)+fl)./(b(active)+fl)));
        false_zero=false_zero+nnz((a>10*fl & b==0) | (b>10*fl & a==0));
        [mv,mi]=max(diffs);
        max_db(r)=mv;
        if mv>0, worst_idx(r)=mi; end
    end
end

function delta=relative_l1(a,b)
    scale=max(sum(a,2),sum(b,2));
    active=scale>0;
    if ~any(active), delta=0; return; end
    distance=sum(abs(a-b),2);
    delta=max(distance(active)./scale(active));
end

function val=option_value(opt,name,default)
    val=default;
    if isstruct(opt) && isfield(opt,name) && ~isempty(opt.(name))
        val=opt.(name);
    end
end
