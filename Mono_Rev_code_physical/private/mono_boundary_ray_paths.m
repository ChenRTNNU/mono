function [arr, diagnostics] = mono_boundary_ray_paths(base,bty,ssp,env_depth,source_depth,range_km,opt,bottom,beam,executable)
%MONO_BOUNDARY_RAY_PATHS 在真实界面上对同一拓扑的相邻几何声线求根。
%   返回距离×界面（海面、海底）的入射物理路径。幅值按射线管扩展及此前
%   的界面反射计算，当前界面的反射留给散射核。复时延虚部包含水体吸收。
%   ReverberationDiscardParsedRays=true 时，完整校验后立即释放原始 RAY，
%   保留 ENV/PRT/BTY/SBP 和求解诊断。默认保留 RAY。
%   Step 2 增强：
%     - 分层可审查诊断（分支完整性、角域覆盖、域截断、弱声线截断、焦散）
%     - 拓扑前缀驱动的局部补射（覆盖外域截断、有/无撞击、异界面切换与坡折后异界面）
%     - 跨 alpha=0 折射海面分支完整保留（含 g_+ > 2 g_- 与 direct_limit=Inf）
%     - 括号内部焦散折叠检测与单调子支拆分（区分根存在与 Airy 奇异区幅值有效性）
%     - 按最小距离/时窗自适应近垂直对数角阶梯与多阶近垂直覆盖检查
    ranges=1000*range_km(:);
    assert(~isempty(ranges) && all(ranges>0) && all(diff(ranges)>0), ...
        'sonar:BoundaryRayGrid','界面距离须为递增正值。');
    [folder,name]=fileparts(base);
    if isempty(folder), folder=pwd; end
    [ok,info]=fileattrib(folder);
    assert(ok && info.directory,'sonar:BellhopCaseDirectory','找不到算例目录。%s',folder);
    folder=info.Name;
    base=fullfile(folder,name);
    ray_file=[base '.ray'];
    prt_file=[base '.prt'];
    assert(~isfile(ray_file) && ~isfile(prt_file),'sonar:OutputExists','不能复用旧射线文件：%s',base);
    original_directory=pwd;
    restore_directory=onCleanup(@()cd(original_directory));
    cd(folder);

    step=0;
    if isfield(opt,'RayStepM'), step=opt.RayStepM; end
    effective_step=step;
    if effective_step==0, effective_step=env_depth/10; end
    % Bellhop ShortenStep 保留 1e-5 × nominal step 的最小推进量，反射坐标可略过界面。
    collision_tolerance=2e-5*effective_step+1e-5;
    zbox=sonar_bellhop_box_depth(env_depth,source_depth,env_depth/2);
    rbox=max(1.05*bty(end,1),bty(end,1)+0.001);

    terrain=bty;
    terrain(:,1)=terrain(:,1)*1000;
    slope=diff(terrain(:,2))./diff(terrain(:,1));
    % 相邻同斜率线段代表同一物理平面，不能因 BTY 多采样几个点而断开分支。
    physical_corner=abs(diff(slope))>1e-10;
    plane=cumsum([1;physical_corner]);
    corners=terrain(find(physical_corner)+1,1);
    % Cell geometry does not depend on the ray pair or its bounce count.
    segments=discretize(ranges,terrain(:,1));
    cell_z=terrain(segments,2)+reshape(slope(segments),[],1).*(ranges-terrain(segments,1));
    cell_speed=interp1(ssp(1,:),ssp(2,:),[0;cell_z],'linear');
    scatter_z=interp1(terrain(:,1),terrain(:,2),ranges,'linear');
    on_corner=false(size(ranges));
    if ~isempty(corners)
        nearest=interp1([corners(1)-1;corners;corners(end)+1], ...
            [corners(1);corners;corners(end)],ranges,'nearest','extrap');
        on_corner=abs(ranges-nearest)<1e-6;
    end
    speed_at=griddedInterpolant(ssp(1,:).',ssp(2,:).','linear','none');
    minimum_water_depth=min(terrain(:,2));
    maximum_water_depth=max(terrain(:,2));
    absorption_db_per_km=0;
    if strcmpi(opt.WaterAbsorptionModel,'thorp')
        absorption_db_per_km=sonar_thorp_absorption(opt.CenterFrequencyHz);
    end
    c_source=interp1(ssp(1,:),ssp(2,:),source_depth,'linear');
    c_min=min(ssp(2,:));
    c_max=max(ssp(2,:));
    omega=2*pi*opt.CenterFrequencyHz;
    max_time=Inf;
    if isfield(opt,'BoundaryMaxTravelTimeS'), max_time=opt.BoundaryMaxTravelTimeS; end
    reciprocal_depth=option_value(opt,'BoundaryReciprocalDepthM',[]);

    % Bellhop 弱声线截断参数检测与受控模式配置（支持 RG* 增益抬升与 R* 零截断参考）
    has_ext_env=(nargin('Writeenv_bellhop')>=14);
    rg_bottom_bc=option_value(opt,'BellhopRgBottomBc','A*');
    rg_sbp_boost_db=option_value(opt,'BellhopRgSbpBoostDb',500);
    if ~has_ext_env
        rg_bottom_bc='A*';
        rg_sbp_boost_db=0;
    end
    [amp_cutoff,controlled_bellhop]=detect_bellhop_amp_cutoff(opt,executable,rg_bottom_bc,rg_sbp_boost_db);
    rg_run_type=ternary_str(strcmp(rg_bottom_bc,'A*') && rg_sbp_boost_db>0,'RG*','RG');
    strict_weak_ray=option_value(opt,'StrictWeakRayCheck',false);
    max_trans_rounds=option_value(opt,'MaxTransitionRefinementRounds',5);
    max_fold_rounds=option_value(opt,'MaxFoldRefinementRounds',4);
    max_nonlin_rounds=option_value(opt,'MaxNonlinearRefinementRounds',2);
    max_aux_rays_per_round=option_value(opt,'MaxAuxRaysPerRound',2000);
    reduced=strcmp(option_value(opt,'ReverberationMode',''),'balanced') && ...
        option_value(opt,'ReverberationReduceRefinement',false);
    enable_nonlin_refinement=option_value(opt,'EnableNonlinearBracketRefinement',true);
    discard_parsed_rays=option_value(opt,'ReverberationDiscardParsedRays',false);
    validateattributes(discard_parsed_rays,{'logical'},{'scalar'});
    compact=~option_value(opt,'ReverberationKeepIntermediateRays',true) && ...
        ~option_value(opt,'ReverberationDeferCleanup',false);
    batch_peak=0;
    batch_count=0;
    batch_width_limit=Inf;
    if compact
        assert(usejava('jvm'),'sonar:RayWorkspace','节省磁盘模式需要 MATLAB JVM。');
    end

    % 确定基础角扇端点与是否启用自适应近垂直局部角阶梯
    if beam(1)==-929
        fan_min_base=double(beam(2));
        fan_max_base=double(beam(3));
        base_ray_count=double(beam(4));
    else
        fan_min_base=double(min(beam));
        fan_max_base=double(max(beam));
        base_ray_count=numel(beam);
    end
    auto_nv=option_value(opt,'AutoExtendNearVertical', ...
        (fan_min_base<=-85 && fan_max_base>=85));
    shift_frac=option_value(opt,'BoundaryShiftFraction',0);

    aux_ray_files={};
    discarded_ray_files={};
    corner_candidates=cell(0,1);
    % 大范围地图中同一折点可能覆盖大量距离格。只在显式设置上限时
    % 按类别保留诊断样本，不为超额样本复制反射历史。独立计算默认保留全部。
    detail_limit=option_value(opt,'ReverberationDetailLimitPerKind',Inf);
    validateattributes(detail_limit,{'numeric'},{'real','scalar','positive'});
    assert(isinf(detail_limit) || detail_limit==fix(detail_limit), ...
        'mono:DiagnosticLimit','每类诊断明细上限须为正整数或 Inf。');
    corner_counts=struct('root',0,'geometric_gap',0,'outside_window_bound',0,'unresolved',0);
    event_counts=struct();
    aux_call_counter=0;
    extra_rays=0;

    split_retries=0;
    [rays,primary_limit]=trace_fan(name,beam);

    item=struct('Narr',0,'A',zeros(0,1),'delay',complex(zeros(0,1)), ...
        'SrcDeclAngle',zeros(0,1),'RcvrDeclAngle',zeros(0,1), ...
        'NumTopBnc',zeros(0,1),'NumBotBnc',zeros(0,1));
    arr=repmat(item,numel(ranges),2);

    unresolved_events=empty_unresolved_events();
    uncovered_nv_details=empty_nv_details();
    relevant_trunc_details=empty_trunc_details();
    killed_details=empty_killed_details();
    caustic_events=empty_caustic_events();

    diagnostics=struct('ray_file',ray_file,'prt_file',prt_file,'ray_count',0, ...
        'mapped',zeros(numel(ranges),2),'unresolved_count',0, ...
        'near_caustic_brackets',0,'topology_break_pairs',0,'skipped_candidate_cells',0, ...
        'raw_topology_candidates',0,'corner_ray_files',{{}},'corner_candidates',struct([]), ...
        'uncovered_near_vertical_cells',zeros(1,2), ...
        'unclassified_boundary_events',0,'out_of_domain_rays',0, ...
        'trajectory_limit',primary_limit, ...
        'surface_direct_paths',zeros(0,6), ...
        'surface_direct_details',struct('cell_index',{},'range_m',{},'launch_deg',{}, ...
            'incidence_deg',{},'delay_s',{},'arc_length_m',{},'spreading',{},'power',{},'loss_db',{}), ...
        'unresolved_surface_direct_cells',zeros(0,1), ...
        'surface_direct_unresolved',struct('cell_index',{},'range_m',{},'reason',{}), ...
        'surface_direct_elapsed_s',0, ...
        'all_ray_files',{{ray_file}}, ...
        'refinement_ray_files',{{}}, ...
        'branch_completeness',struct('complete',true,'unresolved_events',unresolved_events), ...
        'angular_coverage',struct('fan_min_deg',fan_min_base,'fan_max_deg',fan_max_base, ...
            'base_ray_count',base_ray_count,'extra_near_vertical_angles_deg',zeros(0,1), ...
            'required_near_vertical_deg',[-89.9,89.9],'near_vertical_complete',true, ...
            'uncovered_near_vertical_details',uncovered_nv_details), ...
        'domain_truncation',struct('out_of_domain_rays',0,'benign_exit_rays',0, ...
            'relevant_truncation_rays',0,'negative_range_exit_rays',0, ...
            'scattering_max_range_m',ranges(end),'terrain_max_range_m',terrain(end,1), ...
            'relevant_truncation_details',relevant_trunc_details), ...
        'weak_ray_truncation',struct('run_type',rg_run_type,'bottom_bc',rg_bottom_bc, ...
            'sbp_boost_db',rg_sbp_boost_db,'amp_cutoff',amp_cutoff,'killed_ray_count',0, ...
            'relevant_killed_ray_count',0,'max_killed_one_way_power',0, ...
            'controlled_bellhop_used',controlled_bellhop,'killed_details',killed_details), ...
        'caustic',struct('fold_brackets_detected',0,'fold_subbranches_resolved',0, ...
            'near_caustic_amplitude_unsupported_count',0,'caustic_events',caustic_events));

    % 读取主角扇全部射线
    diagnostics.ray_count=numel(rays);
    if (compact || discard_parsed_rays) && ~diagnostics.trajectory_limit
        assert_primary_angles(rays);
        if ~compact, discard_ray_file(ray_file); end
    end

    % S2.5: 自适应近垂直局部角阶梯（按最小距离、时窗与声速比计算所需角域，移相不缩盲锥）
    nv_extra_angles=zeros(0,1);
    if auto_nv
        z_max=max(terrain(1,2),c_max*min(max_time,1e6));
        if ~isfinite(max_time), z_max=20*terrain(1,2); end
        delta_req=atand((ranges(1)*c_min)/(z_max*c_max));
        delta_target=max(1e-5,min(0.1,delta_req/4));
        diagnostics.angular_coverage.required_near_vertical_deg=[-(90-delta_req),90-delta_req];
        [nv_left,nv_right]=build_near_vertical_ladder(rays(1).alpha,rays(end).alpha,delta_target,shift_frac);
        nv_req=[nv_left(:);nv_right(:)];
        if ~isempty(nv_req)
            [nv_rays,nv_file]=shoot_aux_rays(nv_req,'nv_01');
            aux_ray_files{end+1}=nv_file; %#ok<AGROW>
            nv_extra_angles=[nv_extra_angles;nv_req]; %#ok<AGROW>
            rays=merge_rays_sorted(rays,nv_rays);
        end
        % 检查极端角多阶覆盖，若仍不足则再做一次自适应近垂直加密（受预算上限约束）
        uncov_chk=check_near_vertical_coverage(rays);
        if any(uncov_chk>0)
            delta_retry=max(1e-6,min(90-abs(rays(1).alpha),90-abs(rays(end).alpha))/16);
            [nv_left2,nv_right2]=build_near_vertical_ladder(rays(1).alpha,rays(end).alpha,delta_retry,shift_frac);
            nv_req2=[nv_left2(:);nv_right2(:)];
            if ~isempty(nv_req2)
                [nv_rays2,nv_file2]=shoot_aux_rays(nv_req2,'nv_02');
                aux_ray_files{end+1}=nv_file2; %#ok<AGROW>
                nv_extra_angles=[nv_extra_angles;nv_req2]; %#ok<AGROW>
                rays=merge_rays_sorted(rays,nv_rays2);
            end
        end
    end
    diagnostics.angular_coverage.fan_min_deg=rays(1).alpha;
    diagnostics.angular_coverage.fan_max_deg=rays(end).alpha;
    diagnostics.angular_coverage.extra_near_vertical_angles_deg=sort(nv_extra_angles);
    diagnostics.ray_count=numel(rays);

    % 汇总主扇+近垂直射线的轨迹分类与截断统计
    for ri=1:numel(rays)
        accumulate_ray_meta(rays(ri));
    end

    % 多阶近垂直覆盖检查（不仅检查 hits(1,:)，覆盖时窗内所有近垂直多途）
    [diagnostics.uncovered_near_vertical_cells,uncovered_nv_details]= ...
        check_near_vertical_coverage(rays);

    % 分层介质解析海面直达路径
    direct_timer=tic;
    [direct,unresolved_direct,direct_info]=mono_surface_direct_paths( ...
        ranges,terrain,ssp,source_depth,[rays(1).alpha,rays(end).alpha],max_time);
    diagnostics.surface_direct_elapsed_s=toc(direct_timer);
    diagnostics.surface_direct_paths=direct;
    diagnostics.unresolved_surface_direct_cells=unresolved_direct;
    diagnostics.surface_direct_unresolved=direct_info.unresolved_details;
    if rays(1).alpha<0 && ~isempty(rays(1).hits) && rays(1).hits(1,7)==1 && ...
            all(rays(1).hits(1,9:12)==0) && rays(1).hits(1,2)<=max_time && isfinite(direct_info.min_range_m)
        direct_uncov=nnz(ranges<direct_info.min_range_m);
        diagnostics.uncovered_near_vertical_cells(1)=max( ...
            diagnostics.uncovered_near_vertical_cells(1),direct_uncov);
    end
    if any(diagnostics.uncovered_near_vertical_cells>0)
        diagnostics.angular_coverage.near_vertical_complete=false;
        for s_nv=1:2
            if diagnostics.uncovered_near_vertical_cells(s_nv)>0
                add_unresolved_event('near_vertical_coverage',s_nv, ...
                    [rays(1).alpha,rays(end).alpha],[ranges(1),ranges(min(numel(ranges),diagnostics.uncovered_near_vertical_cells(s_nv)))], ...
                    (1:diagnostics.uncovered_near_vertical_cells(s_nv)).',NaN,'uncovered_near_vertical_cells');
            end
        end
    end
    diagnostics.angular_coverage.uncovered_near_vertical_details=uncovered_nv_details;

    % =========================================================================
    % Stage 3.2: 相邻射线拓扑前缀扫描 — 分类为匹配段、坡折括号、过渡括号
    % =========================================================================
    matched_segs=struct('pair_idx',{},'hit_index',{},'a',{},'b',{}, ...
        'alpha_left',{},'alpha_right',{},'exclude_left',{},'include_right',{},'sig',{});
    corner_breaks=struct('angles',{},'hits',{},'first_hit',{},'corner_m',{});
    transition_breaks=struct('angles',{},'left',{},'right',{},'first_hit',{},'kind',{});

    n_rays=numel(rays);
    for i=1:n_rays-1
        L=rays(i);
        R=rays(i+1);
        assert(R.alpha>L.alpha,'sonar:BoundaryRayRead','RAY 发射角须严格递增。');
        start_hit=1;
        is_last_pair=(i==n_rays-1);

        % S2.3 (RT-2): 跨 alpha=0 处理，按分支身份区分，不再以 ranges > direct_limit 误删折射分支
        if L.alpha<=0 && R.alpha>0
            handled_zero=false;
            if ~isempty(R.hits) && R.hits(1,7)==1 && all(R.hits(1,9:10)==0) && ...
                    R.hits(1,11)<=1 && R.hits(1,12)==0
                if can_continue_across_zero(ssp,source_depth,R.alpha,direct_info.zero_hit)
                    if direct_info.zero_hit(2)<=max_time || R.hits(1,2)<=max_time
                        % 左端 alpha=0 (f==0) 已由 mono_surface_direct_paths 登记；
                        % 仅排除 f==0 单点，保留所有 alpha>0 折射根（无论 b(1)>r0 或 b(1)<r0）。
                        next_same=false;
                        if i+2<=n_rays && ~isempty(rays(i+2).hits)
                            next_same=isequal(R.hits(1,7:12),rays(i+2).hits(1,7:12)) && ~isnan(rays(i+2).hits(1,8));
                        end
                        matched_segs(end+1)=struct('pair_idx',i,'hit_index',1, ...
                            'a',direct_info.zero_hit,'b',R.hits(1,:), ...
                            'alpha_left',0,'alpha_right',R.alpha, ...
                            'exclude_left',true,'include_right',~next_same, ...
                            'sig',R.hits(1,7:12)); %#ok<AGROW>
                    end
                    start_hit=2;
                    handled_zero=true;
                end
            end
            if ~handled_zero
                % 无法经由解析 zero_hit 平滑接续（例如 direct_limit=Inf、源在声道轴、或左右界不同）：
                % 若右端有 alpha>0 的有效撞击，进入统一过渡括号在 (max(L.alpha,0), R.alpha) 局部补射。
                if ~isempty(R.hits) && R.hits(1,2)<=max_time
                    left_for_zero=L;
                    if L.alpha<0 && ~isempty(L.hits) && is_surface_direct_hit(1,L.hits(1,:),L.alpha) && size(L.hits,1)==1
                        left_for_zero=struct('alpha',0,'hits',zeros(0,12),'exit_info',L.exit_info,'unclassified',0);
                    end
                    transition_breaks(end+1)=struct('angles',[left_for_zero.alpha,R.alpha], ...
                        'left',left_for_zero,'right',R,'first_hit',1,'kind','zero_crossing_transition'); %#ok<AGROW>
                    continue
                elseif ~isempty(L.hits) && size(L.hits,1)>=2 && L.hits(2,2)<=max_time
                    transition_breaks(end+1)=struct('angles',[L.alpha,R.alpha], ...
                        'left',L,'right',R,'first_hit',2,'kind','hit_no_hit'); %#ok<AGROW>
                    continue
                elseif ~isempty(L.hits) && ~is_surface_direct_hit(1,L.hits(1,:),L.alpha) && L.hits(1,2)<=max_time
                    transition_breaks(end+1)=struct('angles',[L.alpha,R.alpha], ...
                        'left',L,'right',R,'first_hit',1,'kind','hit_no_hit'); %#ok<AGROW>
                    continue
                else
                    continue
                end
            end
        end

        classify_pair(i,L,R,start_hit,is_last_pair);
    end

    % =========================================================================
    % Stage 3.3: 统一过渡括号局部补射与完整性校验 (RT-1a, RT-1b, RT-2b)
    % 先于焦散与非线性细分执行，使过渡内新恢复的分支臂与主扇分支无缝衔接（如 N=361 焦散折点）
    % =========================================================================
    if ~isempty(transition_breaks)
        trans_segs=resolve_transition_brackets(transition_breaks);
        if ~isempty(trans_segs)
            matched_segs=[matched_segs,trans_segs];
        end
    end

    % =========================================================================
    % Stage 3.4: 连续匹配段上的焦散折叠检测 (RT-4b) 与宽双曲掠射段加密 (RT-4a)
    % =========================================================================
    [fold_owned,fold_brackets]=detect_folds_in_segments(matched_segs);
    if ~isempty(fold_brackets)
        resolve_fold_brackets(fold_brackets);
    end

    non_fold_segs=matched_segs(~fold_owned);
    if enable_nonlin_refinement && ~isempty(non_fold_segs)
        non_fold_segs=refine_nonlinear_brackets(non_fold_segs);
    end
    for si=1:numel(non_fold_segs)
        seg=non_fold_segs(si);
        map_interval(seg.a,seg.b,seg.alpha_left,seg.alpha_right, ...
            seg.exclude_left,seg.include_right);
    end

    % =========================================================================
    % Stage 3.5: 底坡折点补射与双侧独立求根 (RT-3a, RT-3b)
    % =========================================================================
    if ~isempty(corner_breaks)
        shooter=@shoot_corner_angles;
        if ~option_value(opt,'EnableCornerRefinement',true), shooter=[]; end
        [branches,diagnostics.corner_ray_files]=mono_refine_boundary_corners( ...
            corner_breaks,shooter,collision_tolerance,reduced);
        for bracket=1:numel(corner_breaks)
            resolve_corner(corner_breaks(bracket),branches(bracket));
        end
    end

    % =========================================================================
    % Stage 3.6: 登记解析海面直达根 & 汇总最终可审查诊断
    % =========================================================================
    direct_details=repmat(struct('cell_index',0,'range_m',0,'launch_deg',0, ...
        'incidence_deg',0,'delay_s',0,'arc_length_m',0,'spreading',0,'power',0,'loss_db',0), ...
        size(direct,1),1);
    for direct_index=1:size(direct,1)
        path=direct(direct_index,:);
        loss_db=absorption_db_per_km*path(3)/1000;
        record_path(path(1),1,path(2),path(3),path(4),path(5),path(6),0,0);
        direct_details(direct_index)=struct('cell_index',path(1),'range_m',ranges(path(1)), ...
            'launch_deg',path(4),'incidence_deg',path(5),'delay_s',path(2), ...
            'arc_length_m',path(3),'spreading',path(6), ...
            'power',path(6)*10^(-loss_db/10),'loss_db',loss_db);
    end
    diagnostics.surface_direct_details=direct_details;
    for ui=1:numel(unresolved_direct)
        cid=unresolved_direct(ui);
        rsn='surface_direct_unresolved';
        if ui<=numel(direct_info.unresolved_details)
            rsn=direct_info.unresolved_details(ui).reason;
        end
        add_unresolved_event('surface_direct',1,[rays(1).alpha,min(0,rays(end).alpha)], ...
            [ranges(cid),ranges(cid)],cid,NaN,rsn);
    end
    if diagnostics.trajectory_limit
        add_unresolved_event('trajectory_limit',0,[rays(1).alpha,rays(end).alpha], ...
            [ranges(1),ranges(end)],zeros(0,1),NaN,'bellhop_insufficient_trajectory_storage');
    end

    weak_unresolved=0;
    if strict_weak_ray && diagnostics.weak_ray_truncation.relevant_killed_ray_count>0
        weak_unresolved=diagnostics.weak_ray_truncation.relevant_killed_ray_count;
        add_unresolved_event('weak_ray_truncation',0,[rays(1).alpha,rays(end).alpha], ...
            [ranges(1),ranges(end)],zeros(0,1),NaN,'bellhop_amp_cutoff_relevant_rays_killed');
    end

    diagnostics.refinement_ray_files=aux_ray_files;
    diagnostics.all_ray_files=[{ray_file},diagnostics.corner_ray_files,aux_ray_files];
    diagnostics.discarded_ray_files=discarded_ray_files;
    diagnostics.compact_workspace=compact;
    diagnostics.peak_batch_bytes=batch_peak;
    diagnostics.bellhop_launches=batch_count;
    % 含近垂直与坡折补射。分批失败后重试的角度不重复计入。
    diagnostics.auxiliary_ray_count=extra_rays;
    diagnostics.batch_retries=split_retries;
    if ~isempty(corner_candidates), diagnostics.corner_candidates=vertcat(corner_candidates{:}); end
    diagnostics.domain_truncation.out_of_domain_rays=diagnostics.out_of_domain_rays;
    diagnostics.domain_truncation.relevant_truncation_details=relevant_trunc_details;
    diagnostics.weak_ray_truncation.killed_details=killed_details;
    diagnostics.caustic.caustic_events=caustic_events;
    diagnostics.unresolved_count=diagnostics.near_caustic_brackets+diagnostics.skipped_candidate_cells+ ...
        sum(diagnostics.uncovered_near_vertical_cells)+diagnostics.unclassified_boundary_events+ ...
        double(diagnostics.trajectory_limit)+numel(unresolved_direct)+weak_unresolved;
    diagnostics.branch_completeness.unresolved_events=unresolved_events;
    diagnostics.branch_completeness.complete=(diagnostics.unresolved_count==0);
    if isfinite(detail_limit)
        % 单腿状态在配对前统计。配对只为保留的示例补充最早到达时间。
        diagnostics.detail_summary=struct('limit_per_kind',detail_limit, ...
            'corner_counts_before_pairing',corner_counts,'event_counts',event_counts, ...
            'corners_truncated',sum(structfun(@double,corner_counts))>numel(corner_candidates), ...
            'events_truncated',sum(structfun(@double,event_counts))>numel(unresolved_events));
    end

    % =========================================================================
    % 嵌套函数区
    % =========================================================================
    function classify_pair(pair_idx,L,R,start_hit,is_last_pair)
        nL=size(L.hits,1);
        nR=size(R.hits,1);
        n_min=min(nL,nR);
        n_max=max(nL,nR);
        for hit_index=start_hit:n_max
            if hit_index<=n_min
                a=L.hits(hit_index,:);
                b=R.hits(hit_index,:);
                if a(2)>max_time && b(2)>max_time, return; end
                if any(a(7:12)~=b(7:12)) || isnan(a(8)) || isnan(b(8))
                    diagnostics.topology_break_pairs=diagnostics.topology_break_pairs+1;
                    corner=find(corners>min(a(1),b(1)) & corners<max(a(1),b(1)));
                    if numel(corner)==1 && a(7)==2 && b(7)==2 && abs(a(8)-b(8))==1 && ...
                            isequal(a(9:12),b(9:12))
                        corner_breaks(end+1)=struct('angles',[L.alpha,R.alpha], ...
                            'hits',{{L.hits,R.hits}},'first_hit',hit_index,'corner_m',corners(corner)); %#ok<AGROW>
                        return
                    end
                    % 若仅剩已由解析分支覆盖的左端海面直达且无后续有效撞击，跳过；否则进入过渡补射。
                    L_only_sd=(hit_index==1 && is_surface_direct_hit(1,a,L.alpha) && nL==1);
                    R_only_sd=(hit_index==1 && is_surface_direct_hit(1,b,R.alpha) && nR==1);
                    if L_only_sd && b(2)>max_time && (nR==1 || R.hits(2,2)>max_time), return; end
                    if R_only_sd && a(2)>max_time && (nL==1 || L.hits(2,2)>max_time), return; end
                    transition_breaks(end+1)=struct('angles',[L.alpha,R.alpha], ...
                        'left',L,'right',R,'first_hit',hit_index,'kind','topology_break'); %#ok<AGROW>
                    return
                end
                % 首次海面直达根由分层介质解析分支统一登记，保留转向和反射根。
                if hit_index==1 && a(7)==1 && all(a(9:12)==0) && R.alpha<=0
                    continue
                end
                matched_segs(end+1)=struct('pair_idx',pair_idx,'hit_index',hit_index, ...
                    'a',a,'b',b,'alpha_left',L.alpha,'alpha_right',R.alpha, ...
                    'exclude_left',false,'include_right',is_last_pair, ...
                    'sig',a(7:12)); %#ok<AGROW>
            else
                % 单侧额外撞击（RT-1a / RT-1b）：绝不能按 min(nL,nR) 静默丢弃！
                if nL>=hit_index
                    h_pres=L.hits(hit_index,:);
                    al_pres=L.alpha;
                    n_pres=nL;
                    hits_pres=L.hits;
                else
                    h_pres=R.hits(hit_index,:);
                    al_pres=R.alpha;
                    n_pres=nR;
                    hits_pres=R.hits;
                end
                if h_pres(2)>max_time, return; end
                if hit_index==1 && is_surface_direct_hit(1,h_pres,al_pres)
                    if n_pres>=2 && hits_pres(2,2)<=max_time
                        transition_breaks(end+1)=struct('angles',[L.alpha,R.alpha], ...
                            'left',L,'right',R,'first_hit',2,'kind','hit_no_hit'); %#ok<AGROW>
                    end
                    return
                end
                transition_breaks(end+1)=struct('angles',[L.alpha,R.alpha], ...
                    'left',L,'right',R,'first_hit',hit_index,'kind','hit_no_hit'); %#ok<AGROW>
                return
            end
        end
    end

    function [owned,brackets]=detect_folds_in_segments(segs)
        n_seg=numel(segs);
        owned=false(1,n_seg);
        brackets=struct('hit_index',{},'sig',{},'nodes',{},'exclude_first',{},'include_last',{});
        if n_seg<2, return; end
        % 按 (hit_index, sig) 与相邻 pair_idx 组织连续分支
        keys=zeros(n_seg,8);
        for k=1:n_seg
            keys(k,:)=[segs(k).hit_index,segs(k).sig,segs(k).alpha_left];
        end
        [~,ord]=sortrows(keys);
        % 将有序段切分为连续分支 run
        run_start=1;
        while run_start<=n_seg
            run_end=run_start;
            while run_end<n_seg
                cur=segs(ord(run_end));
                nxt=segs(ord(run_end+1));
                if cur.hit_index==nxt.hit_index && isequal(cur.sig,nxt.sig) && ...
                        abs(cur.alpha_right-nxt.alpha_left)<1e-11
                    run_end=run_end+1;
                else
                    break
                end
            end
            run_ids=ord(run_start:run_end);
            m=numel(run_ids);
            if m>=2
                dr=zeros(1,m);
                t_min=zeros(1,m);
                r_lo_seg=zeros(1,m);
                r_hi_seg=zeros(1,m);
                for j=1:m
                    s=segs(run_ids(j));
                    dr(j)=s.b(1)-s.a(1);
                    t_min(j)=min(s.a(2),s.b(2));
                    r_lo_seg(j)=min(s.a(1),s.b(1));
                    r_hi_seg(j)=max(s.a(1),s.b(1));
                end
                if min(r_lo_seg)>ranges(end)+2*max(abs(dr))+1 && max(r_hi_seg)<ranges(1)-2*max(abs(dr))-1
                    run_start=run_end+1;
                    continue
                end
                fold_seg=false(1,m);
                for j=1:m-1
                    if dr(j)*dr(j+1)<=0 && (dr(j)~=0 || dr(j+1)~=0) && min(t_min(j),t_min(j+1))<=max_time
                        s_l=segs(run_ids(j));
                        s_r=segs(run_ids(j+1));
                        r_tri=[s_l.a(1),s_l.b(1),s_r.b(1)];
                        r_pad=2*max(abs(dr(j)),abs(dr(j+1)))+1.0;
                        is_loc_min=(dr(j)<=0 && dr(j+1)>=0);
                        if (is_loc_min && min(r_tri)<=ranges(end)+r_pad && max(r_hi_seg)>=ranges(1)) || ...
                           (~is_loc_min && max(r_tri)>=ranges(1)-r_pad && min(r_lo_seg)<=ranges(end))
                            fold_seg(j)=true;
                            fold_seg(j+1)=true;
                            % 在极值附近略扩肩段以完整覆盖 Airy 区双根对照
                            r_vert=s_l.b(1);
                            jl=j-1;
                            while jl>=1 && dr(jl)*dr(j)>=0 && abs(segs(run_ids(jl)).b(1)-r_vert)<=25
                                fold_seg(jl)=true; jl=jl-1;
                            end
                            jr=j+2;
                            while jr<=m && dr(jr)*dr(j+1)>=0 && abs(segs(run_ids(jr)).a(1)-r_vert)<=25
                                fold_seg(jr)=true; jr=jr+1;
                            end
                        end
                    end
                end
                % 合并相邻标记段为单一焦散括号
                j=1;
                while j<=m
                    if ~fold_seg(j), j=j+1; continue; end
                    j2=j;
                    while j2<m && fold_seg(j2+1), j2=j2+1; end
                    s_list=segs(run_ids(j:j2));
                    owned(run_ids(j:j2))=true;
                    nodes=repmat(struct('alpha',0,'hit',zeros(1,12)),1,numel(s_list)+1);
                    nodes(1)=struct('alpha',s_list(1).alpha_left,'hit',s_list(1).a);
                    for q=1:numel(s_list)
                        nodes(q+1)=struct('alpha',s_list(q).alpha_right,'hit',s_list(q).b);
                    end
                    brackets(end+1)=struct('hit_index',s_list(1).hit_index, ...
                        'sig',s_list(1).sig,'nodes',nodes, ...
                        'exclude_first',s_list(1).exclude_left, ...
                        'include_last',s_list(end).include_right); %#ok<AGROW>
                    j=j2+1;
                end
            end
            run_start=run_end+1;
        end
    end

    function resolve_fold_brackets(brackets)
        nb=numel(brackets);
        diagnostics.caustic.fold_brackets_detected=diagnostics.caustic.fold_brackets_detected+nb;
        % 多轮批量局部补射定位极值（每轮全括号合并为一次 Bellhop 调用）
        active=true(1,nb);
        for rnd=1:max_fold_rounds
            req_cells=cell(1,nb);
            for b=1:nb
                if ~active(b), continue; end
                nd=brackets(b).nodes;
                r_vec=arrayfun(@(x)x.hit(1),nd);
                al_vec=[nd.alpha];
                ext_idx=find_interior_extrema(r_vec);
                if isempty(ext_idx)
                    active(b)=false;
                    continue
                end
                pts=[];
                for ei=ext_idx
                    aL=al_vec(max(1,ei-1));
                    aR=al_vec(min(numel(al_vec),ei+1));
                    r_span=max(r_vec(max(1,ei-1):min(numel(r_vec),ei+1)))- ...
                           min(r_vec(max(1,ei-1):min(numel(r_vec),ei+1)));
                    if (aR-aL)<=1e-5 && r_span<=1e-4
                        continue
                    end
                    g=linspace(aL,aR,17);
                    pts=[pts,g(2:end-1)]; %#ok<AGROW>
                end
                if isempty(pts)
                    active(b)=false;
                else
                    req_cells{b}=pts;
                end
            end
            all_req=unique_tol([req_cells{:}],1e-12);
            if isempty(all_req), break; end
            if numel(all_req)>max_aux_rays_per_round
                all_req=all_req(round(linspace(1,numel(all_req),max_aux_rays_per_round)));
            end
            [sampled_rays,f_ray]=shoot_aux_rays(all_req,sprintf('fold_%02d',rnd));
            aux_ray_files{end+1}=f_ray; %#ok<AGROW>
            for b=1:nb
                if isempty(req_cells{b}), continue; end
                hi=brackets(b).hit_index;
                sig=brackets(b).sig;
                nd=brackets(b).nodes;
                a0=nd(1).alpha;
                a1=nd(end).alpha;
                for q=1:numel(sampled_rays)
                    sr=sampled_rays(q);
                    if sr.alpha<=a0 || sr.alpha>=a1, continue; end
                    if size(sr.hits,1)>=hi && isequal(sr.hits(hi,7:12),sig) && ~isnan(sr.hits(hi,8))
                        nd(end+1)=struct('alpha',sr.alpha,'hit',sr.hits(hi,:)); %#ok<AGROW>
                    end
                end
                [~,ord]=sort([nd.alpha]);
                nd=nd(ord);
                keep=[true,diff([nd.alpha])>1e-12];
                brackets(b).nodes=nd(keep);
            end
        end

        % 拆分为单调子支分别求根，并按 Airy 相位差评估焦散奇异区幅值有效性
        for b=1:nb
            nd=brackets(b).nodes;
            r_vec=arrayfun(@(x)x.hit(1),nd);
            al_vec=[nd.alpha];
            ext_idx=find_interior_extrema(r_vec);
            split_pts=unique([1,ext_idx,numel(nd)]);
            n_sub=numel(split_pts)-1;
            diagnostics.caustic.fold_subbranches_resolved= ...
                diagnostics.caustic.fold_subbranches_resolved+n_sub;
            cell_roots_t=cell(numel(ranges),1);
            cell_roots_a=cell(numel(ranges),1);
            for sb=1:n_sub
                i1=split_pts(sb);
                i2=split_pts(sb+1);
                for k=i1:i2-1
                    ex_left=(k==1 && brackets(b).exclude_first);
                    in_right=(k==numel(nd)-1 && brackets(b).include_last);
                    [rc,rr]=map_interval(nd(k).hit,nd(k+1).hit,nd(k).alpha,nd(k+1).alpha,ex_left,in_right);
                    for j=1:numel(rc)
                        cell_roots_t{rc(j)}(end+1)=rr(j,2);
                        cell_roots_a{rc(j)}(end+1)=rr(j,1);
                    end
                end
            end
            % 评估每个极值附近的 Airy 奇异区与未包围极值窄缝
            layer=brackets(b).sig(1);
            for ei=ext_idx
                r_ext=r_vec(ei);
                al_ext=al_vec(ei);
                iL=max(1,ei-1); iR=min(numel(nd),ei+1);
                is_min=(r_vec(ei)<=r_vec(iL) && r_vec(ei)<=r_vec(iR));
                r_step_vert=max(abs(r_vec(iL)-r_ext),abs(r_vec(iR)-r_ext));
                % 1) 检查极值点微缝内是否遗漏未包围网格点
                if is_min
                    gap_cells=find(ranges>=r_ext-2*r_step_vert-1e-6 & ranges<r_ext);
                else
                    gap_cells=find(ranges>r_ext & ranges<=r_ext+2*r_step_vert+1e-6);
                end
                if ~isempty(gap_cells) && nd(ei).hit(2)<=max_time
                    diagnostics.caustic.near_caustic_amplitude_unsupported_count= ...
                        diagnostics.caustic.near_caustic_amplitude_unsupported_count+numel(gap_cells);
                    diagnostics.near_caustic_brackets=diagnostics.near_caustic_brackets+numel(gap_cells);
                    caustic_events(end+1)=struct('boundary',layer, ...
                        'angle_bounds_deg',[al_vec(iL),al_vec(iR)], ...
                        'extremum_alpha_deg',al_ext,'extremum_range_m',r_ext, ...
                        'cell_indices',gap_cells(:).','root_count_recovered',0, ...
                        'phase_diff_rad',0,'amplitude_valid',false, ...
                        'reason','caustic_vertex_unbracketed'); %#ok<AGROW>
                    add_unresolved_event('caustic_fold',layer,[al_vec(iL),al_vec(iR)], ...
                        [min(ranges(gap_cells)),max(ranges(gap_cells))],gap_cells(:), ...
                        nd(ei).hit(2),'caustic_vertex_unbracketed');
                end
                % 2) 对成功恢复双根的单元，按光学相位差 omega*|t2-t1| 区分 Airy 奇异区与有效几何区
                hit_cells=find(cellfun(@numel,cell_roots_t)>=2);
                for ci=hit_cells.'
                    ts=cell_roots_t{ci};
                    als=cell_roots_a{ci};
                    % 取跨过 al_ext 的最近一对折叠根
                    left_m=find(als<=al_ext);
                    right_m=find(als>=al_ext);
                    if isempty(left_m) || isempty(right_m), continue; end
                    [~,il]=min(abs(als(left_m)-al_ext));
                    [~,ir]=min(abs(als(right_m)-al_ext));
                    t1=ts(left_m(il));
                    t2=ts(right_m(ir));
                    if min(t1,t2)>max_time, continue; end
                    dphi=omega*abs(t2-t1);
                    amp_ok=(dphi>=1.0);
                    caustic_events(end+1)=struct('boundary',layer, ...
                        'angle_bounds_deg',[al_vec(1),al_vec(end)], ...
                        'extremum_alpha_deg',al_ext,'extremum_range_m',r_ext, ...
                        'cell_indices',ci,'root_count_recovered',2, ...
                        'phase_diff_rad',dphi,'amplitude_valid',amp_ok, ...
                        'reason',ternary_str(amp_ok,'geometric_fold_valid','caustic_amplitude_unsupported_airy_zone')); %#ok<AGROW>
                    if ~amp_ok
                        diagnostics.caustic.near_caustic_amplitude_unsupported_count= ...
                            diagnostics.caustic.near_caustic_amplitude_unsupported_count+1;
                        diagnostics.near_caustic_brackets=diagnostics.near_caustic_brackets+1;
                        add_unresolved_event('caustic_fold',layer,[al_vec(1),al_vec(end)], ...
                            [ranges(ci),ranges(ci)],ci,min(t1,t2), ...
                            'caustic_amplitude_unsupported_airy_zone');
                    end
                end
            end
        end
    end

    function segs_out=refine_nonlinear_brackets(segs_in)
        % 对跨越网格点且相邻斜率 dr/dalpha 变化显著的宽双曲掠射段做批量局部补射，消除常割线锯齿。
        segs_out=segs_in;
        for rnd=1:max_nonlin_rounds
            n_seg=numel(segs_out);
            if n_seg<2, break; end
            keys=zeros(n_seg,8);
            dr_da=zeros(1,n_seg);
            has_cell=false(1,n_seg);
            for k=1:n_seg
                s=segs_out(k);
                keys(k,:)=[s.hit_index,s.sig,s.alpha_left];
                w=s.b(1)-s.a(1);
                dr_da(k)=abs(w/deg2rad(s.alpha_right-s.alpha_left));
                if abs(w)>1e-7 && min(s.a(2),s.b(2))<=max_time
                    lo=min(s.a(1),s.b(1)); hi=max(s.a(1),s.b(1));
                    has_cell(k)=any(ranges>=lo & ranges<=hi);
                end
            end
            [~,ord]=sortrows(keys);
            need_refine=false(1,n_seg);
            ratio_score=ones(1,n_seg);
            for p=1:n_seg-1
                i1=ord(p); i2=ord(p+1);
                s1=segs_out(i1); s2=segs_out(i2);
                if s1.hit_index==s2.hit_index && isequal(s1.sig,s2.sig) && ...
                        abs(s1.alpha_right-s2.alpha_left)<1e-11
                    mn=min(dr_da(i1),dr_da(i2));
                    mx=max(dr_da(i1),dr_da(i2));
                    if mn>0 && mx/mn>1.01
                        rr=mx/mn;
                        if has_cell(i1) && (s1.alpha_right-s1.alpha_left)>1e-4
                            need_refine(i1)=true;
                            ratio_score(i1)=max(ratio_score(i1),rr);
                        end
                        if has_cell(i2) && (s2.alpha_right-s2.alpha_left)>1e-4
                            need_refine(i2)=true;
                            ratio_score(i2)=max(ratio_score(i2),rr);
                        end
                    end
                end
            end
            refine_ids=find(need_refine);
            if isempty(refine_ids), break; end
            max_segs=max(1,floor(max_aux_rays_per_round/7));
            if numel(refine_ids)>max_segs
                [~,sord]=sort(ratio_score(refine_ids),'descend');
                refine_ids=refine_ids(sord(1:max_segs));
                need_refine=false(1,n_seg);
                need_refine(refine_ids)=true;
            end
            req_list=cell(1,numel(refine_ids));
            for q=1:numel(refine_ids)
                s=segs_out(refine_ids(q));
                g=linspace(s.alpha_left,s.alpha_right,9);
                req_list{q}=g(2:end-1);
            end
            all_req=unique_tol([req_list{:}],1e-12);
            if isempty(all_req)
                break
            end
            [sampled_rays,f_ray]=shoot_aux_rays(all_req,sprintf('nonlin_%02d',rnd));
            aux_ray_files{end+1}=f_ray; %#ok<AGROW>
            new_segs=segs_out(~need_refine);
            for q=1:numel(refine_ids)
                s=segs_out(refine_ids(q));
                hi=s.hit_index;
                sig=s.sig;
                nd=struct('alpha',{s.alpha_left,s.alpha_right},'hit',{s.a,s.b});
                ok_sub=true;
                for m=1:numel(sampled_rays)
                    sr=sampled_rays(m);
                    if sr.alpha<=s.alpha_left || sr.alpha>=s.alpha_right, continue; end
                    if size(sr.hits,1)>=hi && isequal(sr.hits(hi,7:12),sig) && ~isnan(sr.hits(hi,8))
                        nd(end+1)=struct('alpha',sr.alpha,'hit',sr.hits(hi,:)); %#ok<AGROW>
                    else
                        ok_sub=false;
                        break
                    end
                end
                if ~ok_sub || numel(nd)<=2
                    new_segs(end+1)=s; %#ok<AGROW>
                    continue
                end
                [~,sord]=sort([nd.alpha]);
                nd=nd(sord);
                for m=1:numel(nd)-1
                    new_segs(end+1)=struct('pair_idx',s.pair_idx,'hit_index',hi, ...
                        'a',nd(m).hit,'b',nd(m+1).hit, ...
                        'alpha_left',nd(m).alpha,'alpha_right',nd(m+1).alpha, ...
                        'exclude_left',(m==1 && s.exclude_left), ...
                        'include_right',(m==numel(nd)-1 && s.include_right), ...
                        'sig',sig); %#ok<AGROW>
                end
            end
            segs_out=new_segs;
        end
    end

    function all_sub_segs=resolve_transition_brackets(tbreaks)
        nt=numel(tbreaks);
        all_sub_segs=struct('pair_idx',{},'hit_index',{},'a',{},'b',{}, ...
            'alpha_left',{},'alpha_right',{},'exclude_left',{},'include_right',{},'sig',{});
        state=repmat(struct('nodes',[],'first_hit',1,'kind',''),1,nt);
        for b=1:nt
            state(b).nodes=[tbreaks(b).left,tbreaks(b).right];
            state(b).first_hit=tbreaks(b).first_hit;
            state(b).kind=tbreaks(b).kind;
        end

        % 多轮批量自适应补射收缩全部过渡括号
        for rnd=1:max_trans_rounds
            req_cells=cell(1,nt);
            for b=1:nt
                nd=state(b).nodes;
                fh=state(b).first_hit;
                pts=[];
                for k=1:numel(nd)-1
                    u=nd(k); v=nd(k+1);
                    if v.alpha-u.alpha<=1e-11, continue; end
                    if ~gap_needs_refinement(nd,k,fh,rnd), continue; end
                    g=linspace(u.alpha,v.alpha,17);
                    pts=[pts,g(2:end-1)]; %#ok<AGROW>
                end
                req_cells{b}=pts;
            end
            if reduced
                % 每个间隙原有 15 个等距内点。先在各间隙对称抽取 7、3 或 1 个，
                % 避免全局抽稀时某些区间完全没有样本。
                gaps=sum(cellfun(@numel,req_cells))/15;
                stride=1;
                while stride<8 && gaps*(16/stride-1)>max_aux_rays_per_round
                    stride=2*stride;
                end
                if stride>1
                    for b=1:nt
                        groups=reshape(req_cells{b},15,[]);
                        req_cells{b}=reshape(groups(stride:stride:15,:),1,[]);
                    end
                end
            end
            all_req=unique_tol([req_cells{:}],1e-12);
            if isempty(all_req), break; end
            if numel(all_req)>max_aux_rays_per_round
                all_req=all_req(round(linspace(1,numel(all_req),max_aux_rays_per_round)));
            end
            [sampled_rays,f_ray]=shoot_aux_rays(all_req,sprintf('trans_%02d',rnd));
            aux_ray_files{end+1}=f_ray; %#ok<AGROW>
            for b=1:nt
                if isempty(req_cells{b}), continue; end
                nd=state(b).nodes;
                a0=nd(1).alpha; a1=nd(end).alpha;
                add_mask=[sampled_rays.alpha]>a0 & [sampled_rays.alpha]<a1;
                if any(add_mask)
                    state(b).nodes=merge_rays_sorted(nd,sampled_rays(add_mask));
                end
            end
        end

        % 对每个过渡括号的加密节点序列：收集全部匹配子支并回并主扇、严格审查剩余过渡缝
        for b=1:nt
            nd=state(b).nodes;
            fh=state(b).first_hit;
            for k=1:numel(nd)-1
                u=nd(k); v=nd(k+1);
                nU=size(u.hits,1); nV=size(v.hits,1);
                n_min=min(nU,nV);
                n_max=max(nU,nV);
                mismatch_at=0;
                for hi=fh:n_max
                    if hi<=n_min
                        a=u.hits(hi,:); bb=v.hits(hi,:);
                        if a(2)>max_time && bb(2)>max_time, break; end
                        if isequal(a(7:12),bb(7:12)) && ~isnan(a(8)) && ~isnan(bb(8))
                            if hi==1 && a(7)==1 && all(a(9:12)==0) && v.alpha<=0
                                continue
                            end
                            next_same=false;
                            if k<numel(nd)-1
                                nxt=nd(k+2);
                                next_same=(size(nxt.hits,1)>=hi && isequal(nxt.hits(hi,7:12),bb(7:12)) && ~isnan(nxt.hits(hi,8)));
                            else
                                next_same=(abs(v.alpha-rays(end).alpha)>1e-12);
                            end
                            all_sub_segs(end+1)=struct('pair_idx',0,'hit_index',hi, ...
                                'a',a,'b',bb,'alpha_left',u.alpha,'alpha_right',v.alpha, ...
                                'exclude_left',(k==1 && u.alpha==0 && strcmp(state(b).kind,'zero_crossing_transition')), ...
                                'include_right',~next_same,'sig',a(7:12)); %#ok<AGROW>
                        else
                            mismatch_at=hi;
                            break
                        end
                    else
                        mismatch_at=hi;
                        break
                    end
                end
                if mismatch_at>0
                    audit_transition_gap(nd,k,mismatch_at);
                end
            end
        end
    end

    function need=gap_needs_refinement(nd,k,first_hit,rnd)
        need=false;
        u=nd(k); v=nd(k+1);
        nU=size(u.hits,1); nV=size(v.hits,1);
        n_min=min(nU,nV); n_max=max(nU,nV);
        % 找出首个不一致的撞击阶次
        mismatch=0;
        for hi=first_hit:n_max
            if hi<=n_min
                a=u.hits(hi,:); b=v.hits(hi,:);
                if a(2)>max_time && b(2)>max_time, return; end
                if ~isequal(a(7:12),b(7:12)) || isnan(a(8)) || isnan(b(8))
                    mismatch=hi; break
                end
            else
                if nU>=hi, hp=u.hits(hi,:); else, hp=v.hits(hi,:); end
                if hp(2)>max_time, return; end
                mismatch=hi; break
            end
        end
        if mismatch==0, return; end
        % 首轮对所有有效过渡都细化一次以建立邻近同拓扑节点
        if rnd==1
            need=true;
            return
        end
        % 检查左右两侧是否仍存在未证完的分支端点
        if ~side_proven_complete(nd,k,1,mismatch,v) || ~side_proven_complete(nd,k+1,2,mismatch,u)
            need=true;
        end
    end

    function audit_transition_gap(nd,k,mismatch_at)
        u=nd(k); v=nd(k+1);
        % 检查是否落入一个单底坡折点：若是则转交折点求根
        if size(u.hits,1)>=mismatch_at && size(v.hits,1)>=mismatch_at
            a=u.hits(mismatch_at,:); b=v.hits(mismatch_at,:);
            corner=find(corners>min(a(1),b(1)) & corners<max(a(1),b(1)));
            if numel(corner)==1 && a(7)==2 && b(7)==2 && abs(a(8)-b(8))==1 && isequal(a(9:12),b(9:12))
                corner_breaks(end+1)=struct('angles',[u.alpha,v.alpha], ...
                    'hits',{{u.hits,v.hits}},'first_hit',mismatch_at,'corner_m',corners(corner)); %#ok<AGROW>
                return
            end
        end
        % 分别审查左端 (side=1) 与右端 (side=2) 的全部未匹配阶次
        [okL,evL]=check_side_completeness(nd,k,1,mismatch_at,v);
        [okR,evR]=check_side_completeness(nd,k+1,2,mismatch_at,u);
        if ~okL
            record_transition_unresolved(evL,[u.alpha,v.alpha]);
        end
        if ~okR
            record_transition_unresolved(evR,[u.alpha,v.alpha]);
        end
    end

    function ok=side_proven_complete(nd,idx,side_id,mismatch_at,other_ray)
        [ok,~]=check_side_completeness(nd,idx,side_id,mismatch_at,other_ray);
    end

    function [ok,events]=check_side_completeness(nd,idx,side_id,mismatch_at,other_ray)
        ok=true;
        events=struct('boundary',{},'tail',{},'r_end',{},'delay',{},'cells',{},'reason',{});
        ray=nd(idx);
        nH=size(ray.hits,1);
        if nH<mismatch_at, return; end
        % 寻找同侧相邻同拓扑节点索引
        if side_id==1
            adj_idx=idx-1;
        else
            adj_idx=idx+1;
        end
        has_adj=(adj_idx>=1 && adj_idx<=numel(nd));

        for tail=mismatch_at:nH
            h=ray.hits(tail,:);
            if h(2)>max_time, break; end
            if tail==1 && is_surface_direct_hit(1,h,ray.alpha)
                continue
            end
            % 1) 域外正常退出证明（RT-1a）：当前分支最后撞击已严格越过 ranges(end) 且邻射线出域
            if h(1)>ranges(end) && strcmp(other_ray.exit_info.exit_kind,'range_max')
                continue
            end
            % 2) 负距离退出证明（逆坡回折过 r=0）：最后撞击已小于 ranges(1) 且邻射线在 r<0 退出
            if h(1)<ranges(1) && strcmp(other_ray.exit_info.exit_kind,'range_min')
                continue
            end
            % 3) 邻射线因 Bellhop 弱声线截断退出：交由 weak_ray_truncation 单独核算
            if other_ray.exit_info.weak_killed && tail>size(other_ray.hits,1)
                continue
            end
            % 4) 邻近同拓扑节点 Holder-1/2 + 光滑极限保护区证明（覆盖 RT-1b 临界转向与掠射极限）
            if has_adj && size(nd(adj_idx).hits,1)>=tail && ...
                    isequal(nd(adj_idx).hits(1:tail,7:12),ray.hits(1:tail,7:12)) && ~isnan(h(8))
                h_adj=nd(adj_idx).hits(tail,:);
                dr_step=h(1)-h_adj(1);
                % 对单调极限，Holder-1/2 上界为 (1+sqrt(2))*|dr_step|，取 4*|dr_step| 保守护带
                guard=4*abs(dr_step)+16*collision_tolerance;
                if dr_step>=0
                    gap_lo=h(1);
                    gap_hi=h(1)+guard;
                else
                    gap_lo=h(1)-guard;
                    gap_hi=h(1);
                end
                % 仅当邻近步长足够收敛（非发散且角隙极窄）时允许极限护带判定
                d_alpha=abs(other_ray.alpha-ray.alpha);
                gap_cells=find(ranges>=gap_lo & ranges<=gap_hi);
                if isempty(gap_cells) && d_alpha<=1e-3 && abs(dr_step)<=max(20,0.05*max(1,h(1)))
                    continue
                end
                % 若恰好有网格单元落入护带或步长尚未收敛，记为未解析
                ok=false;
                events(end+1)=struct('boundary',h(7),'tail',tail,'r_end',h(1), ...
                    'delay',h(2),'cells',gap_cells(:), ...
                    'reason',ternary_str(isempty(gap_cells),'transition_not_converged','cell_in_transition_guard')); %#ok<AGROW>
                continue
            end
            % 5) 无同侧同拓扑邻节点（孤立点或第三分支）
            near_cells=find(abs(ranges-h(1))<=max(1,0.5*mean(diff([0;ranges]))));
            ok=false;
            events(end+1)=struct('boundary',h(7),'tail',tail,'r_end',h(1), ...
                'delay',h(2),'cells',near_cells(:),'reason','isolated_branch_endpoint'); %#ok<AGROW>
        end
    end

    function record_transition_unresolved(events,angle_bounds)
        for ei=1:numel(events)
            ev=events(ei);
            cnt=max(1,numel(ev.cells));
            diagnostics.raw_topology_candidates=diagnostics.raw_topology_candidates+cnt;
            diagnostics.skipped_candidate_cells=diagnostics.skipped_candidate_cells+cnt;
            if isempty(ev.cells)
                rb=[ev.r_end,ev.r_end];
            else
                rb=[min(ranges(ev.cells)),max(ranges(ev.cells))];
            end
            add_unresolved_event('branch_transition',ev.boundary,angle_bounds, ...
                rb,ev.cells,ev.delay,ev.reason);
        end
    end

    function resolve_corner(bracket,branch)
        first=bracket.first_hit;
        left=bracket.hits{1};
        right=bracket.hits{2};
        nL=size(left,1);
        nR=size(right,1);
        n_common=min(nL,nR);
        n_max=max(nL,nR);

        % RT-3b: 若折点加密本身失败（如第三平面/顺序混杂），绝不能因 raw 为空而报 unresolved==0
        if ~branch.valid
            any_raw=false;
            for tail=first:n_common
                p=left(tail,:); q=right(tail,:);
                if min(p(2),q(2))>max_time, break; end
                if p(7)==q(7) && any(ranges>=min(p(1),q(1)) & ranges<=max(p(1),q(1)))
                    any_raw=true; break
                end
            end
            if ~any_raw
                diagnostics.skipped_candidate_cells=diagnostics.skipped_candidate_cells+1;
                add_unresolved_event('corner_refinement',2,bracket.angles, ...
                    [min(left(first,1),right(first,1)),max(left(first,1),right(first,1))], ...
                    zeros(0,1),min(left(first,2),right(first,2)), ...
                    ['invalid_corner_branch_' branch.reason]);
            end
        end

        for tail=first:n_max
            hasL=(tail<=nL);
            hasR=(tail<=nR);
            if hasL && hasR
                p=left(tail,:);
                q=right(tail,:);
                if min(p(2),q(2))>max_time, break; end
                if p(7)==q(7)
                    % 双侧同界面：保留与历史 14 候选完全兼容的诊断与求根结构
                    resolve_corner_same_boundary(bracket,branch,first,tail,p,q);
                    continue
                end
            end
            % RT-3a: 折点后双侧撞击不同界面 (p(7)~=q(7)) 或单侧额外撞击：绝不 continue 丢弃！
            if hasL && left(tail,2)<=max_time
                resolve_corner_single_side(bracket,branch,first,tail,1);
            end
            if hasR && right(tail,2)<=max_time
                resolve_corner_single_side(bracket,branch,first,tail,2);
            end
        end
    end

    function resolve_corner_same_boundary(bracket,branch,first,tail,p,q)
        left=bracket.hits{1};
        right=bracket.hits{2};
        layer=p(7);
        raw=ranges>=min(p(1),q(1)) & ranges<=max(p(1),q(1));
        diagnostics.raw_topology_candidates=diagnostics.raw_topology_candidates+nnz(raw);

        limits=nan(1,2);
        guards=nan(1,2);
        limit_reasons=repmat({'corner_branch_mismatch'},1,2);
        support=nan(2,2);
        roots=cell(numel(ranges),1);
        side_all_match=false(1,2);
        for side=1:2
            nodes=branch.nodes{side};
            expected=bracket.hits{side}(first:tail,7:12);
            matching=arrayfun(@(node)size(node.hits,1)>=tail && ...
                isequal(node.hits(first:tail,7:12),expected),nodes);
            side_all_match(side)=all(matching);
            if all(matching) && branch.valid
                [limits(side),guards(side),limit_info]=mono_boundary_corner_limit( ...
                    nodes,first,tail,bracket.corner_m,collision_tolerance);
                limit_reasons{side}=limit_info.reason;
                sample_ranges=arrayfun(@(node)node.hits(tail,1),nodes);
                support(side,:)=[min(sample_ranges),max(sample_ranges)];
            end
            for k=1:numel(nodes)-1
                if ~all(matching(k:k+1)), continue; end
                [cells,ray_roots]=map_interval(nodes(k).hits(tail,:),nodes(k+1).hits(tail,:), ...
                    nodes(k).alpha,nodes(k+1).alpha,false,false);
                for j=1:numel(cells)
                    roots{cells(j)}=[roots{cells(j)};side,ray_roots(j,:)];
                end
            end
        end

        root_cells=~cellfun(@isempty,roots);
        ambiguous=false(size(ranges));
        for side=1:2
            if isfinite(limits(side))
                ambiguous=ambiguous | abs(ranges-limits(side))<=guards(side);
            end
        end
        cand_cells=find(raw | root_cells | ambiguous);
        % RT-3b 守卫：若分支失败或单侧未匹配但 cand_cells 为空，仍需显式记为未解析
        if isempty(cand_cells) && (~branch.valid || ~all(side_all_match))
            diagnostics.skipped_candidate_cells=diagnostics.skipped_candidate_cells+1;
            add_unresolved_event('corner_refinement',layer,bracket.angles, ...
                [min(p(1),q(1)),max(p(1),q(1))],zeros(0,1),min(p(2),q(2)), ...
                'corner_tail_branch_mismatch_empty_raw');
            return
        end
        for cell_index=cand_cells.'
            root=roots{cell_index};
            if isempty(root), root=zeros(0,3); end
            status='unresolved';
            pair_bound_s=NaN;
            if all(isfinite(limits)) && ~ambiguous(cell_index)
                [lower,order]=sort(limits);
                if ~isempty(root)
                    status='root';
                elseif ranges(cell_index)>lower(1)+guards(order(1)) && ...
                        ranges(cell_index)<lower(2)-guards(order(2)) && ...
                        ranges(cell_index)>support(order(1),2) && ...
                        ranges(cell_index)<support(order(2),1)
                    status='geometric_gap';
                end
            end
            if strcmp(status,'unresolved') && branch.valid && all(side_all_match) && ~isempty(reciprocal_depth)
                pair_bound_s=corner_pair_delay_bound(left(1:tail,7),right(1:tail,7),cell_index);
                if pair_bound_s>max_time+32*eps(max_time)
                    status='outside_window_bound';
                end
            end
            if strcmp(status,'unresolved')
                diagnostics.skipped_candidate_cells=diagnostics.skipped_candidate_cells+1;
                add_unresolved_event('corner_refinement',layer,bracket.angles, ...
                    [ranges(cell_index),ranges(cell_index)],cell_index,min(p(2),q(2)), ...
                    'corner_candidate_unresolved');
            end
            if isfinite(detail_limit)
                corner_counts.(status)=corner_counts.(status)+1;
                if corner_counts.(status)>detail_limit, continue; end
            end
            details=struct('cell_index',cell_index,'boundary',layer,'range_m',ranges(cell_index), ...
                'corner_m',bracket.corner_m,'angle_bounds_deg',bracket.angles,'first_hit',first, ...
                'tail_hit',tail,'planes',[left(first,8),right(first,8)], ...
                'prefix_left',left(1:tail,7:12),'prefix_right',right(1:tail,7:12), ...
                'raw_candidate',raw(cell_index),'limit_m',limits,'limit_guard_m',guards, ...
                'limit_reasons',{limit_reasons}, ...
                'sampled_support_m',support, ...
                'probe_angle_bounds_deg',[branch.nodes{1}(end).alpha,branch.nodes{2}(1).alpha], ...
                'root_side',root(:,1),'root_angles_deg',root(:,2),'root_delay_s',root(:,3), ...
                'earliest_pair_s',[],'minimum_pair_time_bound_s',pair_bound_s,'status',status);
            corner_candidates{end+1,1}=details;
        end
    end

    function delay=corner_pair_delay_bound(left_prefix,right_prefix,index)
        % 已验证的碰撞序列给出总竖向路程的下界。与横向净位移代入
        % 三角不等式，得到任意同拓扑射线的弧长下界；对腿用端点斜距。
        range_m=ranges(index);
        first_clearance=[source_depth, ...
            max([0,minimum_water_depth-source_depth,source_depth-maximum_water_depth])];
        vertical_left=first_clearance(left_prefix(1))+minimum_water_depth*nnz(diff(left_prefix));
        vertical_right=first_clearance(right_prefix(1))+minimum_water_depth*nnz(diff(right_prefix));
        scatter_depth=0;
        if left_prefix(end)==2
            scatter_depth=scatter_z(index);
        end
        round_trip_length=hypot(range_m,min(vertical_left,vertical_right))+ ...
            hypot(range_m,reciprocal_depth-scatter_depth);
        delay=round_trip_length/(c_max+0.5e-6); % 包络 ENV 声速的六位小数舍入。
    end

    function resolve_corner_single_side(bracket,branch,first,tail,side)
        nodes=branch.nodes{side};
        expected=bracket.hits{side}(first:tail,7:12);
        layer=expected(end,1);
        matching=arrayfun(@(node)size(node.hits,1)>=tail && ...
            isequal(node.hits(first:tail,7:12),expected),nodes);
        lim=NaN; grd=NaN;
        if all(matching) && branch.valid
            [lim,grd]=mono_boundary_corner_limit(nodes,first,tail,bracket.corner_m,collision_tolerance);
        end
        for k=1:numel(nodes)-1
            if ~all(matching(k:k+1)), continue; end
            map_interval(nodes(k).hits(tail,:),nodes(k+1).hits(tail,:), ...
                nodes(k).alpha,nodes(k+1).alpha,false,false);
        end
        if isfinite(lim)
            amb=find(abs(ranges-lim)<=grd);
            if ~isempty(amb)
                diagnostics.skipped_candidate_cells=diagnostics.skipped_candidate_cells+numel(amb);
                add_unresolved_event('corner_refinement',layer,bracket.angles, ...
                    [min(ranges(amb)),max(ranges(amb))],amb(:),bracket.hits{side}(tail,2), ...
                    'post_corner_single_side_guard_ambiguous');
            end
        elseif ~all(matching) || ~branch.valid
            diagnostics.skipped_candidate_cells=diagnostics.skipped_candidate_cells+1;
            add_unresolved_event('corner_refinement',layer,bracket.angles, ...
                [bracket.hits{side}(tail,1),bracket.hits{side}(tail,1)],zeros(0,1), ...
                bracket.hits{side}(tail,2),'post_corner_single_side_unresolved');
        end
    end

    function [root_cells,roots]=map_interval(a,b,alpha_left,alpha_right,exclude_left,include_right)
        if nargin<5, exclude_left=false; end
        if nargin<6, include_right=false; end
        root_cells=zeros(0,1);
        roots=zeros(0,2);
        width=b(1)-a(1);
        if abs(width)<1e-7
            if any(abs(ranges-a(1))<1e-7) && min(a(2),b(2))<=max_time
                diagnostics.near_caustic_brackets=diagnostics.near_caustic_brackets+1;
            end
            return
        end
        fraction=(ranges-a(1))/width;
        if exclude_left
            lo_ok=(fraction>0);
        else
            lo_ok=(fraction>=0);
        end
        if include_right
            hi_ok=(fraction<=1);
        else
            hi_ok=(fraction<1);
        end
        cells=find(lo_ok & hi_ok);
        dr_dalpha=abs(width/deg2rad(alpha_right-alpha_left));
        layer=a(7);
        for cell_index=cells.'
            f=fraction(cell_index);
            alpha=alpha_left+f*(alpha_right-alpha_left);
            mixed=(1-f)*a(2:6)+f*b(2:6);
            delay_s=mixed(1);
            length_m=mixed(2);
            direction=mixed(3:4);
            direction=direction/norm(direction);
            angle_deg=atan2d(direction(2),direction(1));
            if layer==1
                c_boundary=cell_speed(1);
                gradient=0;
                normal=-direction(2);
            else
                local_segment=segments(cell_index);
                if plane(local_segment)~=a(8) || on_corner(cell_index)
                    diagnostics.skipped_candidate_cells=diagnostics.skipped_candidate_cells+1;
                    add_unresolved_event('corner_refinement',2,[alpha_left,alpha_right], ...
                        [ranges(cell_index),ranges(cell_index)],cell_index,delay_s, ...
                        'scatter_cell_on_bottom_corner_or_wrong_plane');
                    continue
                end
                c_boundary=cell_speed(cell_index+1);
                gradient=slope(local_segment);
                normal=(direction(2)-direction(1)*gradient)/hypot(1,gradient);
            end
            if normal<=1e-8 || dr_dalpha<1e-5 || ~isfinite(normal)
                diagnostics.near_caustic_brackets=diagnostics.near_caustic_brackets+1;
                add_unresolved_event('caustic_fold',layer,[alpha_left,alpha_right], ...
                    [ranges(cell_index),ranges(cell_index)],cell_index,delay_s, ...
                    'grazing_or_near_caustic_denominator');
                continue
            end
            spreading=cosd(alpha)*c_boundary/c_source / ...
                (ranges(cell_index)*dr_dalpha*normal*hypot(1,gradient));
            assert(isfinite(spreading) && spreading>0,'sonar:BoundaryRayAmplitude','射线管扩展无效。');
            previous_reflection_power=mixed(5);
            if nargout>0
                root_cells(end+1,1)=cell_index; %#ok<AGROW>
                roots(end+1,:)=[alpha,delay_s]; %#ok<AGROW>
            end
            if delay_s>max_time || previous_reflection_power<=0, continue; end
            record_path(cell_index,layer,delay_s,length_m,alpha,angle_deg, ...
                spreading*previous_reflection_power,a(9),a(10));
        end
    end

    function record_path(cell_index,layer,delay_s,length_m,alpha,angle_deg,power,top_bounces,bottom_bounces)
        loss_db=absorption_db_per_km*length_m/1000;
        imaginary_delay=-log(10)*loss_db/(20*omega);
        target=arr(cell_index,layer);
        target.Narr=target.Narr+1;
        target.A(end+1,1)=sqrt(power);
        target.delay(end+1,1)=complex(delay_s,imaginary_delay);
        target.SrcDeclAngle(end+1,1)=alpha;
        target.RcvrDeclAngle(end+1,1)=angle_deg;
        target.NumTopBnc(end+1,1)=top_bounces;
        target.NumBotBnc(end+1,1)=bottom_bounces;
        arr(cell_index,layer)=target;
        diagnostics.mapped(cell_index,layer)=target.Narr;
    end

    function [fan_rays,limited]=trace_fan(stem,fan_input)
        % Only split the Bellhop I/O. All downstream ray pairing, including
        % neighbors straddling a chunk boundary, sees the original full fan.
        file=fullfile(folder,[stem '.ray']);
        uniform=fan_input(1)==-929;
        if uniform
            % Replicate Writeenv_bellhop %f and SubTab_dble, not linspace
            % over independently rounded endpoints for each subinterval.
            ends=sscanf(sprintf('%f ',fan_input(2:3)),'%f');
            total=fan_input(4);
            delta_deg=(ends(2)-ends(1))/(total-1);
            offsets=(0:total-1)*delta_deg;
            requested_deg=ends(1)+offsets;
        else
            requested_deg=sort(fan_input(:).');
            total=numel(requested_deg);
        end
        width=total;
        if compact
            cap_mib=option_value(opt,'ReverberationBatchLimitMiB',2048);
            validateattributes(cap_mib,{'numeric'},{'scalar','real','positive','finite'});
            % Estimate from horizontal extent and nominal step. Steep rays
            % can be longer, so monitor actual bytes and bisect on demand.
            estimate=56*max(1,1000*rbox/effective_step);
            width=min(total,max(1,floor(0.40*double(cap_mib)*2^20/estimate)));
            % For large jobs bound each launch even when grazing geometry
            % makes the horizontal estimate optimistic. The standard 2D
            % build can emit 100000 points per ray (about 5.4 MiB).
            if total*estimate>128*2^20, width=min(width,256); end
            width=min(width,batch_width_limit);
        end
        first_ray=1;
        limited=false;
        while first_ray<=total
            last_ray=min(first_ray+width-1,total);
            ids=first_ray:last_ray;
            partial=numel(ids)<total;
            if partial
                send=requested_deg(ids);
            else
                send=fan_input;
            end
            [guard,owned]=mono_ray_workspace(fullfile(folder,stem),compact); %#ok<ASGLU>
            [report,retry]=launch_rays(stem,send,uniform && partial,numel(ids)>1);
            if ~retry
                limited=limited || contains(report,'Insufficient storage for ray trajectory','IgnoreCase',true);
                piece=read_ray_file_all(file);
                if compact
                    assert(numel(piece)==numel(ids) && all(abs([piece.alpha]-requested_deg(ids))<1e-9), ...
                        'sonar:BoundaryRayRead','分批声线的数量、顺序或角度不匹配：%s',file);
                end
                if ~partial
                    fan_rays=piece;
                else
                    if first_ray==1, fan_rays(1,total)=piece(1); end
                    fan_rays(ids)=piece;
                end
            end
            clear guard
            if compact
                assert(~any(isfile(owned)),'sonar:WorkspaceCleanup','临时文件未能释放，停止后续批次。%s',file);
            end
            if retry
                split_retries=split_retries+1;
                width=floor(numel(ids)/2);
                % 同一传播腿的后续角扇复用拆分上限，仍逐批检查实际字节数。
                if reduced, batch_width_limit=min(batch_width_limit,width); end
            else
                first_ray=last_ray+1;
            end
        end
        if compact && option_value(opt,'ReverberationTraceBatches',false)
            fprintf('RAY_FAN %s rays=%d width=%d peak_MiB=%.3f launches=%d retries=%d\n', ...
                stem,total,width,batch_peak/2^20,batch_count,split_retries);
        end
        if compact, discarded_ray_files{end+1}=file; end
    end

    function [report,retry]=launch_rays(stem,angles,expanded,can_split)
        Write_bty(stem,bty);
        run_type='RG';
        bc='A*';
        if has_ext_env && strcmpi(rg_bottom_bc,'R*')
            bc='R*';
        elseif has_ext_env && rg_sbp_boost_db>0
            write_constant_sbp(stem,rg_sbp_boost_db);
            run_type='RG*';
        end
        if has_ext_env
            Writeenv_bellhop(stem,opt.CenterFrequencyHz,ssp,source_depth,ranges(end)/1000,env_depth/2, ...
                zbox,rbox,bottom,angles,run_type,opt.WaterAbsorptionModel,step,bc,expanded);
        else
            Writeenv_bellhop(stem,opt.CenterFrequencyHz,ssp,source_depth,ranges(end)/1000,env_depth/2, ...
                zbox,rbox,bottom,angles,run_type,opt.WaterAbsorptionModel,step);
        end
        retry=false;
        batch_count=batch_count+1;
        if compact
            [bytes,retry]=mono_guarded_bellhop(folder,stem,executable,opt,can_split);
            batch_peak=max(batch_peak,bytes);
            if retry, report=''; return; end
        else
            sonar_run_bellhop(folder,stem,executable);
        end
        assert(isfile([stem '.ray']) && isfile([stem '.prt']), ...
            'sonar:BellhopFailed','Bellhop 未生成 RAY 或 PRT：%s',stem);
        report=fileread([stem '.prt']);
        if contains(report,'FATAL ERROR','IgnoreCase',true)
            error('sonar:BellhopFailed','Bellhop %s 失败。%s',stem,report(max(1,end-2047):end));
        end
    end

    function rays_out=read_ray_file_all(file_path)
        fid=fopen(file_path,'rt');
        assert(fid>=0,'sonar:BoundaryRayRead','无法读取射线文件 %s。',file_path);
        close_file=onCleanup(@()fclose(fid));
        cnt=read_header(fid,opt.CenterFrequencyHz);
        rays_out=repmat(struct('alpha',0,'hits',zeros(0,12),'exit_info',struct(),'unclassified',0),1,cnt);
        for ray_idx=1:cnt
            [al,hs,unc,ex]=read_ray(fid);
            rays_out(ray_idx)=struct('alpha',al,'hits',hs,'exit_info',ex,'unclassified',unc);
        end
        assert_ray_end(fid,file_path);
        clear close_file;
    end

    function assert_ray_end(handle,file_path)
        % 合法文件只剩换行与空白。分块检查，避免读取异常文件的整个余部。
        while ~feof(handle)
            remainder=fread(handle,4096,'*char').';
            [~,read_error]=ferror(handle);
            assert((read_error==0 || feof(handle)) && isempty(strtrim(char(remainder))), ...
                'sonar:BoundaryRayRead','RAY 尾部读取失败或包含多余数据：%s',file_path);
        end
    end

    function assert_primary_angles(rays_in)
        if beam(1)==-929
            requested=linspace(beam(2),beam(3),beam(4));
        else
            requested=sort(beam(:).');
        end
        traced=[rays_in.alpha];
        % 均匀角扇端点以六位小数写入 ENV。
        assert(numel(traced)==numel(requested) && all(diff(traced)>0) && ...
            all(abs(traced-requested)<=5.001e-7), ...
            'sonar:BoundaryRayRead','主角扇 RAY 发射角与请求不一致：%s',ray_file);
    end

    function discard_ray_file(file_path)
        previous_recycle=recycle;
        restore_recycle=onCleanup(@()recycle(previous_recycle));
        recycle('off');
        delete(file_path);
        assert(~isfile(file_path),'sonar:RayDiscard','无法释放已校验的 RAY 文件：%s',file_path);
        discarded_ray_files{end+1}=file_path;
    end

    function [angle,hits,unclassified,exit_info]=read_ray(handle)
        angle=fscanf(handle,'%f',1);
        counts=fscanf(handle,'%d',3);
        assert(isscalar(angle) && isfinite(angle) && abs(angle)<90 && numel(counts)==3 && ...
            counts(1)>=1 && all(counts(2:3)>=0),'sonar:BoundaryRayRead','RAY 射线头部不完整或无效。');
        [coordinates,coordinate_count]=fscanf(handle,'%f',[2,counts(1)]);
        coordinates=coordinates.';
        assert(coordinate_count==2*counts(1) && all(isfinite(coordinates),'all') && ...
            abs(coordinates(1,1))<1e-6 && abs(coordinates(1,2)-source_depth)<1e-6, ...
            'sonar:BoundaryRayRead','RAY 坐标不完整或源点与输入不一致。');
        [hits,unclassified,exit_info]=trace_hits(coordinates,counts(2:3),terrain,slope,plane, ...
            corners,ssp,bottom,collision_tolerance,amp_cutoff,zbox,rbox,speed_at);
    end

    function [sampled,file]=shoot_corner_angles(angles,round_number)
        stem=sprintf('%s_corner_%02d',name,round_number);
        file=fullfile(folder,[stem '.ray']);
        assert(~isfile(file) && ~isfile([stem '.prt']),'sonar:OutputExists','不能复用旧射线文件：%s',file);
        [corner_rays,limited]=trace_fan(stem,angles);
        extra_rays=extra_rays+numel(angles);
        if limited
            diagnostics.trajectory_limit=true;
        end
        assert(~limited, ...
            'sonar:BoundaryRayRead','坡折补射线未输出完整轨迹：%s',file);
        assert(numel(corner_rays)==numel(angles), ...
            'sonar:BoundaryRayRead','坡折补射线数与请求不一致。');
        sampled=cell(size(angles));
        for index=1:numel(angles)
            alpha=corner_rays(index).alpha;
            hit=corner_rays(index).hits;
            unc=corner_rays(index).unclassified;
            ex=corner_rays(index).exit_info;
            assert(abs(alpha-angles(index))<1e-10,'sonar:BoundaryRayRead','坡折补射线角度与请求不一致。');
            % RT-3c: 不再静默丢弃补射线中的未分类或域外诊断
            diagnostics.unclassified_boundary_events=diagnostics.unclassified_boundary_events+unc;
            if ex.outside
                diagnostics.out_of_domain_rays=diagnostics.out_of_domain_rays+1;
            end
            sampled{index}=hit;
        end
        if discard_parsed_rays && ~compact, discard_ray_file(file); end
    end

    function [aux_rays,file]=shoot_aux_rays(angles,tag)
        angles=sort(double(angles(:)));
        aux_call_counter=aux_call_counter+1;
        stem=sprintf('%s_%s_%02d',name,tag,aux_call_counter);
        file=fullfile(folder,[stem '.ray']);
        assert(~isfile(file) && ~isfile([stem '.prt']),'sonar:OutputExists','不能复用旧射线文件：%s',file);
        [aux_rays,trajectory_limit]=trace_fan(stem,angles);
        extra_rays=extra_rays+numel(angles);
        if trajectory_limit
            diagnostics.trajectory_limit=true;
        end
        assert(numel(aux_rays)==numel(angles),'sonar:BoundaryRayRead','局部补射线数与请求不一致。');
        for index=1:numel(angles)
            assert(abs(aux_rays(index).alpha-angles(index))<1e-9, ...
                'sonar:BoundaryRayRead','局部补射线角度与请求不一致。');
            accumulate_ray_meta(aux_rays(index));
        end
        if discard_parsed_rays && ~trajectory_limit && ~compact
            discard_ray_file(file);
        end
    end

    function accumulate_ray_meta(ray)
        diagnostics.unclassified_boundary_events=diagnostics.unclassified_boundary_events+ray.unclassified;
        if ray.unclassified>0
            add_unresolved_event('unclassified_event',0,[ray.alpha,ray.alpha], ...
                [ray.exit_info.exit_r_m,ray.exit_info.exit_r_m],zeros(0,1), ...
                ray.exit_info.exit_time_s,'unclassified_boundary_reflection');
        end
        ex=ray.exit_info;
        if ex.outside
            diagnostics.out_of_domain_rays=diagnostics.out_of_domain_rays+1;
            if strcmp(ex.exit_kind,'range_max')
                % 判断出域射线是否可能折返并影响当前散射域与时窗
                time_lb=ex.exit_time_s+max(0,ex.exit_r_m-ranges(end))/c_max;
                if ex.exit_dir(1)>0 && (ex.exit_time_s>=max_time || time_lb>=max_time || ex.exit_r_m>=terrain(end,1)-1e-6)
                    diagnostics.domain_truncation.benign_exit_rays= ...
                        diagnostics.domain_truncation.benign_exit_rays+1;
                else
                    diagnostics.domain_truncation.relevant_truncation_rays= ...
                        diagnostics.domain_truncation.relevant_truncation_rays+1;
                    relevant_trunc_details(end+1)=struct('alpha_deg',ray.alpha, ...
                        'exit_r_m',ex.exit_r_m,'exit_z_m',ex.exit_z_m,'exit_time_s',ex.exit_time_s, ...
                        'exit_kind',ex.exit_kind,'time_lb_s',time_lb,'reason','out_of_domain_within_window'); %#ok<AGROW>
                end
            elseif strcmp(ex.exit_kind,'range_min')
                diagnostics.domain_truncation.negative_range_exit_rays= ...
                    diagnostics.domain_truncation.negative_range_exit_rays+1;
            elseif strcmp(ex.exit_kind,'box_z') && ex.exit_time_s<max_time
                diagnostics.domain_truncation.relevant_truncation_rays= ...
                    diagnostics.domain_truncation.relevant_truncation_rays+1;
                relevant_trunc_details(end+1)=struct('alpha_deg',ray.alpha, ...
                    'exit_r_m',ex.exit_r_m,'exit_z_m',ex.exit_z_m,'exit_time_s',ex.exit_time_s, ...
                    'exit_kind',ex.exit_kind,'time_lb_s',ex.exit_time_s,'reason','zbox_exit_within_window'); %#ok<AGROW>
            end
        end
        if ex.weak_killed
            diagnostics.weak_ray_truncation.killed_ray_count= ...
                diagnostics.weak_ray_truncation.killed_ray_count+1;
            diagnostics.weak_ray_truncation.max_killed_one_way_power= ...
                max(diagnostics.weak_ray_truncation.max_killed_one_way_power,ex.end_power);
            if ex.exit_time_s<max_time && ex.exit_r_m<=ranges(end)+1e-6
                diagnostics.weak_ray_truncation.relevant_killed_ray_count= ...
                    diagnostics.weak_ray_truncation.relevant_killed_ray_count+1;
                last_nb=0;
                if ~isempty(ray.hits), last_nb=ray.hits(end,10)+double(ray.hits(end,7)==2); end
                killed_details(end+1)=struct('alpha_deg',ray.alpha,'last_r_m',ex.exit_r_m, ...
                    'last_delay_s',ex.exit_time_s,'last_amp',sqrt(ex.end_power), ...
                    'last_nb',last_nb,'reason','bellhop_amp_cutoff'); %#ok<AGROW>
            end
        end
    end

    function [uncov,nv_det]=check_near_vertical_coverage(rays_list)
        % S2.5: 覆盖首撞击以及时窗内全部近垂直高阶碰撞；对斜坡高阶反射按相邻极角外推
        % 垂直轴极限 r(±90°)，区分真正的角盲锥缺口与物理下坡漂移下界。
        uncov=zeros(1,2);
        nv_det=empty_nv_details();
        if isempty(rays_list), return; end
        endpoints={rays_list(1),rays_list(end)};
        if numel(rays_list)>=2
            neighbors={rays_list(2),rays_list(end-1)};
        else
            neighbors={rays_list(1),rays_list(end)};
        end
        expected_first_side=[1,2];
        for ei=1:2
            ry=endpoints{ei};
            nb_ry=neighbors{ei};
            if (ei==1 && ry.alpha>=0) || (ei==2 && ry.alpha<=0), continue; end
            delta_rem=90-abs(ry.alpha);
            d_alpha_nb=abs(nb_ry.alpha-ry.alpha);
            for j=1:size(ry.hits,1)
                h=ry.hits(j,:);
                if h(2)>max_time, break; end
                side=h(7);
                r_vert_lb=0;
                % 首撞击始终要求覆盖到 r=0；高阶撞击在仍近垂向传播时按相邻极角估计垂直轴下界
                if j==1
                    if side~=expected_first_side(ei), continue; end
                else
                    if abs(h(4))>=0.2 || h(1)<=0, continue; end
                    if d_alpha_nb>0 && size(nb_ry.hits,1)>=j && isequal(nb_ry.hits(j,7:12),h(7:12))
                        dr_nb=abs(nb_ry.hits(j,1)-h(1));
                        r_blind=dr_nb*(delta_rem/d_alpha_nb);
                        r_vert_lb=max(0,h(1)-2*r_blind-1e-6);
                    end
                end
                missed=find(ranges>=r_vert_lb & ranges<h(1)-1e-7);
                if ~isempty(missed)
                    uncov(side)=max(uncov(side),numel(missed));
                    nv_det(end+1)=struct('boundary',side,'bounce_order',j, ...
                        'cell_index',missed(1),'range_m',ranges(missed(1)), ...
                        'extreme_hit_range_m',h(1),'extreme_angle_deg',ry.alpha, ...
                        'delay_s',h(2)); %#ok<AGROW>
                end
            end
        end
    end

    function add_unresolved_event(category,boundary,angle_bounds,range_bounds,cell_ids,min_delay,reason)
        if isfinite(detail_limit)
            if ~isfield(event_counts,category), event_counts.(category)=0; end
            event_counts.(category)=event_counts.(category)+1;
            if event_counts.(category)>detail_limit, return; end
        end
        unresolved_events(end+1)=struct('category',category,'boundary',boundary, ...
            'angle_bounds_deg',angle_bounds,'range_bounds_m',range_bounds, ...
            'cell_indices',cell_ids(:).','min_delay_s',min_delay,'reason',reason); %#ok<AGROW>
    end
end

function tf=is_surface_direct_hit(hit_index,hit_row,alpha_deg)
    tf=(hit_index==1 && hit_row(7)==1 && all(hit_row(9:12)==0) && alpha_deg<=0);
end

function [nv_left,nv_right]=build_near_vertical_ladder(fan_min,fan_max,delta_target,shift_frac)
    nv_left=zeros(0,1);
    nv_right=zeros(0,1);
    max_nv=64;
    if fan_min<0
        d_start=90+fan_min;
        if d_start>delta_target*(1+1e-9)
            m=min(max_nv,max(4,ceil(3*log2(d_start/delta_target))));
            exps=linspace(log10(d_start),log10(delta_target),m+1);
            if shift_frac>0 && m>=2
                dexp=exps(2)-exps(1);
                mid=exps(1:end-1)+shift_frac*dexp;
                exps=[mid,log10(delta_target)];
            else
                exps=exps(2:end);
            end
            nv_left=sort(-(90-10.^exps(:)));
            nv_left=nv_left(nv_left<fan_min-1e-11);
        end
    end
    if fan_max>0
        d_start=90-fan_max;
        if d_start>delta_target*(1+1e-9)
            m=min(max_nv,max(4,ceil(3*log2(d_start/delta_target))));
            exps=linspace(log10(d_start),log10(delta_target),m+1);
            if shift_frac>0 && m>=2
                dexp=exps(2)-exps(1);
                mid=exps(1:end-1)+shift_frac*dexp;
                exps=[mid,log10(delta_target)];
            else
                exps=exps(2:end);
            end
            nv_right=sort(90-10.^exps(:));
            nv_right=nv_right(nv_right>fan_max+1e-11);
        end
    end
end

function merged=merge_rays_sorted(a,b)
    if isempty(b), merged=a; return; end
    if isempty(a), merged=b; return; end
    all_r=[a(:).',b(:).'];
    [~,ord]=sort([all_r.alpha]);
    all_r=all_r(ord);
    keep=[true,diff([all_r.alpha])>1e-12];
    merged=all_r(keep);
end

function idx=find_interior_extrema(v)
    idx=zeros(1,0);
    if numel(v)<3, return; end
    d=diff(v);
    for k=2:numel(v)-1
        if d(k-1)*d(k)<=0 && (abs(d(k-1))>0 || abs(d(k))>0)
            idx(end+1)=k; %#ok<AGROW>
        end
    end
end

function u=unique_tol(vals,tol)
    if isempty(vals), u=zeros(0,1); return; end
    v=sort(double(vals(:)));
    keep=[true;diff(v)>tol];
    u=v(keep);
end

function write_constant_sbp(stem,gain_db)
    fid=fopen([stem '.sbp'],'w');
    assert(fid>=0,'sonar:SourceBeamPattern','Cannot write %s.sbp.',stem);
    cleanup=onCleanup(@()fclose(fid));
    fprintf(fid,'2\n-180.0 %.6f\n180.0 %.6f\n',gain_db,gain_db);
end

function [cutoff,is_controlled]=detect_bellhop_amp_cutoff(opt,executable,rg_bottom_bc,rg_sbp_boost_db)
    is_controlled=contains(char(executable),'bellhop_controlled','IgnoreCase',true) || ...
        strcmpi(rg_bottom_bc,'R*') || rg_sbp_boost_db>0;
    if isfield(opt,'BellhopAmpCutoff') && isfinite(opt.BellhopAmpCutoff)
        cutoff=double(opt.BellhopAmpCutoff);
        return
    end
    if strcmpi(rg_bottom_bc,'R*')
        cutoff=0;
        return
    end
    if rg_sbp_boost_db>0
        cutoff=0.005*10^(-rg_sbp_boost_db/20);
        return
    end
    if contains(char(executable),'bellhop_controlled','IgnoreCase',true)
        env_val=getenv('BELLHOP_AMP_CUTOFF');
        if ~isempty(env_val)
            v=str2double(env_val);
            if isfinite(v) && v>=0
                cutoff=v;
                return
            end
        end
        cutoff=0;
    else
        cutoff=0.005;
    end
end

function val=option_value(opt,name,default)
    val=default;
    if isstruct(opt) && isfield(opt,name) && ~isempty(opt.(name))
        val=opt.(name);
    end
end

function s=ternary_str(cond,a,b)
    if cond, s=a; else, s=b; end
end

function e=empty_unresolved_events()
    e=struct('category',{},'boundary',{},'angle_bounds_deg',{},'range_bounds_m',{}, ...
        'cell_indices',{},'min_delay_s',{},'reason',{});
end

function e=empty_nv_details()
    e=struct('boundary',{},'bounce_order',{},'cell_index',{},'range_m',{}, ...
        'extreme_hit_range_m',{},'extreme_angle_deg',{},'delay_s',{});
end

function e=empty_trunc_details()
    e=struct('alpha_deg',{},'exit_r_m',{},'exit_z_m',{},'exit_time_s',{}, ...
        'exit_kind',{},'time_lb_s',{},'reason',{});
end

function e=empty_killed_details()
    e=struct('alpha_deg',{},'last_r_m',{},'last_delay_s',{},'last_amp',{},'last_nb',{},'reason',{});
end

function e=empty_caustic_events()
    e=struct('boundary',{},'angle_bounds_deg',{},'extremum_alpha_deg',{},'extremum_range_m',{}, ...
        'cell_indices',{},'root_count_recovered',{},'phase_diff_rad',{},'amplitude_valid',{},'reason',{});
end

function n=read_header(fid,frequency)
    title_line=fgetl(fid); %#ok<NASGU>
    hz=sscanf(fgetl(fid),'%f');
    sources=sscanf(fgetl(fid),'%d');
    fan=sscanf(fgetl(fid),'%d');
    surface=sscanf(fgetl(fid),'%f');
    bottom=sscanf(fgetl(fid),'%f');
    format=strtrim(fgetl(fid));
    assert(isscalar(hz) && abs(hz-frequency)<1e-3 && isequal(sources(:),[1;1;1]) && ...
        numel(fan)==2 && fan(1)>=1 && fan(2)==1 && isscalar(surface) && surface==0 && ...
        isscalar(bottom) && bottom>0 && strcmp(format,'''rz'''), ...
        'sonar:BoundaryRayRead','需要本工程 Bellhop 的单源 2D RAY 格式。');
    n=fan(1);
end

function [hits,unclassified,exit_info]=trace_hits(coordinates,reported,terrain,slope,plane,corners,ssp,bottom,tolerance,amp_cutoff,zbox,rbox,speed_at)
    % 每行依次为距离、时延、弧长、入射方向两分量、先前反射功率、界面、
    % 物理平面、先前海面/海底次数、本段垂向/水平转向次数。
    d=diff(coordinates,1,1);
    ds=hypot(d(:,1),d(:,2));
    duplicate=ds<1e-7;
    events=[];
    if ~isempty(duplicate), events=find(duplicate & [true;~duplicate(1:end-1)]); end
    hits=zeros(numel(events),12);
    last=0;
    unclassified=0;
    outside=false;
    exit_kind='none';

    depth=max(ssp(1,1),min(ssp(1,end),coordinates(:,2)));
    c=speed_at(depth);
    change=diff(c);
    inv_speed=2./(c(1:end-1)+c(2:end));
    different=abs(change)>1e-8;
    start_c=c(1:end-1);
    inv_speed(different)=log1p(change(different)./start_c(different))./change(different);
    elapsed=[0;cumsum(ds.*inv_speed)];
    travel_length=[0;cumsum(ds)];

    last_nondup=find(~duplicate,1,'last');
    if isempty(last_nondup)
        end_dir=[1,0];
    else
        end_dir=d(last_nondup,:)/ds(last_nondup);
    end
    exit_r=coordinates(end,1);
    exit_z=coordinates(end,2);
    exit_t=elapsed(end);

    if isempty(events)
        unclassified=sum(reported);
        if any(coordinates(:,1)<-1e-6)
            outside=true; exit_kind='range_min';
        elseif any(coordinates(:,1)>terrain(end,1)+1e-5)
            outside=true; exit_kind='range_max';
        elseif abs(exit_z)>=zbox-1e-3
            outside=true; exit_kind='box_z';
        end
        exit_info=struct('outside',outside,'exit_kind',exit_kind,'exit_r_m',exit_r, ...
            'exit_z_m',exit_z,'exit_time_s',exit_t,'exit_dir',end_dir, ...
            'weak_killed',false,'end_power',1);
        return
    end

    previous_counts=[0 0];
    previous_power=1;
    previous_event=1;
    for point=events.'
        % events contains only the first duplicate of each consecutive run.
        incoming=point-1;
        if incoming<1
            continue
        end
        r=coordinates(point,1);
        z=coordinates(point,2);
        trace_range=coordinates(previous_event:point,1);
        if any(trace_range<-1e-6)
            outside=true; exit_kind='range_min';
            exit_r=min(trace_range); exit_z=z; exit_t=elapsed(point);
            break
        end
        if any(trace_range>terrain(end,1)+1e-5)
            outside=true; exit_kind='range_max';
            exit_r=max(trace_range); exit_z=z; exit_t=elapsed(point);
            break
        end
        unit=d(incoming,:)/ds(incoming);
        segment=segment_at(terrain,r);
        local_bottom=terrain(segment,2)+slope(segment)*(r-terrain(segment,1));
        towards_bottom=unit(2)-slope(segment)*unit(1);
        % 用入射段投回真实界面，校正 Bellhop 定位反射点时的最小推进。
        if abs(z)<=tolerance && unit(2)<0
            boundary=1;
            plane_id=0;
            normal=-unit(2);
            correction=-z/unit(2);
        elseif abs(z-local_bottom)<=tolerance*hypot(1,slope(segment)) && towards_bottom>0
            boundary=2;
            plane_id=plane(segment);
            normal=towards_bottom/hypot(1,slope(segment));
            correction=(local_bottom-z)/towards_bottom;
        else
            unclassified=unclassified+1;
            exit_kind='unclassified';
            break
        end
        if abs(correction)>tolerance
            unclassified=unclassified+1;
            exit_kind='unclassified';
            break
        end
        r=r+correction*unit(1);
        if r<0
            outside=true; exit_kind='range_min';
            exit_r=r; exit_z=z; exit_t=elapsed(point)+correction/c(point);
            break
        end
        if r>terrain(end,1)
            outside=true; exit_kind='range_max';
            exit_r=r; exit_z=z; exit_t=elapsed(point)+correction/c(point);
            break
        end
        if boundary==2 && (plane(segment_at(terrain,r))~=plane_id || any(abs(corners-r)<1e-6))
            plane_id=NaN;
        end
        traversed=d(previous_event:incoming,:);
        turn_z=count_turns(traversed(:,2));
        turn_r=count_turns(traversed(:,1));
        last=last+1;
        hits(last,:)=[r,elapsed(point)+correction/c(point),travel_length(point)+correction,unit,previous_power, ...
            boundary,plane_id,previous_counts,turn_z,turn_r];
        previous_event=point;
        previous_counts(boundary)=previous_counts(boundary)+1;
        if boundary==2
            previous_power=previous_power*bottom_reflection_power(c(point),normal,bottom);
        end
    end
    hits=hits(1:last,:);
    if ~outside
        unclassified=max(unclassified,sum(abs(reported(:).'-previous_counts)));
        if any(coordinates(previous_event:end,1)<-1e-6)
            outside=true; exit_kind='range_min';
        elseif any(coordinates(previous_event:end,1)>terrain(end,1)+1e-5)
            outside=true; exit_kind='range_max';
        elseif abs(exit_z)>=zbox-1e-3
            outside=true; exit_kind='box_z';
        end
    end
    % 识别 Bellhop Amp < amp_cutoff 在反射点处直接终止射线的事件（排除精确全透射 previous_power==0）
    weak_killed=false;
    if ~outside && amp_cutoff>0 && ~isempty(events) && events(end)>=size(coordinates,1)-2 && ...
            previous_power>0 && sqrt(previous_power)<=amp_cutoff*1.05 && abs(exit_r)<1000*rbox-1e-3
        weak_killed=true;
        exit_kind='weak_ray';
        if last>0
            exit_r=hits(last,1);
            exit_t=hits(last,2);
        end
    end
    exit_info=struct('outside',outside,'exit_kind',exit_kind,'exit_r_m',exit_r, ...
        'exit_z_m',exit_z,'exit_time_s',exit_t,'exit_dir',end_dir, ...
        'weak_killed',weak_killed,'end_power',previous_power);
end

function turns=count_turns(component)
    sign_series=sign(component(abs(component)>1e-7));
    turns=nnz(diff(sign_series)~=0);
end

function segment=segment_at(terrain,r)
    segment=find(terrain(:,1)<=r,1,'last');
    if isempty(segment), segment=1; end
    segment=min(segment,size(terrain,1)-1);
end

function power=bottom_reflection_power(water_speed,normal,bottom)
    % 精确复声速形式，对应 Bellhop 的 W 单位流体半空间反射。
    relative_loss=bottom(5)*log(10)/(40*pi);
    index=water_speed/(bottom(3)*(1+1i*relative_loss));
    normal=min(1,normal);
    vertical_wavenumber=sqrt((index-1)*(index+1)+normal^2);
    impedance=bottom(4)*normal;
    power=abs((impedance-vertical_wavenumber)/(impedance+vertical_wavenumber))^2;
    assert(isfinite(power) && power<=1+1e-10,'sonar:BoundaryRayReflection','海底反射功率无效。');
    power=min(1,power);
end

function smooth=can_continue_across_zero(ssp,source_depth,alpha_right,zero_hit)
    smooth=false;
    if isempty(zero_hit) || alpha_right<=0 || alpha_right>=90, return; end
    ssp_env=reshape(sscanf(sprintf('%f ',ssp),'%f'),size(ssp));
    z_s=sscanf(sprintf('%f',source_depth),'%f');
    if z_s>=ssp_env(1,end), return; end
    z_below=[z_s,ssp_env(1,ssp_env(1,:)>z_s)];
    c_below=interp1(ssp_env(1,:),ssp_env(2,:),z_below,'linear');
    c_turn=c_below(1)/cosd(alpha_right);
    for k=1:numel(z_below)-1
        if c_below(k+1)<=c_below(k), return; end
        if c_below(k+1)>=c_turn
            smooth=true;
            return
        end
    end
end
