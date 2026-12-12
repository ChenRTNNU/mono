function [roots,unresolved,info]=mono_surface_direct_paths(ranges,terrain,ssp,source_depth,fan,max_time)
%MONO_SURFACE_DIRECT_PATHS 求分层介质中不经反射或转向的海面直达路径。
%   仅在实际角扇 fan=[alpha_min,alpha_max]（度，向下为正）内求根。
%   roots 各列为单元索引、单程时延、弧长、发射角、入射角、射线管扩展功率。
%   unresolved 为无法确认的候选单元索引；info 提供原因明细与边界范围。
    roots=zeros(0,6);
    unresolved=zeros(0,1);
    unresolved_details=struct('cell_index',{},'range_m',{},'reason',{});
    info=struct('unresolved_details',unresolved_details,'min_range_m',NaN, ...
        'max_range_m',NaN,'critical_range_m',NaN,'direct_limit_m',NaN,'zero_hit',[]);
    ranges=double(ranges(:));
    if isempty(ranges) || numel(fan)<2 || fan(1)>=0 || fan(2)<=fan(1) || source_depth<=0
        return
    end

    % ENV 中的深度、声速和源深均按 %f（六位小数）写入，与原生追踪保持同一剖面。
    ssp=reshape(sscanf(sprintf('%f ',ssp),'%f'),size(ssp));
    source_depth=sscanf(sprintf('%f',source_depth),'%f');
    if source_depth<=0, return; end
    [z_unique,idx_unique]=unique(ssp(1,:),'stable');
    ssp=[z_unique;ssp(2,idx_unique)];
    depth=[0,ssp(1,ssp(1,:)>0 & ssp(1,:)<source_depth),source_depth];
    speed=interp1(ssp(1,:),ssp(2,:),depth,'linear');
    source_speed=speed(end);
    cmax=max(speed);
    ratio=speed/cmax;
    deficit=max(0,(cmax-speed)/cmax);
    v_base=sqrt(deficit.*(1+ratio));
    source_only_max=(source_speed==cmax) && numel(speed)>=2 && all(speed(1:end-1)<cmax);

    % 用半角公式求 1-q = 1 - (cmax/c_s)*cosd(alpha)，避免近临界和近水平抵消。
    alpha_low=double(fan(1));
    alpha_high=min(double(fan(2)),0);
    one_minus_low=((source_speed-cmax)+2*cmax*sind(alpha_low/2)^2)/source_speed;
    one_minus_high=((source_speed-cmax)+2*cmax*sind(alpha_high/2)^2)/source_speed;
    if one_minus_low<0, return; end

    beta_high=2*asind(min(1,sqrt(one_minus_low/2)));
    beta_limit=2*asind(min(1,sqrt(max(one_minus_high,0)/2)));
    % 当 cmax 仅在源深度单点取得时，alpha=0° 为正则有限点，无需切除近临界窄带。
    if source_only_max
        beta_tol=0;
        near_critical=false;
    else
        beta_tol=1e-9; % 度，对应 w=sind(beta)~1.7e-11、1-q~1.5e-22。
        near_critical=(beta_limit<=beta_tol);
    end
    beta_low=max(beta_limit,beta_tol);

    if source_only_max && one_minus_high<=0
        [r0,t0,arc0,~,v0]=integrate(0,depth,speed,ratio,v_base);
        [clear0,ok0]=water_clearance(0,r0,r0);
        if ok0 && isfinite(clear0) && clear0>1e-6 && isfinite(r0) && isfinite(t0) && isfinite(arc0)
            info.zero_hit=[r0,t0,arc0,ratio(1),-v0(1),1,1,0,0,0,0,0];
        end
    end

    if beta_high<=beta_low
        min_range=distance(beta_high,depth,ratio,v_base);
        critical_range=distance(beta_limit,depth,ratio,v_base);
        info.min_range_m=min_range;
        info.max_range_m=min_range;
        info.critical_range_m=critical_range;
        info.direct_limit_m=critical_range;
        if isfinite(min_range)
            crit_cells=find(ranges>=min_range & ranges<=critical_range & ...
                hypot(ranges,source_depth)/cmax<=max_time);
            for cell_index=crit_cells.'
                add_unresolved(cell_index,'near_critical_grazing');
            end
        end
        info.unresolved_details=unresolved_details;
        return
    end

    [min_range,min_time]=integrate(beta_high,depth,speed,ratio,v_base);
    [max_range,max_range_time]=integrate(beta_low,depth,speed,ratio,v_base);
    info.min_range_m=min_range;
    info.max_range_m=max_range;
    if near_critical
        critical_range=distance(beta_limit,depth,ratio,v_base);
        info.critical_range_m=critical_range;
        info.direct_limit_m=critical_range;
        q_upper=cosd(beta_low);
        time_lb_crit=max(hypot(ranges,source_depth)/cmax, ...
            max_range_time+(q_upper/cmax)*(ranges-max_range));
        crit_cells=find(ranges>=max_range & ranges<=critical_range & time_lb_crit<=max_time);
        for cell_index=crit_cells.'
            add_unresolved(cell_index,'near_critical_grazing');
        end
        in_band=(ranges>=min_range & ranges<max_range);
    else
        info.critical_range_m=max_range;
        info.direct_limit_m=max_range;
        in_band=(ranges>=min_range & ranges<=max_range);
    end
    q_lower=cosd(beta_high);
    time_lb=max(hypot(ranges,source_depth)/cmax, ...
        min_time+(q_lower/cmax)*(ranges-min_range));
    eligible=find(in_band & time_lb<=max_time);

    for cell_index=eligible.'
        radius=ranges(cell_index);
        if radius==min_range
            beta=beta_high;
        elseif ~near_critical && radius==max_range
            beta=beta_low;
        else
            try
                beta=fzero(@(b)distance(b,depth,ratio,v_base)-radius,[beta_low,beta_high]);
            catch
                add_unresolved(cell_index,'root_solver_failed');
                continue
            end
        end
        if ~isfinite(beta) || beta<beta_low || beta>beta_high
            add_unresolved(cell_index,'root_solver_failed');
            continue
        end
        [r_check,time,length_m,dr_dalpha,normal]=integrate(beta,depth,speed,ratio,v_base);
        if ~isfinite(r_check) || abs(r_check-radius)>max(1e-6,1e-9*radius)
            add_unresolved(cell_index,'root_solver_failed');
            continue
        end
        if time>max_time, continue; end
        [clearance,clearance_ok]=water_clearance(beta,radius,r_check);
        if ~clearance_ok || ~isfinite(clearance)
            add_unresolved(cell_index,'clearance_solver_failed');
            continue
        end
        if clearance<-1e-6, continue; end
        if clearance<=1e-6
            add_unresolved(cell_index,'grazing_bottom_clearance');
            continue
        end
        normal_top=normal(1);
        normal_source=normal(end);
        if ~isfinite(normal_top) || normal_top<=1e-8
            add_unresolved(cell_index,'near_grazing_surface_incidence');
            continue
        end
        if numel(normal)>2 && min(normal(2:end-1))<=1e-8
            add_unresolved(cell_index,'near_critical_grazing');
            continue
        end
        if ~isfinite(dr_dalpha) || dr_dalpha<1e-5
            add_unresolved(cell_index,'near_caustic_spreading');
            continue
        end
        q=cosd(beta);
        alpha=-atan2d(normal_source,q*ratio(end));
        incidence=-atan2d(normal_top,q*ratio(1));
        spreading=q*speed(1)/cmax/(radius*dr_dalpha*normal_top);
        if ~isfinite(spreading) || spreading<=0 || ~isfinite(time) || ~isfinite(length_m)
            add_unresolved(cell_index,'nonfinite_path');
            continue
        end
        roots(end+1,:)=[cell_index,time,length_m,alpha,incidence,spreading]; %#ok<AGROW>
    end
    info.unresolved_details=unresolved_details;

    function add_unresolved(index,reason)
        unresolved(end+1,1)=index;
        unresolved_details(end+1,1)=struct('cell_index',index,'range_m',ranges(index),'reason',reason);
    end

    function value=distance(beta,z,r_loc,vb_loc)
        % q=cosd(beta)=p*cmax，w=sind(beta)。v=hypot(sqrt(1-r^2),r*w) 消除近临界抵消。
        q_loc=cosd(beta);
        w_loc=sind(beta);
        u=q_loc*r_loc;
        v=hypot(vb_loc,r_loc*w_loc);
        value=sum(diff(z).*(u(1:end-1)+u(2:end))./(v(1:end-1)+v(2:end)));
    end

    function [r_val,t_val,length_m,dr_dalpha_val,v]=integrate(beta,z,c,r_loc,vb_loc)
        q_loc=cosd(beta);
        w_loc=sind(beta);
        p=q_loc/cmax;
        u=q_loc*r_loc;
        v=hypot(vb_loc,r_loc*w_loc);
        c0=c(1:end-1); c1=c(2:end);
        v0=v(1:end-1); v1=v(2:end);
        dc=c1-c0; dz=diff(z); sum_v=v0+v1;
        r_val=sum(dz.*(u(1:end-1)+u(2:end))./sum_v);
        if nargout<2, return; end
        different=dc~=0;
        t_seg=dz./(c0.*v0);
        t_seg(different)=dz(different)./dc(different).*(log1p(dc(different)./c0(different))+ ...
            log1p(p^2*dc(different).*(c0(different)+c1(different))./ ...
            (sum_v(different).*(1+v1(different)))));
        t_val=sum(t_seg);
        if nargout<3, return; end
        arc=dz./v0;
        pdc=p*dc;
        active=pdc~=0;
        if any(active)
            % 正弦角差采用有理化的叉积，避免小声速差相减。
            u0=u(1:end-1); u1=u(2:end);
            cross=pdc(active).*(v0(active)+u0(active).*(u0(active)+u1(active))./sum_v(active));
            arc(active)=dz(active).*atan2(cross, ...
                v0(active).*v1(active)+u0(active).*u1(active))./pdc(active);
        end
        length_m=sum(arc);
        v_s=v(end);
        if v_s>0
            ratio0=v_s./v0;
            ratio1=v_s./v1;
        else
            % 源点为唯一 cmax 且 beta=0 时，仅最后一段 v1(end)==v_s 给出极限比 1。
            ratio0=zeros(size(v0));
            ratio1=zeros(size(v1));
            if v1(end)==0, ratio1(end)=1; end
        end
        dr_dalpha_val=sum(dz.*(c0+c1).*(v_s*sum_v+p^2*(c0.^2.*ratio0+c1.^2.*ratio1))./sum_v.^2)/source_speed;
    end

    function [clearance,ok]=water_clearance(beta,radius,r_check)
        % 分段线性底面与射线净空的极值只可能在端点、介质节点或切线处。
        ok=true;
        if terrain(1,1)>0 || terrain(end,1)<radius
            ok=false;
            clearance=NaN;
            return
        end
        interior=terrain(:,1)>0 & terrain(:,1)<radius;
        nodes=[0,interp1(terrain(:,1),terrain(:,2),0,'linear'); ...
            terrain(interior,:); ...
            radius,interp1(terrain(:,1),terrain(:,2),radius,'linear')];
        seg_slopes=diff(nodes(:,2))./diff(nodes(:,1));
        max_factor=max(hypot(1,seg_slopes));
        clearance=(min(nodes(:,2))-source_depth)/max_factor;
        if clearance>1e-6, return; end
        at=@(z)range_at_depth(beta,z);
        depths=[source_depth;zeros(size(nodes,1)-2,1);0];
        for j=2:numel(depths)-1
            target_r=nodes(j,1);
            if target_r>=r_check
                if target_r-r_check<=max(1e-6,1e-9*radius)
                    depths(j)=0;
                    continue
                end
                ok=false;
                clearance=NaN;
                return
            end
            hi_z=depths(j-1);
            if at(hi_z)>=target_r, hi_z=source_depth; end
            try
                z_node=fzero(@(z)at(z)-target_r,[0,hi_z]);
            catch
                ok=false;
                clearance=NaN;
                return
            end
            if ~isfinite(z_node) || z_node<0 || z_node>source_depth || ...
                    abs(at(z_node)-target_r)>max(1e-6,1e-9*radius)
                ok=false;
                clearance=NaN;
                return
            end
            depths(j)=z_node;
        end
        clearance=Inf;
        q_val=cosd(beta);
        for j=1:numel(depths)-1
            lower=depths(j+1); upper_z=depths(j);
            slope=seg_slopes(j);
            factor=hypot(1,slope);
            seg_min=min(nodes(j,2)-upper_z,nodes(j+1,2)-lower);
            clearance=min(clearance,seg_min/factor);
            if slope>=0 || upper_z<=lower || q_val<=0, continue; end
            z=[lower,depth(depth>lower & depth<upper_z),upper_z];
            c=interp1(depth,speed,z,'linear');
            tangent=cmax/(q_val*factor);
            cross=find((c(1:end-1)-tangent).*(c(2:end)-tangent)<0);
            extrema=[z(2:end-1),z(cross)+(z(cross+1)-z(cross)).* ...
                (tangent-c(cross))./(c(cross+1)-c(cross))];
            for z0=extrema
                seg_gap=nodes(j,2)+slope*(at(z0)-nodes(j,1))-z0;
                clearance=min(clearance,seg_gap/factor);
            end
        end
    end

    function r_val=range_at_depth(beta,z)
        if z==source_depth, r_val=0; return; end
        span=[z,depth(depth>z)];
        c_span=interp1(depth,speed,span,'linear');
        r_loc=c_span/cmax;
        vb_loc=sqrt(max(0,(cmax-c_span)/cmax).*(1+r_loc));
        r_val=distance(beta,span,r_loc,vb_loc);
    end
end
