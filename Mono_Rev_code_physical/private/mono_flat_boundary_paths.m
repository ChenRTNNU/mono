function [arr,diagnostics]=mono_flat_boundary_paths(r_km,water_depth,c,source_depth,opt,bottom,time_end_s)
%MONO_FLAT_BOUNDARY_PATHS 平底等声速水层中的实际界面入射路径。
%   两列分别为海面和海底。每项表示一个独立镜像路径，反射次数只计终点之前。
%   A 含水体吸收和途中反射，delay 保留实传播时间。
    validateattributes(r_km,{'numeric'},{'vector','nonempty','real','finite','nonnegative'});
    validateattributes(water_depth,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(c,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(source_depth,{'numeric'},{'scalar','real','finite','>',0,'<',water_depth});
    validateattributes(time_end_s,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(bottom,{'numeric'},{'vector','real','finite'});
    assert(numel(bottom)>=5 && bottom(2)==1 && all(bottom(3:4)>0) && bottom(5)>=0, ...
        'sonar:FlatBoundaryBottom','镜像路径要求均匀流体海底半空间。');
    water_depth=double(water_depth);
    c=double(c);
    source_depth=double(source_depth);
    time_end_s=double(time_end_s);
    bottom=double(bottom);
    absorption=validatestring(opt.WaterAbsorptionModel,{'none','thorp'});
    alpha_db_per_km=0;
    if strcmp(absorption,'thorp')
        alpha_db_per_km=sonar_thorp_absorption(opt.CenterFrequencyHz);
    end
    alpha_nepers_per_m=alpha_db_per_km*log(10)/20000;
    max_length=c*time_end_s;
    assert(isfinite(max_length),'sonar:FlatBoundaryTimeWindow','镜像路径的时间窗超出数值范围。');
    matched_bottom=bottom(3)==c && bottom(4)==1 && bottom(5)==0;

    empty_column=zeros(0,1);
    empty=struct('Narr',0,'A',empty_column,'delay',empty_column, ...
        'SrcDeclAngle',empty_column,'RcvrDeclAngle',empty_column, ...
        'NumTopBnc',empty_column,'NumBotBnc',empty_column);
    r=1000*double(r_km(:));
    arr=repmat(empty,numel(r),2);
    for k=1:numel(r)
        if r(k)>=max_length, continue; end
        max_vertical=sqrt(max_length-r(k))*sqrt(max_length+r(k));
        first_plane=ceil((source_depth-max_vertical)/water_depth);
        last_plane=floor((source_depth+max_vertical)/water_depth);
        if matched_bottom
            % 经过匹配底的路径严格为零。保留两个直达和经海面一次反射到海底的路径。
            first_plane=max(first_plane,-1);
            last_plane=min(last_plane,1);
        end
        plane=(first_plane:last_plane).';
        vertical=plane*water_depth-source_depth;
        length_m=hypot(r(k),vertical);
        travel_s=length_m/c;

        % 展开域中按顺序穿过 qH 平面。偶数 q 对应海面，奇数 q 对应海底。
        % 对下行发射的路径，从 q=1 起计途中反射。上行路径从 q=0 起计。
        prior_reflections=max(plane-1,-plane);
        n_top=floor(prior_reflections/2)+(plane<=0 & mod(prior_reflections,2)==1);
        n_bottom=prior_reflections-n_top;
        sine=abs(vertical)./length_m;
        reflection=bottom_reflection(c,bottom,sine);
        keep=travel_s<time_end_s & (n_bottom==0 | reflection~=0);
        amplitude=(-1).^n_top.*reflection.^n_bottom.*exp(-alpha_nepers_per_m*length_m)./length_m;
        launch=atan2d(vertical,r(k));
        boundary=1+mod(plane,2);
        incidence=abs(launch).*(2*boundary-3);
        for side=1:2
            indices=find(keep & boundary==side);
            [~,order]=sort(travel_s(indices));
            indices=indices(order);
            arr(k,side)=struct('Narr',numel(indices),'A',amplitude(indices), ...
                'delay',travel_s(indices),'SrcDeclAngle',launch(indices), ...
                'RcvrDeclAngle',incidence(indices),'NumTopBnc',n_top(indices), ...
                'NumBotBnc',n_bottom(indices));
        end
    end

    diagnostics=struct('backend','flat_constant_sound_speed_image_rays', ...
        'boundary_depth_m',[0,water_depth],'leg_time_limit_s',time_end_s, ...
        'water_absorption_db_per_km',alpha_db_per_km,'arrival_count',reshape([arr.Narr],size(arr)), ...
        'ray_fan_independent',true,'unresolved_count',0, ...
        'branch_completeness',struct('complete',true,'unresolved_events',struct([])), ...
        'angular_coverage',struct('near_vertical_complete',true,'ray_fan_independent',true), ...
        'domain_truncation',struct('out_of_domain_rays',0,'benign_exit_rays',0, ...
            'relevant_truncation_rays',0,'negative_range_exit_rays',0), ...
        'weak_ray_truncation',struct('amp_cutoff',0,'killed_ray_count',0, ...
            'relevant_killed_ray_count',0,'controlled_bellhop_used',false), ...
        'caustic',struct('fold_brackets_detected',0,'fold_subbranches_resolved',0, ...
            'near_caustic_amplitude_unsupported_count',0,'caustic_events',struct([])));
end

function reflection=bottom_reflection(c,bottom,sine)
    % Bellhop 的 W 单位把底吸收写入复声速。向下传播选取衰减的法向波数支。
    loss=bottom(5)*log(10)/(40*pi);
    index=c/(bottom(3)*(1+1i*loss));
    normal=sqrt((index-1)*(index+1)+sine.^2);
    evanescent=imag(normal)>0;
    normal(evanescent)=conj(normal(evanescent));
    impedance=bottom(4)*sine; % 水密度采用工程 Bellhop 约定 1 g/cm^3。
    reflection=(impedance-normal)./(impedance+normal);
end
