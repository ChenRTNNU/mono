function radial=fun_computation_RL_TimeAngle_ForMon2(base,bty,range_km,ssp,env_depth,ship,opt,tx,rx,bearing,time_s,reference,map_average)
%FUN_COMPUTATION_RL_TIMEANGLE_FORMON2 合成单条径向的整圆等效混响功率。
%   测试可提供 reference 到达记录，正常计算通过工程 Bellhop 生成两程到达。
    if nargin<13, map_average=[]; end
    r=range_km(:).';
    n=numel(r);
    h=interp1(bty(:,1),bty(:,2),r,'linear');
    assert(all(isfinite(h)&h>0),'sonar:ReverberationWater','散射点须位于连续水域。');
    inset_m=1;
    if isfield(opt,'BoundaryInsetM'), inset_m=opt.BoundaryInsetM; end
    inset=min(inset_m,h/3);
    zt=inset;
    zb=h-inset;

    % 每个环带都从 0 到径向计算上限的一部分。坡底面积逐地形线段积分。
    edges=[0,(r(1:end-1)+r(2:end))/2,bty(end,1)]*1000;
    horizontal_area=pi*diff(edges.^2);
    slope_gradient=diff(bty(:,2))./(1000*diff(bty(:,1)));
    slope=interp1(bty(:,1),[atand(slope_gradient);atand(slope_gradient(end))],r,'previous');
    segment_start=1000*bty(1:end-1,1);
    segment_end=1000*bty(2:end,1);
    segment_factor=hypot(1,slope_gradient);
    bottom_area=zeros(size(r));
    for cell_index=1:n
        left=max(edges(cell_index),segment_start);
        right=min(edges(cell_index+1),segment_end);
        bottom_area(cell_index)=pi*sum(max(0,(right-left).*(right+left)).*segment_factor);
    end
    bottom_speed=interp1(ssp(1,:),ssp(2,:),h,'linear');
    radial=struct('range_km',r,'bottom_depth_m',h, ...
        'surface_receiver_depth_m',zt,'bottom_receiver_depth_m',zb, ...
        'surface_cell_area_m2',horizontal_area,'bottom_cell_area_m2',bottom_area, ...
        'arrivals_files',{{}},'arrivals_count',zeros(n,2),'arrivals_count_rx',zeros(n,2));
    if ~isempty(map_average), cell_power=zeros(n,size(map_average,2),2); end

    if nargin>=12 && ~isempty(reference)
        bottom=reference.bottom;
        roughness=reference.roughness;
        [rd,~,indices]=unique([zt(:);zb(:)]);
        [arr,receive_arr,radial.arrivals_files]=reference.load_arrivals(rd);
        indices=reshape(indices,n,2);
        power=accumulate(1:n,arr,receive_arr,indices);
    else
        [bottom,beam]=sonar_bellhop_settings(env_depth,opt);
        roughness=opt.ReverberationBottomRoughness;
        % 当前 Bellhop 的规则 ARR 网格取深度与距离的笛卡尔积。分段写入接收点，
        % 以限制无用的网格点和内存，并给每个点保留足够的到达记录容量。
        block_limit=50000;
        power=zeros(2,numel(time_s));
        first=1;
        while first<=n
            last=min(n,first+floor(sqrt(block_limit/2))-1);
            [rd,~,indices]=unique([zt(first:last).';zb(first:last).']);
            if n-first+1>last-first+1
                extended=min(n,first+floor(block_limit/numel(rd))-1);
                [all_depths,~,all_indices]=unique([zt(first:extended).';zb(first:extended).']);
                if (extended-first+1)*numel(all_depths)<=block_limit
                    last=extended;
                    rd=all_depths;
                    indices=all_indices;
                end
            end
            block=first:last;
            stem=sprintf('%s_%04d',base,first);
            [arr,file,capacity]=boundary_arrivals([stem '_tx'],bty,ssp,env_depth, ...
                ship.depth_m,r(block),rd,opt,bottom,beam,ship.bellhop_executable);
            radial.arrivals_files{end+1}=file;
            receive_arr=arr;
            if ship.receive_depth_m~=ship.depth_m
                [receive_arr,file,capacity_rx]=boundary_arrivals([stem '_rx'],bty,ssp,env_depth, ...
                    ship.receive_depth_m,r(block),rd,opt,bottom,beam,ship.bellhop_executable);
                radial.arrivals_files{end+1}=file;
                capacity=min(capacity,capacity_rx);
            end
            power=power+accumulate(block,arr,receive_arr,reshape(indices,numel(block),2));
            if any(radial.arrivals_count(block,:)>=capacity,'all') || ...
                    any(radial.arrivals_count_rx(block,:)>=capacity,'all')
                warning('sonar:ArrivalCapacity','Bellhop 的界面到达数已达到存储上限 %d，结果可能漏掉弱到达。%s',capacity,file);
            end
            first=last+1;
        end
    end
    assert(all(isfinite(power),'all'),'sonar:InvalidScattering','累积混响功率超出数值范围。');
    radial.surface_relative_db=10*log10(power(1,:));
    radial.bottom_relative_db=10*log10(power(2,:));
    if ~isempty(map_average)
        radial.range_edges_km=edges/1000;
        radial.surface_cell_power=cell_power(:,:,1);
        radial.bottom_cell_power=cell_power(:,:,2);
    end

    function bin_power=accumulate(block,tx_arr,rx_arr,depth_indices)
        bin_power=zeros(2,numel(time_s));
        for local_k=1:numel(block)
            k=block(local_k);
            for j=1:2
                d=depth_indices(local_k,j);
                a=tx_arr(local_k,d);
                b=rx_arr(local_k,d);
                radial.arrivals_count(k,j)=double(a.Narr);
                radial.arrivals_count_rx(k,j)=double(b.Narr);
                if a.Narr==0 || b.Narr==0, continue; end
                [delay,weights]=pair_power(a,b,j==1,slope(k),bottom_speed(k), ...
                    [horizontal_area(k),bottom_area(k)],bottom,roughness,ship,opt,tx,rx,bearing);
                pulse_power=mono_reverberation_pulse_bins(delay,weights, ...
                    opt.ReverberationTimeStepS,opt.PulseDurationS,numel(time_s));
                bin_power(j,:)=bin_power(j,:)+pulse_power;
                if ~isempty(map_average), cell_power(k,:,j)=pulse_power*map_average; end
            end
        end
    end
end

function [arr,file,capacity]=boundary_arrivals(base,bty,ssp,env_depth,source_depth,r,rd,opt,bottom,beam,executable)
    [folder,name]=fileparts(base);
    old_dir=pwd;
    restore_directory=onCleanup(@()cd(old_dir));
    cd(folder);
    Write_bty(name,bty);
    zbox=sonar_bellhop_box_depth(env_depth,source_depth,rd);
    % 几何帽束为逐途估计提供窄支撑，减少宽高斯束的独立记录被平方后对射线数的依赖。
    Writeenv_bellhop(name,opt.CenterFrequencyHz,ssp,source_depth,r,rd,zbox, ...
        max(bty(end,1)*1.05,bty(end,1)+1e-3),bottom,beam,'AG',opt.WaterAbsorptionModel,opt.RayStepM);
    [status,output]=system(sprintf('"%s" "%s"',executable,name));
    if ~isempty(output)
        fid=fopen([name '.console.txt'],'wt');
        if fid>=0
            fprintf(fid,'%s',output);
            fclose(fid);
        end
    end
    file=[base '.arr'];
    assert(status==0 && isfile(file) && isfile([name '.prt']), ...
        'sonar:BellhopFailed','Bellhop 失败（%d）。请查看 %s.prt。%s',status,base,output);
    prt=fileread([name '.prt']);
    assert(~contains(prt,'FATAL ERROR','IgnoreCase',true), ...
        'sonar:BellhopFailed','Bellhop 报告传播错误。请查看 %s.prt。',base);
    if contains(prt,'Insufficient storage for ray trajectory','IgnoreCase',true)
        warning('sonar:RayTrajectoryCapacity','Bellhop 射线步数达到上限，部分路径可能被截断。%s.prt',base);
    end
    [arr,pos]=read_arrivals_asc(file);
    assert(isequal(size(arr),[numel(r) numel(rd)]) && isscalar(pos.s.z) && ...
        abs(pos.s.z-source_depth)<1e-3 && abs(pos.freq-opt.CenterFrequencyHz)<1e-3 && ...
        numel(pos.r.z)==numel(rd) && max(abs(pos.r.z(:)-rd(:)))<1e-3 && ...
        numel(pos.r.r)==numel(r) && max(abs(pos.r.r(:)-1000*r(:)))<0.03, ...
        'sonar:ReverberationArrivalGrid','Bellhop ARR 源点或接收网格与输入不一致。%s',file);
    token=regexp(prt,'Maximum # of arrivals\s*=\s*(\d+)','tokens','once');
    capacity=Inf;
    if ~isempty(token), capacity=str2double(token{1}); end
end

function [delay,p]=pair_power(a,b,surface,slope,water_speed,area,bottom,roughness,ship,opt,tx,rx,bearing)
    omega=2*pi*opt.CenterFrequencyHz;
    [g,t,launch,graz]=arrival_power(a,surface,slope,omega);
    [gr,tr,launch_r,graz_r]=arrival_power(b,surface,slope,omega);
    if isempty(g) || isempty(gr), delay=[]; p=[]; return; end
    txg=directivity_gain_3d_db(tx,bearing+zeros(size(launch)),launch, ...
        ship.transmit_yaw_deg,ship.transmit_pitch_deg,ship.transmit_roll_deg);
    rxg=directivity_gain_3d_db(rx,bearing+zeros(size(launch_r)),launch_r, ...
        ship.yaw_deg,ship.pitch_deg,ship.roll_deg)+ship.receiver_gain_db;
    if surface
        scattering=fun_Scatter_intensity_Lambert2D_top(graz,graz_r,opt.ReverberationSurfaceMuDb);
        cell_area=area(1);
    else
        scattering=fun_Scatter_intensity_Lambert3D_bot(water_speed,bottom,graz,graz_r, ...
            roughness,opt.ReverberationBottomMuDb);
        cell_area=area(2);
    end
    weights=(g.*10.^(txg(:)/10))*(gr.*10.^(rxg(:)/10)).';
    delay=t+tr.';
    p=weights.*scattering*cell_area;
    assert(all(isfinite(p(:))&p(:)>=0),'sonar:InvalidScattering','散射路径对功率必须有限且非负。');
end

function [g,t,launch,graz]=arrival_power(a,surface,slope,omega)
    declination=double(a.RcvrDeclAngle(:));
    if surface
        projection=-sind(declination);
    else
        projection=sind(declination-slope);
    end
    % 深度向下为正。仅选取沿法向朝向散射面的到达。
    valid=projection>0;
    assert(all(isfinite(declination)),'sonar:InvalidArrivals','ARR 到达角必须有限。');
    graz=asind(projection(valid));
    delay=double(a.delay(:));
    amplitude=double(a.A(:));
    launch=double(a.SrcDeclAngle(:));
    assert(all(isfinite(delay)&real(delay)>=0) && all(isfinite(amplitude)) && ...
        all(isfinite(launch)),'sonar:InvalidArrivals','ARR 振幅、时延或出射角无效。');
    delay=delay(valid);
    launch=launch(valid);
    t=real(delay);
    % Bellhop 使用 exp(-i*omega*delay)，每条路径以自己的虚时延恢复水体吸收。
    g=abs(amplitude(valid)).^2.*exp(2*omega*imag(delay));
end
