function validate_four_fixes(out)
% New regression evidence; no original audit script is modified.
    here=fileparts(mfilename('fullpath')); root=fileparts(fileparts(here));
    previous=path; cleanup=onCleanup(@()path(previous));
    restoredefaultpath; addpath(root,fullfile(root,'Mono_Rev_code_physical'),here);
    assert(~isfolder(out),'Use a new output folder.'); mkdir(out);
    diary(fullfile(out,'regression.log')); diary_cleanup=onCleanup(@()diary('off'));
    test_onset(out);
    test_geography(out);
    test_overlay(out);
    test_area_and_replay(out,root);
    fprintf('ALL FOUR FIX REGRESSIONS PASSED\n');
end

function test_onset(out)
    for roughness=[0 .2]
        s=mono_reverb_map_environment('defaults','flat');
        s.bearing_count=1; s.maximum_range_km=.075; s.range_step_km=.075;
        s.duration_s=.1; s.display_window_s=.1;
        s.options.WaterAbsorptionModel='none'; s.options.PulseDurationS=.1;
        s.options.ReverberationBottomRoughness=roughness;
        h=74.98; dt=.0001;
        if roughness>0, h=74.998; dt=.00001; end
        s.tx_depth_m=180-h; s.rx_depth_m=s.tx_depth_m;
        s.options.ReverberationTimeStepS=dt;
        cfg=mono_reverb_map_environment('prepare',s,[]);
        a=fun_computation_RL_Main(cfg,tempname(out));
        cfg.range_step_km=.00005; cfg.options.ReverberationAdaptiveRangeGrid=false;
        b=fun_computation_RL_Main(cfg,tempname(out));
        err=a.bottom_relative_db(end)-b.bottom_relative_db(end);
        assert(isfinite(a.bottom_relative_db(end)) && abs(err)<.1 && a.spatial_convergence.converged);
        if roughness==0
            cap=sqrt(75^2-h^2); mu=10^(-2.7);
            exact=integral(@(r)2*pi*mu*h^2*r./(h^2+r.^2).^3.*(.1-2*hypot(r,h)/1500)/dt,0,cap,'AbsTol',1e-24);
            assert(abs(a.bottom_relative_db(end)-10*log10(exact))<.1);
        end
        fprintf('PASS onset roughness=%g auto=%.9f fine=%.9f difference=%.7g dB\n',roughness,a.bottom_relative_db(end),b.bottom_relative_db(end),err);
    end
    for h=[75.001 75]
        s.tx_depth_m=180-h; s.rx_depth_m=s.tx_depth_m;
        cfg=mono_reverb_map_environment('prepare',s,[]);
        a=fun_computation_RL_Main(cfg,tempname(out));
        assert(all(a.total_relative_db==-Inf) && a.spatial_convergence.converged);
    end
    s.options.ReverberationSurfaceMuDb=-Inf; s.options.ReverberationBottomMuDb=-Inf;
    s.options.ReverberationBottomRoughness=0; s.tx_depth_m=150; s.rx_depth_m=150;
    cfg=mono_reverb_map_environment('prepare',s,[]);
    a=fun_computation_RL_Main(cfg,tempname(out));
    assert(all(a.total_relative_db==-Inf) && a.spatial_convergence.converged);
    % Two unequal direct legs have the same narrowly supported edge.
    s.options.ReverberationBottomMuDb=-27; s.tx_depth_m=110; s.rx_depth_m=100.04;
    cfg=mono_reverb_map_environment('prepare',s,[]);
    a=fun_computation_RL_Main(cfg,tempname(out));
    cfg.range_step_km=.00005; cfg.options.ReverberationAdaptiveRangeGrid=false;
    b=fun_computation_RL_Main(cfg,tempname(out));
    assert(abs(a.bottom_relative_db(end)-b.bottom_relative_db(end))<.1);
    fprintf('PASS before/onset true zero, disabled scatter true zero, unequal-depth onset\n');
    opt=cfg.options; opt.ReverberationAdaptiveRangeGrid=true;
    opt.ReverberationRangeStepKm=.075; opt.ReverberationMaxSpatialRefinements=2;
    opt.ReverberationTimeStepS=.001;
    opt.ReverberationSurfaceMuDb=-Inf;
    for T=[.1 .107]
        t=.001:.001:T;
        [r,passed]=mono_reverberation_test_api('spatial_scan',tempname(out), ...
            [0 180;.075 181],.075,[0 181;1500 1500],181, ...
            struct('depth_m',100,'receive_depth_m',100),opt,[],[],0,t,[],1500,-Inf,@empty_radial);
        assert(passed==(T==.1));
        assert(r.spatial_convergence.empty_support_unverified(2)==(T==.107));
    end
    fprintf('PASS variable-bottom empty quadratures distinguish impossible/possible support\n');
    opt.ReverberationTimeStepS=1e-5;
    [r,passed]=mono_reverberation_test_api('spatial_scan',tempname(out), ...
        [0 180;.075 181],.075,[0 181;1500 1500],181, ...
        struct('depth_m',100,'receive_depth_m',100),opt,[],[],0,.001:.001:.1,[],1500,-Inf,@empty_radial);
    assert(~passed && ~r.spatial_convergence.checked && r.spatial_convergence.resolution_budget_limited);
    fprintf('PASS independent fine-grid budget retains unchecked/failed status\n');
end

function r=empty_radial(~,~,ranges,~,~,~,opt,~,~,~,t)
    r=struct('range_km',ranges,'range_edges_km',opt.ReverberationRangeEdgesKm, ...
        'surface_relative_db',-Inf(size(t)),'bottom_relative_db',-Inf(size(t)), ...
        'ray_files',{{}},'path_quality',struct('method','mock_variable_geometry'));
end

function test_geography(out)
    d=rad2deg(1/6371.0088);
    uniform=fullfile(out,'uniform.csv'); writematrix([0 1500;300 1500],uniform);
    for scenario=1:9
        phases=[-.4 -.35 -.61]; peaks=[-1 -10 -100];
        phase=phases(1+mod(scenario-1,3)); peak=peaks(ceil(scenario/3));
        if (1+phase)-abs(peak)/(100+abs(peak))<=0, phase=phase+1; end
        file=fullfile(out,sprintf('ridge_%d.nc',scenario));
        x=(-4:4)'; y=x+phase; z=100*ones(9); z(:,6)=peak;
        make_bathy(file,x*d,y*d,z);
        s=geo_settings(file,uniform,d); expected=(1+phase)-abs(peak)/(100+abs(peak));
        assert(mono_reverb_map_environment('depth',s)>0,'Synthetic source must remain wet.');
        for step=[.4 .05 .31]
            s.range_step_km=step;
            [tr,~,status]=mono_reverb_map_environment('terrain',s,0,2);
            assert(strcmp(status{1},'blocked_by_land'));
            assert(abs(tr{1}(end,1)-expected)<1e-7 && tr{1}(end,2)==0);
        end
    end
    % Along the diagonal z=100-600u+600u^2, both grid endpoints are wet.
    file=fullfile(out,'saddle.nc'); z=100*ones(5); z(3:4,3:4)=[100 -200;-200 100];
    make_bathy(file,(-2:2)'*d,(-2:2)'*d,z);
    s=geo_settings(file,uniform,d);
    for step=[1 .1 .031]
        s.range_step_km=step;
        [tr,~,status]=mono_reverb_map_environment('terrain',s,45,1.4);
        target=sqrt(2)*(3-sqrt(3))/6;
        assert(strcmp(status{1},'blocked_by_land') && abs(tr{1}(end,1)-target)<1e-7);
    end
    % A grid corner crossing and an unknown outer cell must not be bridged.
    file=fullfile(out,'missing.nc'); z=100*ones(7); z(:,6)=NaN;
    make_bathy(file,(-3:3)'*d,(-3:3)'*d,z); s=geo_settings(file,uniform,d);
    [tr,extent,status]=mono_reverb_map_environment('terrain',s,0,2.5);
    assert(strcmp(status{1},'missing_outer_bathymetry') && isnan(tr{1}(end,2)) && extent<2);
    % An immediately unknown interpolation cell is a zero-extent gap.
    z=100*ones(7); z(:,5)=NaN; file=fullfile(out,'source_adjacent_missing.nc');
    make_bathy(file,(-3:3)'*d,(-3:3)'*d,z); s=geo_settings(file,uniform,d);
    [tr,extent,status]=mono_reverb_map_environment('terrain',s,0,2.5);
    assert(strcmp(status{1},'missing_outer_bathymetry') && extent==0 && isnan(tr{1}(end,2)));
    s=mono_reverb_map_environment('defaults','gebco');
    radii=[];
    for step=[.1 .005]
        s.range_step_km=step;
        [tr,~,status]=mono_reverb_map_environment('terrain',s,233.4375,24.38692);
        assert(strcmp(status{1},'blocked_by_land'));
        radii(end+1)=tr{1}(end,1); %#ok<AGROW>
    end
    assert(max(radii)-min(radii)<1e-7 && all(radii>12.59 & radii<12.61));
    fprintf('PASS ridge phases/steps, saddle interior, NaN gap, actual 233.4375 coast %.10f km\n',radii(1));
end

function test_overlay(out)
    s=mono_reverb_map_environment('defaults','gebco'); b=mono_reverb_map_environment('map',s);
    z=b.depth; a=z(1:end-1,1:end-1); u=z(2:end,1:end-1); v=z(1:end-1,2:end); w=z(2:end,2:end);
    bilin=(a+u+v+w)/4; tri=(a+w)/2;
    lon=(b.lon(1:end-1)+b.lon(2:end))/2; lat=(b.lat(1:end-1)+b.lat(2:end))/2;
    inside=lon>=s.bounds_deg(1)&lon<=s.bounds_deg(2)&lat.'>=s.bounds_deg(3)&lat.'<=s.bounds_deg(4);
    [i,j]=find(inside & bilin.*tri<0); assert(numel(i)==55);
    fig=figure('Visible','off'); cleanup=onCleanup(@()close(fig)); ax=axes(fig);
    tic; mono_reverb_map_plot('map',ax,b,s,[],[],'total',[]); first=toc;
    assert_overlay(ax,s,b,lon(i),lat(j));
    tic; mono_reverb_map_plot('map',ax,b,s,[],[],'total',[]); second=toc;
    exportgraphics(fig,fullfile(out,'default_bilinear_overlay.png'));
    % Dense off-boundary points check both branches of a bilinear saddle.
    s.longitude=.5; s.latitude=.5; s.bounds_deg=[0 1 0 1];
    for z={[-1 3;2 -2],[100 -200;-200 100],[1 1;1 NaN]}
        b=struct('lon',[0;1],'lat',[0;1],'depth',z{1});
        mono_reverb_map_plot('map',ax,b,s,[],[],'total',[]);
        [x,y]=meshgrid(linspace(.013,.987,37));
        dep=interp2(b.lon,b.lat,b.depth.',x,y);
        keep=~isfinite(dep) | abs(dep)>1e-3;
        assert_overlay(ax,s,b,x(keep),y(keep));
    end
    fprintf('PASS actual 55 centers and synthetic saddle/NaN patches; plot cold %.3f s cached %.3f s\n',first,second);
end

function assert_overlay(ax,s,b,x,y)
    x=x(:); y=y(:); covered=false(size(x));
    patches=findall(ax,'Type','patch','Tag','terrain_overlay');
    for k=1:numel(patches)
        vertices=patches(k).Vertices; faces=patches(k).Faces;
        for j=1:size(faces,1)
            p=vertices(faces(j,isfinite(faces(j,:))),:);
            use=x>=min(p(:,1)) & x<=max(p(:,1)) & y>=min(p(:,2)) & y<=max(p(:,2));
            covered(use)=covered(use) | inpolygon(x(use),y(use),p(:,1),p(:,2));
        end
    end
    for k=1:numel(x)
        q=mono_reverb_map_plot('lookup',[],s,[],y(k),x(k),b);
        assert(covered(k)==any(strcmp(q.status,{'land','missing'})));
    end
end

function test_area_and_replay(out,root)
    s=mono_reverb_map_environment('defaults','flat');
    s.maximum_range_km=.15; s.range_step_km=.005; s.duration_s=.2; s.display_window_s=.1;
    s.options.ReverberationAdaptiveRangeGrid=false;
    s.options.PulseDurationS=.2; s.options.ReverberationTimeStepS=.05;
    powers=[];
    for n=[2 4 24]
        s.bearing_count=n; cfg=mono_reverb_map_environment('prepare',s,[]);
        a=fun_computation_RL_Main(cfg,tempname(out));
        for component={'surface','bottom'}
            name=component{1}; area=cellfun(@(r)sum(r.([name '_cell_area_m2'])),a.radials);
            full=cellfun(@(r)sum(r.(['full_ring_' name '_cell_area_m2'])),a.radials);
            assert(abs(sum(area)/(pi*150^2)-1)<1e-12 && abs(sum(full)/(n*pi*150^2)-1)<1e-12);
        end
        powers(end+1)=sum(cellfun(@(r)sum(r.bottom_cell_power,'all'),a.radials)); %#ok<AGROW>
        assert(isequaln(a,reverberation_map_areas(reverberation_map_areas(a))));
        if n==2
            cfg=rmfield(cfg,'map_window_s'); raw=fun_computation_RL_Main(cfg,tempname(out));
            assert(abs(sum(cellfun(@(r)sum(r.bottom_cell_area_m2),raw.radials))/(pi*150^2)-1)<1e-12);
        end
    end
    assert(max(powers)/min(powers)-1<1e-12);
    legacy=a;
    for k=1:numel(legacy.radials)
        r=legacy.radials{k};
        for comp={'surface','bottom'}
            name=comp{1}; r.([name '_cell_area_m2'])=r.(['full_ring_' name '_cell_area_m2']);
            r=rmfield(r,{['full_ring_' name '_cell_area_m2'],[name '_sector_cell_area_m2']});
        end
        r=rmfield(r,{'cell_area_reference','cell_area_units','cell_sector_weight','cell_power_reference'});
        legacy.radials{k}=r;
    end
    upgraded=reverberation_map_areas(legacy); assert(isequaln(upgraded,a));
    % Use the actual App MAT reader, with only the root on the MATLAB path.
    app=mono_reverb_map_app(s,'off'); cleanup=onCleanup(@()delete(app));
    snapshot=struct('version',1,'settings',s,'environment',[],'result',legacy, ...
        'bathy',mono_reverb_map_environment('map',s),'scales',mono_reverb_map_plot('scales',a), ...
        'window_indices',[1 2],'layer','total','theme','light','readout',[], 'viewport',s.bounds_deg);
    save(fullfile(out,'legacy.mat'),'snapshot');
    oldpath=path; restore=onCleanup(@()path(oldpath)); restoredefaultpath; addpath(root);
    app.openResult(fullfile(out,'legacy.mat')); assert(isequaln(app.Result,a));
    assert(isempty(which('reverberation_map_areas')));
    app.saveResult(fullfile(out,'upgraded.mat')); app.openResult(fullfile(out,'upgraded.mat'));
    assert(isequaln(app.Result,a));
    snapshot.result=rmfield(legacy,'sector_weight'); save(fullfile(out,'old_no_weight.mat'),'snapshot');
    app.openResult(fullfile(out,'old_no_weight.mat'));
    assert(~isfield(app.Result,'sector_weight'));
    snapshot.result=legacy;
    snapshot.result=rmfield(snapshot.result,{'cell_area_schema_version','cell_area_reference','cell_area_units'});
    for k=1:numel(snapshot.result.radials)
        snapshot.result.radials{k}=rmfield(snapshot.result.radials{k},{'surface_cell_area_m2','bottom_cell_area_m2'});
    end
    save(fullfile(out,'old_no_area.mat'),'snapshot');
    app.openResult(fullfile(out,'old_no_area.mat'));
    assert(~isfield(app.Result.radials{1},'surface_cell_area_m2') && ~isfield(app.Result,'cell_area_schema_version'));
    fprintf('PASS sector/full-ring area N=2/4/24, power invariant, no-map aggregate, legacy MAT upgrade/reopen/root-only path\n');
end

function make_bathy(file,x,y,z)
    nccreate(file,'lon','Dimensions',{'lon',numel(x)}); nccreate(file,'lat','Dimensions',{'lat',numel(y)});
    nccreate(file,'elevation','Dimensions',{'lon',numel(x),'lat',numel(y)});
    ncwrite(file,'lon',x); ncwrite(file,'lat',y); ncwrite(file,'elevation',-z);
end
function s=geo_settings(file,uniform,d)
    s=mono_reverb_map_environment('defaults','gebco');
    s.latitude=0; s.longitude=0; s.bounds_deg=[-2 2 -2 2]*d;
    s.gebco_file=file; s.ssp_file=uniform; s.bottom_override=[1600 1.6 1.6];
    s.bearing_count=1; s.maximum_range_km=2; s.duration_s=2; s.range_step_km=.4;
end
