function check_geography
d=rad2deg(1/6371.0088);
file=[tempname(pwd) '.nc']; x=(-4:4)'; y=x-.4; depths=100*ones(1,9); depths(6)=-10;
nccreate(file,'lon','Dimensions',{'lon',9}); nccreate(file,'lat','Dimensions',{'lat',9});
nccreate(file,'elevation','Dimensions',{'lon',9,'lat',9});
ncwrite(file,'lon',x*d); ncwrite(file,'lat',y*d); ncwrite(file,'elevation',-repmat(depths,9,1));
s=mono_reverb_map_environment('defaults','gebco');
s.latitude=0; s.longitude=0; s.bounds_deg=[-2 2 -2 2]*d;
s.gebco_file=file; s.ssp_file=fullfile(pwd,'uniform.csv'); writematrix([0 1500;300 1500],s.ssp_file);
s.bottom_override=[1600 1.6 1.6]; s.bearing_count=1; s.maximum_range_km=2; s.duration_s=2;
for step=[.4 .05]
    s.range_step_km=step; [c,e]=mono_reverb_map_environment('prepare',s,[]);
    tr=c.terrain_km_m{1};
    fprintf('ridge step %.3f km min_sample %.4f m extent %.10f km status %s\n',step,min(tr(:,2)),edge(tr),e.radial_status{1});
end
s=mono_reverb_map_environment('defaults','gebco');
[c,e]=mono_reverb_map_environment('prepare',s,[]);
disp(e.data_sources); disp(e.bottom); disp(c.ssp_m_mps);
old=cellfun(@edge,c.terrain_km_m);
fprintf('Default status, depth, angular sensitivity, area is horizontal only\n');
for n=[24 48 96 192 384 768]
    s.bearing_count=n; s.range_step_km=.005;
    [cf,ef]=mono_reverb_map_environment('prepare',s,e);
    r=cellfun(@edge,cf.terrain_km_m);
    deep=cellfun(@(p) max(p(:,2)),cf.terrain_km_m);
    fprintf('n=%d water=%d blocked=%d missing=%d area=%.7f km2 half-shifted=%.7f km2 maxDepth=%.3f m beyondSSP=%d\n',n,nnz(strcmp(ef.radial_status,'water')),nnz(strcmp(ef.radial_status,'blocked_by_land')),nnz(strcmp(ef.radial_status,'missing_outer_bathymetry')),pi*mean(r.^2),pi*mean(r(2:2:end).^2),max(deep),nnz(deep>c.ssp_m_mps(end,1)));
    if n==24
        fprintf('original area=%.7f km2 radius=%.7f km\n',pi*mean(old.^2),max(old));
        disp(table(c.azimuth_deg(:),old(:),r(:),e.radial_status(:),ef.radial_status(:),'VariableNames',{'az','original','fine','oldstatus','fineStatus'}));
    end
end
b=mono_reverb_map_environment('map',s);
z=b.depth;
a=z(1:end-1,1:end-1); u=z(2:end,1:end-1); v=z(1:end-1,2:end); w=z(2:end,2:end);
bilin=(a+u+v+w)/4;tri=(a+w)/2;
mix=min(cat(3,a,u,v,w),[],3)<=0 & max(cat(3,a,u,v,w),[],3)>0;
lon=(b.lon(1:end-1)+b.lon(2:end))/2;lat=(b.lat(1:end-1)+b.lat(2:end))/2;
in=lon>=s.bounds_deg(1)&lon<=s.bounds_deg(2)&lat.'>=s.bounds_deg(3)&lat.'<=s.bounds_deg(4);
differs=in & ((bilin<=0)~=(tri<=0));
fprintf('In bounds mixed=%d mismatch=%d strict opposite=%d all=%d\n',nnz(mix & in),nnz(differs),nnz(in & bilin.*tri<0),nnz(in));
[j,k]=find(in & bilin.*tri<0);
if ~isempty(j)
    [~,p]=min((lon(j)-s.longitude).^2+(lat(k)-s.latitude).^2);
    J=j(p); K=k(p);
    fprintf('opposite lon %.10f lat %.10f SW SE NW NE %.3f %.3f %.3f %.3f bilin %.4f tri %.4f\n',lon(J),lat(K),a(J,K),u(J,K),v(J,K),w(J,K),bilin(J,K),tri(J,K));
end
end
function r=edge(p)
    if p(end,2)<=0
        r=interp1(p(end-1:end,2),p(end-1:end,1),0);
    elseif isnan(p(end,2))
        r=p(end-1,1);
    else
        r=p(end,1);
    end
end
