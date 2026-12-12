function check_overlay
s=mono_reverb_map_environment('defaults','gebco');
b=mono_reverb_map_environment('map',s);
fig=figure('Visible','off'); cleanup=onCleanup(@()close(fig)); ax=axes(fig);
mono_reverb_map_plot('map',ax,b,s,[],[],'total',[]);
patches=findall(ax,'Type','patch','Tag','terrain_overlay');
z=b.depth;
a=z(1:end-1,1:end-1); u=z(2:end,1:end-1); v=z(1:end-1,2:end); w=z(2:end,2:end);
bilin=(a+u+v+w)/4;tri=(a+w)/2;
lon=(b.lon(1:end-1)+b.lon(2:end))/2;lat=(b.lat(1:end-1)+b.lat(2:end))/2;
in=lon>=s.bounds_deg(1)&lon<=s.bounds_deg(2)&lat.'>=s.bounds_deg(3)&lat.'<=s.bounds_deg(4);
[i,j]=find(in & bilin.*tri<0);
x=lon(i); y=lat(j); land=false(size(x)); covered=land;
for n=1:numel(i)
    q=mono_reverb_map_plot('lookup',[],s,[],y(n),x(n),b);
    land(n)=strcmp(q.status,'land');
end
for k=1:numel(patches)
    p=patches(k).Vertices; faces=patches(k).Faces;
    for l=1:size(faces,1)
        c=p(faces(l,isfinite(faces(l,:))),:);
        keep=x>=min(c(:,1)) & x<=max(c(:,1)) & y>=min(c(:,2)) & y<=max(c(:,2));
        if any(keep), covered(keep)=covered(keep) | inpolygon(x(keep),y(keep),c(:,1),c(:,2)); end
    end
end
fprintf('centers tested %d overlay dry lookup wet %d overlay wet lookup dry %d\n',numel(i),nnz(covered&~land),nnz(land&~covered));
for m={covered&~land,land&~covered}
    dist=hypot((x-s.longitude)*cosd(s.latitude),y-s.latitude); dist(~m{1})=Inf;
    [~,n]=min(dist);
    fprintf('lon %.10f lat %.10f lookup %.4f tri %.4f covered %d lookupLand %d\n',x(n),y(n),bilin(i(n),j(n)),tri(i(n),j(n)),covered(n),land(n));
end
for n=[96 768 1536]
    s.bearing_count=n; s.range_step_km=.1;
    [c,e]=mono_reverb_map_environment('prepare',s,[]);
    s.range_step_km=.005;
    [f,g]=mono_reverb_map_environment('prepare',s,e);
    dr=e.radial_extent_km-g.radial_extent_km;
    fprintf('n=%d status mismatches=%d jumps>1km=%d largestDelta=%.6f\n',n,nnz(~strcmp(e.radial_status,g.radial_status)),nnz(abs(dr)>1),max(dr));
    if max(dr)>1
        [~,k]=max(dr);
        fprintf('bearing %.10g original %.6f %s fine %.6f %s fineLastDepth %.7g\n',c.azimuth_deg(k),e.radial_extent_km(k),e.radial_status{k},g.radial_extent_km(k),g.radial_status{k},f.terrain_km_m{k}(end,2));
    end
end
end
