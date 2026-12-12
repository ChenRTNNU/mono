function check_local
s=mono_reverb_map_environment('defaults','gebco');
[c,e]=mono_reverb_map_environment('prepare',s,[]);
fprintf('depth=%.4f profileEnd=%.4f\n',e.source_depth_m,c.ssp_m_mps(end,1));
h=load(e.bottom.source_file,'sediment');
p=h.sediment(e.bottom.polygon_index); x=double(p.x); y=double(p.y); b=double(p.box);
dx=x-min(x(isfinite(x)))+b(1,1);dy=y-min(y(isfinite(y)))+b(1,2);
fprintf('sediment x class %s count %d spans x=%.10g y=%.10g box x=%.10g y=%.10g inside=%d\n',class(p.x),numel(x),max(x)-min(x),max(y)-min(y),b(2,1)-b(1,1),b(2,2)-b(1,2),inpolygon(s.longitude,s.latitude,dx,dy));
for k=find(strcmp(e.radial_status,'blocked_by_land'))
    z=c.terrain_km_m{k}; shore=interp1(z(end-1:end,2),z(end-1:end,1),0);
    cutoff=interp1(z(end-1:end,2),z(end-1:end,1),min(1e-6,z(end-1,2)/2));
    fprintf('az=%d coast=%.9f km residual=%.8g m maxDepth=%.7g m limit=%.7f s\n',c.azimuth_deg(k),shore,(shore-cutoff)*1000,max(z(:,2)),2000*cutoff/max(c.ssp_m_mps(:,2)));
end
s.bearing_count=1; s.maximum_range_km=.04; s.duration_s=.04; s.display_window_s=.02;
s.options.PulseDurationS=.04; s.options.ReverberationTimeStepS=.002;
s.options.ReverberationKeepIntermediateRays=false; s.options.ReverberationDiscardParsedRays=true;
assert(strcmp(s.options.BoundaryUnresolvedAction,'error'));
c=mono_reverb_map_environment('prepare',s,e);
out=fun_computation_RL_Main(c,tempname(pwd));
disp(mono_reverb_map_quality(out).label);
[bt,wt,cl]=measure_gebco_map_power(out); disp(bt); disp(wt);disp(cl);
save(fullfile(pwd,'local_short.mat'),'out');
end
