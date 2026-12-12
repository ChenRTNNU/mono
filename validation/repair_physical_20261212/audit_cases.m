function audit_cases(run_ray)
% Run from the audit directory. Each run uses a fresh subdirectory.
if nargin==0, run_ray=false; end
here=fileparts(mfilename('fullpath'));
src=fullfile(fileparts(fileparts(here)),'Mono_Rev_code_physical');
addpath(src,'-begin');
assert(strcmpi(which('fun_computation_RL_Main'),fullfile(src,'fun_computation_RL_Main.m')));
out=tempname(here); mkdir(out);
fprintf('Source %s\nOutput %s\n',src,out);
run_case=@(cfg)fun_computation_RL_Main(cfg,tempname(out));
if run_ray==1
    cfg=reverberation_param();
    cfg.duration_s=.2; cfg.maximum_range_km=.15;
    cfg.terrain_km_m=[0 180;.15 181.5];
    cfg.options.ReverberationTimeStepS=.001;
    cfg.options.ReverberationDiscardParsedRays=true;
    cfg.options.WaterAbsorptionModel='none';
    cfg.options.ReverberationBottomRoughness=0;
    cfg.options.ReverberationSurfaceMuDb=-Inf;
    a=run_case(cfg);
    disp(a.spatial_convergence);
    assert(isnan(a.spatial_convergence.max_gate_error_db));
    assert(a.boundary_sampling_passed == a.spatial_convergence.converged);
    assert(~a.spatial_convergence.converged || a.spatial_convergence.max_time_error_db<=.25);
    % With a direct bottom hit only, integrate the exact tilted annulus.
    L=@(r)hypot(r,80+.01*r);
    g=@(r)2*pi*10^(-2.7)*80^2*r./(hypot(1,.01)*L(r).^6);
    assert(a.spatial_convergence.converged);
    for j=107:110
        w=@(r)min(1,max(0,j-2*L(r)/1.5));
        exact=integral(@(r)g(r).*w(r),0,30,'AbsTol',1e-20,'RelTol',1e-9);
        assert(abs(a.bottom_relative_db(j)-10*log10(exact))<.03);
        fprintf('SLOPE bin=%d ms actual=%.7f exact=%.7f diff=%.7f dB\n',j,a.bottom_relative_db(j),10*log10(exact),a.bottom_relative_db(j)-10*log10(exact));
    end
    fprintf('SLOPE gates=%d sampling_pass=%d domain_complete=%d\n',numel(a.target_gate_start_s),a.boundary_sampling_passed,a.domain_complete);
    save(fullfile(out,'slope.mat'),'a');
    return
end
if run_ray==0
cfg=reverberation_param();
cfg.duration_s=.05; cfg.maximum_range_km=1; cfg.source_depth_m=20;
cfg.terrain_km_m=[0 100;1 0]; cfg.options.PulseDurationS=.04;
cfg.options.WaterAbsorptionModel='none';
cfg.options.ReverberationBottomRoughness=0;
cfg.options.ReverberationBottomMuDb=-Inf;
a=run_case(cfg);
z=20; L=@(r)hypot(r,z);
exact=integral(@(r)2*pi*1e-4*z^4*r./L(r).^8.*min(1,max(0,5-2*L(r)/15)),0,40,'AbsTol',1e-20,'RelTol',1e-9);
assert(a.radial_extent_km>.999 && ~isempty(a.radials{1}));
assert(all(a.time_domain_complete) && a.domain_complete);
assert(abs(a.surface_relative_db(end)-10*log10(exact))<.03);
fprintf('COAST extent_km=%.4g status=%s domain_complete=%d bins_complete=%d sampling_pass=%d actual=%.6f exact=%.6f dB\n',a.radial_extent_km,a.domain_status_by_bearing{1},a.domain_complete,all(a.time_domain_complete),a.boundary_sampling_passed,a.surface_relative_db(end),10*log10(exact));
coast=cfg;
end
cfg=reverberation_param();
cfg.duration_s=.5; cfg.maximum_range_km=.375;
if run_ray==2
    cfg.duration_s=.2; cfg.maximum_range_km=.15;
    cfg.options.PulseDurationS=.2;
    cfg.options.ReverberationTimeStepS=.05;
end
idx=round(.2/cfg.options.ReverberationTimeStepS);
cfg.options.WaterAbsorptionModel='none';
cfg.options.ReverberationSurfaceMuDb=-Inf;
for s=[.2 .01 .005]
    cfg.options.ReverberationBottomRoughness=s;
    d=run_case(cfg);
    h=80; mu=10^(-2.7); rho=1.6;
    m=1500/(1600*(1+1i*1.6*log(10)/(40*pi)));
    R=abs((rho-m)/(rho+m))^2;
    % r/h=s*x, q=(s*x)^2. Only the direct/direct pair arrives before .24 s.
    W=@(y)min(1,max(0,idx*(1-2*h*hypot(1,y)/300)));
    diffuse=integral(@(y)2*pi*mu/h^2*y./(1+y.^2).^3.*W(y),0,2,'AbsTol',1e-20,'RelTol',1e-10);
    shadow=@(v)1./(1+exp(-v.^2)./(sqrt(pi)*v)-erfc(v));
    rough=R*(1-pi*mu)/(4*h^2)*integral(@(x)x.*exp(-x.^2/2).*W(s*x).*shadow(1./(sqrt(2)*s^2*x)),0,14,'AbsTol',1e-13,'RelTol',1e-10);
    theory=10*log10(diffuse+rough);
    assert(d.boundary_sampling_passed && abs(d.bottom_relative_db(idx)-theory)<.03);
    fprintf('ROUGH s=%g pass=%d gate_err=%.6g time_err=%.6g rmin=%.5g m actual=%.6f exact=%.6f diff=%.6f dB\n',s,d.boundary_sampling_passed,d.spatial_convergence.max_gate_error_db,d.spatial_convergence.max_time_error_db,1000*d.radials{1}.range_km(1),d.bottom_relative_db(idx),theory,d.bottom_relative_db(idx)-theory);
end
cfg.options.ReverberationMaxSpatialRefinements=0;
cfg.range_step_km=.00005;
e=run_case(cfg);
assert(~e.spatial_convergence.checked && ~e.spatial_convergence.converged);
assert(isnan(e.spatial_convergence.max_time_error_db) && e.boundary_sampling_passed);
fprintf('ROUGH fine grid 0.05 m s=%.3g actual=%.6f diff=%.6f dB checked=%d converged=%d pass=%d\n',s,e.bottom_relative_db(idx),e.bottom_relative_db(idx)-theory,e.spatial_convergence.checked,e.spatial_convergence.converged,e.boundary_sampling_passed);
if run_ray==2
    assert(abs(10*log10(d.total_target_gate_relative_power/e.total_target_gate_relative_power))<.03);
    fprintf('GATE coarse vs fine dB=%.6f\n',10*log10(d.total_target_gate_relative_power/e.total_target_gate_relative_power));
    save(fullfile(out,'narrow.mat'),'d','e');
    return
end
save(fullfile(out,'flat.mat'),'a','d','e');
coast.terrain_km_m=[0 100;.05 95;1 0];
coast.options.ReverberationDiscardParsedRays=true;
b=run_case(coast);
assert(abs(a.surface_relative_db(end)-b.surface_relative_db(end))<1e-8);
fprintf('COAST collinear_node extent_km=%.4g actual=%.6f dB\n',b.radial_extent_km,b.surface_relative_db(end));
end
