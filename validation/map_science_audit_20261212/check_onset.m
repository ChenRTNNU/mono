function check_onset
% Only direct bottom scatter is kinematically possible in this recording.
for s=[0 .2]
    p=mono_reverb_map_environment('defaults','flat');
    p.bearing_count=1; p.maximum_range_km=.075; p.range_step_km=.075;
    p.duration_s=.1; p.display_window_s=.1;
    h=74.98; dt=.0001;
    if s>0, h=74.998; dt=.00001; end
    p.tx_depth_m=180-h; p.rx_depth_m=p.tx_depth_m;
    p.options.PulseDurationS=.1; p.options.ReverberationTimeStepS=dt;
    p.options.WaterAbsorptionModel='none'; p.options.ReverberationBottomRoughness=s;
    c=mono_reverb_map_environment('prepare',p,[]);
    a=fun_computation_RL_Main(c,tempname(pwd));
    c.range_step_km=.00005; c.options.ReverberationAdaptiveRangeGrid=false;
    b=fun_computation_RL_Main(c,tempname(pwd));
    R=sqrt(75^2-h^2);
    fprintf('s=%g h=%.9f dt=%.9f cap=%.9f m first=%.9f m n=%d checked=%d converged=%d passed=%d complete=%d\n',s,h,dt,R,1000*a.radials{1}.range_km(1),numel(a.radials{1}.range_km),a.spatial_convergence.checked,a.spatial_convergence.converged,a.boundary_sampling_passed,all(a.time_domain_complete));
    fprintf('last dB auto %.10g fine %.10g, gate relative auto %.10g fine %.10g\n',a.bottom_relative_db(end),b.bottom_relative_db(end),a.total_target_gate_relative_power(end),b.total_target_gate_relative_power(end));
    mu=10^(-2.7);
    if s==0
        v=integral(@(r) 2*pi*mu*h^2*r./(h^2+r.^2).^3.*(.1-2*hypot(r,h)/1500)/dt,0,R,'AbsTol',1e-24);
        fprintf('exact direct integral last %.10f dB gate %.10g relative\n',10*log10(v),v*dt/.1);
        assert(abs(10*log10(v)-b.bottom_relative_db(end))<.01);
    end
end
end
