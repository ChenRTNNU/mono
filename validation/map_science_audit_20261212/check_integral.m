function check_integral
% Image enumeration by explicit reflection sequences. Coordinates in metres.
p=mono_reverb_map_environment('defaults','flat');
p.bearing_count=1; p.maximum_range_km=.3; p.range_step_km=.1;
p.duration_s=.4; p.display_window_s=.06;
p.tx_depth_m=60; p.rx_depth_m=100;
p.options.PulseDurationS=.1; p.options.ReverberationTimeStepS=.01;
p.options.WaterAbsorptionModel='none'; p.options.ReverberationBottomRoughness=0;
p.options.BottomSoundSpeedMps=1500; p.options.BottomDensityGcm3=2;
p.options.BottomAttenuationDbPerWavelength=0;
p.options.ReverberationTargetGateTimesS=[0 .0313 .0845 .17 .23 .3];
c=mono_reverb_map_environment('prepare',p,[]);
a=fun_computation_RL_Main(c,tempname(pwd));
fprintf('adaptive converged=%d n=%d\n',a.spatial_convergence.converged,numel(a.radials{1}.range_km));
c.range_step_km=.00025; c.options.ReverberationAdaptiveRangeGrid=false;
b=fun_computation_RL_Main(c,tempname(pwd));
g=a.target_gate_start_s(:)';
e=a.map_time_edges_s(:)';
right=[a.time_s(:)' g+.1 e(2:end)]; left=[a.time_s(:)'-.01 g e(1:end-1)];
ref=zeros(2,numel(left));
% Before 0.4 s the total path length cannot exceed 600 m. The first
% surface/bottom encounter, then successive alternating reflections.
dr=.01; r=(dr/2:dr:300)';
for side=1:2
    if side==1
        tx=[60 300 420]; rx=[100 260 460]; nb=[0 1 1]; mu=1e-4; m=2;
    else
        tx=[120 240 480]; rx=[80 280 440]; nb=[0 0 1]; mu=10^(-2.7); m=1;
    end
    for i=1:3
        for j=1:3
            if tx(i)+rx(j)>=600, continue; end
            L=hypot(r,tx(i)); M=hypot(r,rx(j)); tau=(L+M)/1500;
            q=2*pi*r*dr.*(1/9)^(nb(i)+nb(j)).*mu.*(tx(i)*rx(j)./(L.*M)).^m./(L.*M).^2;
            for t=1:numel(left)
                overlap=max(0,min(tau+.1,right(t))-max(tau,left(t)));
                ref(side,t)=ref(side,t)+sum(q.*overlap)/(right(t)-left(t));
            end
        end
    end
end
for item={a,b}
    out=item{1}; radial=out.radials{1};
    v=[10.^([out.surface_relative_db;out.bottom_relative_db]/10), ...
        [out.surface_target_gate_relative_power;out.bottom_target_gate_relative_power], ...
        [sum(radial.surface_cell_power,1);sum(radial.bottom_cell_power,1)]];
    for idx={1:40,41:46,47:size(v,2)}
        h=idx{1}; f=ref(:,h); y=v(:,h);
        k=f>1e-13*max(f(:));
        fprintf('n=%d firstIndex=%d error=%.9g dB zero mismatches=%d relPeak=%.8g\n',numel(radial.range_km),h(1),max(abs(10*log10(y(k)./f(k)))),nnz(xor(y>1e-13*max(f(:)),k)),max(abs(y(:)-f(:)))/max(f(:)));
    end
end
c.source_depth_m=100; c.receiver_depth_m=60;
swap=fun_computation_RL_Main(c,tempname(pwd));
fprintf('reciprocity rel peak=%.10g\n',max(abs(swap.total_target_gate_relative_power-b.total_target_gate_relative_power))/max(b.total_target_gate_relative_power));
c.azimuth_deg=[0 180]; c.range_step_km=.002;
d=fun_computation_RL_Main(c,tempname(pwd));
c.azimuth_deg=0:90:270;
f=fun_computation_RL_Main(c,tempname(pwd));
v=d.radials{1}.bottom_cell_power; w=f.radials{1}.bottom_cell_power;
fprintf('N2 to N4 cell dB=%.10f gate rel peak=%.10g\n',10*log10(max(w(:))/max(v(:))),max(abs(d.total_target_gate_relative_power-f.total_target_gate_relative_power))/max(d.total_target_gate_relative_power));
end
