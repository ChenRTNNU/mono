function check_area
for n=[2 4 24]
    p=mono_reverb_map_environment('defaults','flat');
    p.bearing_count=n; p.maximum_range_km=.15; p.range_step_km=.005;
    p.duration_s=.2; p.display_window_s=.1;
    p.options.ReverberationAdaptiveRangeGrid=false;
    p.options.PulseDurationS=.2; p.options.ReverberationTimeStepS=.05;
    c=mono_reverb_map_environment('prepare',p,[]);
    a=fun_computation_RL_Main(c,tempname(pwd));
    for side={'bottom','surface'}
        area=cellfun(@(z)sum(z.([side{1} '_cell_area_m2'])),a.radials);
        energy=cellfun(@(z)sum(z.([side{1} '_cell_power']),'all'),a.radials);
        fprintf('N=%d %s area=%.10g ratio=%.8f sector_weight=%.9g bias_if_used_for_density=%.9g dB powerSum=%.9g\n',n,side{1},sum(area),sum(area)/(pi*150^2),a.sector_weight,10*log10(a.sector_weight),sum(energy));
    end
end
end
