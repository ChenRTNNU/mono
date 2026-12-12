function check_default_short
here=fileparts(mfilename('fullpath'));
src=fullfile(fileparts(fileparts(here)),'Mono_Rev_code_physical');
addpath(src,'-begin');
assert(strcmpi(which('fun_computation_RL_Main'),fullfile(src,'fun_computation_RL_Main.m')));
out=tempname(here); mkdir(out);
cfg=reverberation_param();
cfg.duration_s=1; cfg.maximum_range_km=.75;
cfg.map_window_s=.1;
cfg.azimuth_deg=0;
fprintf('Source %s\nOutput %s\n',src,out);
a=fun_computation_RL_Main(cfg,fullfile(out,'adaptive'));
disp(a.spatial_convergence);
fprintf('pass=%d n=%d complete=%d\n',a.boundary_sampling_passed,numel(a.radials{1}.range_km),a.domain_complete);
for side={'surface','bottom'}
    k=side{1};
    mapped=sum(a.radials{1}.([k '_cell_power']),1);
    curve=mean(reshape(10.^(a.([k '_relative_db'])/10),10,[]),1);
    fprintf('MAP %s rel_max=%.4g\n',k,max(abs(mapped-curve))/max(curve));
end
cfg.options.ReverberationAdaptiveRangeGrid=false;
cfg.range_step_km=.0005;
b=fun_computation_RL_Main(cfg,fullfile(out,'half_meter'));
cfg.range_step_km=.00025;
c=fun_computation_RL_Main(cfg,fullfile(out,'quarter_meter'));
for side={'surface','bottom','total'}
    k=side{1}; f=[k '_relative_db']; g=[k '_target_gate_relative_power'];
    ok=isfinite(c.(f));
    dz=abs(a.(f)-c.(f)); dz(~ok)=0;
    [worst,j]=max(dz);
    fprintf('DEFAULT %s max_abs=%.7g dB at %.3f s adaptive=%.6f fine=%.6f half_quarter_max=%.7g dB gate_max=%.7g dB\n',...
        k,worst,c.time_s(j),a.(f)(j),c.(f)(j),max(abs(b.(f)(ok)-c.(f)(ok))),max(abs(10*log10(a.(g)./c.(g)))));
end
save(fullfile(out,'default_short.mat'),'a','b','c');
end
