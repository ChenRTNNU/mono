function check_states
here=fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(fileparts(here)),'Mono_Rev_code_physical'),'-begin');
out=tempname(here); mkdir(out); diary(fullfile(out,'states.log'));
c=reverberation_param(); c.duration_s=.2; c.maximum_range_km=.15;
c.options.PulseDurationS=.2; c.options.ReverberationTimeStepS=.05;
c.options.WaterAbsorptionModel='none';
run=@(cfg)fun_computation_RL_Main(cfg,tempname(out));
% Explicit opt-out preserves path sampling semantics without claiming convergence.
c.options.ReverberationAdaptiveRangeGrid=false;
a=run(c); assert(~a.spatial_convergence.checked && ~a.spatial_convergence.converged);
assert(isnan(a.spatial_convergence.max_gate_error_db) && a.boundary_sampling_passed);
% No continuous wet interval: no vacuous success, even with opt-out.
c.terrain_km_m=[0 180;.15 NaN];
a=run(c); assert(~a.boundary_sampling_passed && ~a.domain_complete);
assert(~a.spatial_convergence.checked && ~a.spatial_convergence.converged);
assert(~any(a.time_domain_complete));
% Tiny s exceeds the angle-resolution budget: no false common-zero pass.
c.terrain_km_m=[0 180;.15 180]; c.options.ReverberationAdaptiveRangeGrid=true;
c.options.ReverberationBottomRoughness=1e-7;
a=run(c); assert(a.radials{1}.spatial_grid_info.budget_limited);
assert(~a.boundary_sampling_passed && ~a.spatial_convergence.converged);
assert(~a.spatial_convergence.gate_converged && ~a.spatial_convergence.total_time_converged);
% Initial grid can fit the budget but cannot afford even one comparison.
c.options.ReverberationBottomRoughness=.0003;
a=run(c); assert(~a.spatial_convergence.checked && ~a.spatial_convergence.converged);
assert(~a.boundary_sampling_passed && isnan(a.spatial_convergence.max_time_error_db));
% s=0 is an exact opt-out for the rough term; diffuse still runs.
c.options.ReverberationBottomRoughness=0;
a=run(c); assert(a.boundary_sampling_passed);
assert(a.spatial_convergence.gate_converged);
assert(a.radials{1}.spatial_grid_info.roughness==0);
fprintf('PASS fixed/empty/missing/rough-budget/no-comparison/s=0 states\nOutput %s\n',out);
diary off
end
