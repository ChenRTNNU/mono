function check_coastal_states
here=fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(fileparts(here)),'Mono_Rev_code_physical'),'-begin');
out=tempname(here); mkdir(out); diary(fullfile(out,'coastal_states.log'));
c=reverberation_param(); c.duration_s=.05; c.maximum_range_km=1; c.source_depth_m=20;
c.options.PulseDurationS=.04; c.options.ReverberationBottomRoughness=0;
c.options.ReverberationBottomMuDb=-Inf; c.options.WaterAbsorptionModel='none';
c.options.ReverberationDiscardParsedRays=true;
run=@(cfg)fun_computation_RL_Main(cfg,tempname(out));
c.terrain_km_m=[0 100;1 -100]; a=run(c);
assert(abs(a.radial_extent_km-.5)<1e-7 && a.domain_complete);
c.terrain_km_m=[0 100;.5 0]; b=run(c);
assert(abs(a.surface_relative_db(end)-b.surface_relative_db(end))<1e-8);
% An exceptionally shallow last wet vertex must not create repeated ranges.
c.terrain_km_m=[0 100;.5 5e-7;.500001 -1]; a=run(c);
assert(a.radial_extent_km>=.5 && a.domain_complete);
% An unknown interval cannot be bridged to a later wet/land node.
c.terrain_km_m=[0 100;.01 99;.02 NaN;1 -100]; a=run(c);
assert(a.radial_extent_km==.01 && ~a.domain_complete && ~all(a.time_domain_complete));
assert(strcmp(a.domain_status_by_bearing{1},'missing_outer_bathymetry'));
fprintf('PASS negative/zero shore, tiny wet vertex, missing gap\nOutput %s\n',out);
diary off
end
