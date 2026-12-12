function run_audit
% Runs with the same top-level App and propagation paths in an isolated folder.
here=fileparts(mfilename('fullpath')); base=fileparts(fileparts(here));
old=pwd; oldpath=path; cleanup=onCleanup(@()restore(old,oldpath));
restoredefaultpath;
addpath(here,base,fullfile(base,'validation'),fullfile(base,'Mono_Rev_code_physical'),'-begin');
outdir=tempname(here); mkdir(outdir); cd(outdir);
fprintf('Audit output: %s\n',outdir);
for f=dir(fullfile(here,'check_*.m'))'
    issues=checkcode(fullfile(here,f.name),'-id');
    fprintf('%s %d issues\n',f.name,numel(issues));
end
for k={'onset','integral','area','geography','overlay','local'}
    name=k{1};
    diary(fullfile(outdir,[name '.log']));
    done=onCleanup(@()diary('off'));
    feval(['check_' name]);
    clear done
end
a=load('local_short.mat','out');
q=a.out.radials{1}.path_quality;
disp(q.transmit.domain_truncation); disp(q.transmit.weak_ray_truncation);
disp(a.out.spatial_convergence);
fprintf('Audit checks finished. Inspect logs for observed discrepancies.\n');
end
function restore(d,p)
cd(d); path(p);
end
