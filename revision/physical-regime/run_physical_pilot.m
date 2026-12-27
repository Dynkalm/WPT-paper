function run_physical_pilot(out)
% Rebuild the entire pilot. Choose an empty destination to preserve evidence.
cfg = physical_config;
if nargin<1, out = fullfile(cfg.root,'rerun'); end
if ~isfolder(out), mkdir(out); end
assert(isempty(dir(fullfile(out,'*.csv'))),'Choose a fresh output directory.');
addpath(fullfile(cfg.root,'theory'));
C = physical_cases(cfg); writetable(C,fullfile(out,'cases.csv'));
run_theory(C,out);
T = pilot_solvers(C,out,cfg);
W = witness(C,out,cfg);
keys = ["id","run","L","rf_W","pg","bestL","u"+(1:16)];
check_rf(C,[T(:,keys);W(:,keys)],out,cfg);
disp("Run validation/verify.py on this directory, then build_physical_report.");
end
