function [jobs,plan] = run_physical_study(destination)
% Configure the follow-up campaign. This enumerates work, never launches it.
% The original generator, starts, pairing and unresolved inputs are in MIGRATION.md.
cfg = physical_config;
families = ["multistart","adversarial","workbook","workbook","MRTreference"];
counts = [36 20 36 36 20]; starts = [20 167 23 23 1];
parts = cell(5,1);
for k = 1:5
    mode = "controlled"; levels = cfg.levels;
    if k==4, mode = "fixed"; levels = cfg.mW; end
    [channel,slot,method,lev] = ndgrid(1:counts(k),1:starts(k),1:3,levels);
    n = numel(channel);
    parts{k} = table(repmat(families(k),n,1),repmat(mode,n,1),channel(:), ...
        slot(:),reshape(cfg.solvers(method(:)),[],1),lev(:), ...
        'VariableNames',{'family','mode','channel','slot','solver','level'});
end
jobs = vertcat(parts{:}); jobs.job = (1:height(jobs))';
plan = struct('controlledPrimary',sum(cellfun(@height,parts(1:3))), ...
    'fixedPrimary',height(parts{4}),'references',height(parts{5}), ...
    'historicalDestinations',86*2,'historicalQ',2000,'historicalPT',1, ...
    'correctionShapesPerRecipe',500,'correctionSeed',1,'multistartSeed',1, ...
    'adversarialSeed',42,'levels_dBm',cfg.levels,'common_mW',cfg.mW, ...
    'pgTol',cfg.pgTol,'feasTol',cfg.feasTol,'quality',cfg.gapTol);
assert(plan.controlledPrimary==87984 && height(jobs)==98280);
if nargin>0
    if ~isfolder(destination), mkdir(destination); end
    writetable(jobs,fullfile(destination,'campaign.csv'));
    writetable(struct2table(plan,'AsArray',true),fullfile(destination,'plan.csv'));
end
end
