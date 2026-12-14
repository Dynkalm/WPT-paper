function cfg = physical_config
% Shared model. Units are SI unless a field name or comment says otherwise.
cfg.root = fileparts(mfilename('fullpath'));
cfg.base = fullfile(cfg.root,'..','..','baseline');
cfg.Rs = 50; cfg.VT = .02586; cfg.eta = 1.05;
cfg.RL = 1600; cfg.Is = 5e-6;
cfg.df = 625000; cfg.k = (1457:1472)';
cfg.alpha = sqrt(2*cfg.Rs)/(cfg.eta*cfg.VT);
cfg.M = 2048; cfg.Q = 400000;
cfg.levels = [-20 -15 -10 -5 -3 0];
cfg.mW = [5 20 80 200];
cfg.pgTol = 1e-6; cfg.feasTol = 1e-8; cfg.gapTol = 1e-6;
cfg.clusterL = 1e-4; cfg.clusterU = 1e-2; cfg.support = 1e-6;
cfg.seed = 413; cfg.maxIter = 1500;
cfg.solvers = ["SCP","PGA","SQP"];
end
