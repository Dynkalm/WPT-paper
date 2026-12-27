% =========================================================================
% step3_crosssolver_test_corrected.m
%
% PURPOSE:
%   For every feasible (non-degenerate) non-MRT basin found by SQP in the
%   adversarial search, initialize SCP-QCLP and PGA directly from the SQP
%   endpoint and record whether they escape to the MRT basin.
%
%   Also records the absolute objective improvement from the SQP endpoint
%   to the final solution, quantifying how far outside the relevant
%   landscape each SQP basin sits.
%
% APPROACH:
%   1. Load adversarial_new_basins_multisolver.csv and
%      adversarial_raw_runs_multisolver.csv to identify which
%      (channel, init_id) pairs led to each feasible non-MRT SQP basin.
%   2. Replay the exact rng(42) sequence from the adversarial script —
%      lhsdesign first, then gen_adversarial for channels 1..20 in order —
%      to regenerate every S0 matrix with the correct rng state.
%   3. For each target, re-run SQP from the matched starting point to
%      recover the basin endpoint exactly.
%   4. Initialize SCP-QCLP and PGA from that endpoint; run to convergence.
%   5. Report: SQP endpoint obj, post-SCP obj, post-PGA obj, objective
%      improvement, and whether each solver converged to the MRT basin.
%
% CRITICAL RNG NOTE:
%   The adversarial script calls rng(42) once, then lhsdesign(20,16),
%   then gen_adversarial for channels 1..20 in sequence. The rng state for
%   channel k depends on all gen_adversarial calls for channels 1..k-1.
%   This script replays that full sequence so every S0{ch} is identical to
%   what was used in the adversarial run. Do not use per-channel seeds.
%
% INPUTS (must be in working directory):
%   adversarial_new_basins_multisolver.csv
%   adversarial_raw_runs_multisolver.csv
%
% OUTPUT:
%   sqp_basin_crosssolver_test_corrected.csv
%   crosssolver_endpoints_corrected.mat
%
% Corrected PGA is identical to the repaired Step 1 function.
% Q remains 2000 to isolate the PGA repair from integration changes.
% Historical MRT flags measure objective matching only; the added
% pga_stationarity_pass flag separately records first-order accuracy.
% =========================================================================

clear; clc;

fprintf('==========================================================\n');
fprintf('SQP basin cross-solver test\n');
fprintf('Initializing SCP-QCLP and PGA from each SQP endpoint.\n');
fprintf('==========================================================\n\n');

%% ========================= LOAD CSVS =========================
nb  = readtable('adversarial_new_basins_multisolver.csv');
raw = readtable('adversarial_raw_runs_multisolver.csv');

nb.solver          = string(nb.solver);
nb.found_by_family = string(nb.found_by_family);
raw.solver         = string(raw.solver);
raw.family         = string(raw.family);

% Feasible (non-degenerate) SQP non-MRT basins only
nb_sqp = nb(nb.solver == "SQP" & nb.is_degenerate == 0, :);
fprintf('Feasible SQP non-MRT basins to test: %d\n\n', height(nb_sqp));

if height(nb_sqp) == 0
    error('No feasible SQP basins found in CSV. Check file paths.');
end

%% ========================= SYSTEM CONFIG =========================
% Must match adversarial_basin_search_multisolver.m exactly.
cfg = struct();
cfg.f_c       = 915e6;
cfg.N         = 16;
cfg.B         = [910e6, 920e6];
cfg.Delta_f   = (cfg.B(2) - cfg.B(1)) / cfg.N;
cfg.f         = cfg.B(1) + cfg.Delta_f : cfg.Delta_f : cfg.B(2);
cfg.omega     = 2*pi*cfg.f;
cfg.T         = 1/cfg.Delta_f;
cfg.P_T       = 1;
cfg.R_s       = 50;
cfg.V_0       = 25.86e-3;
cfg.eta       = 1.05;
cfg.NumChannels  = 20;
cfg.lb           = 0.001;
cfg.ub           = 0.5;
cfg.Q            = 2000;
cfg.Delta_t      = cfg.T / cfg.Q;
cfg.time_vec     = (1:cfg.Q) * cfg.Delta_t;
cfg.psi          = zeros(1, cfg.N);
cfg.phi          = -cfg.psi;
cfg.n_sobol      = 50;
cfg.n_grad_oppose = 20;
cfg.n_basin_hop  = 30;
cfg.hop_sigmas   = [0.1, 0.3, 0.5, 1.0, 2.0];

args         = cfg.omega' * cfg.time_vec + (cfg.psi + cfg.phi)';
cfg.cos_term = cos(args);
cfg.c        = sqrt(2*cfg.R_s) / (cfg.eta * cfg.V_0);

% SCP-QCLP — matched to structural_analysis_multisolver.m
cfg.scpOpts.eps_fp  = 1e-7;
cfg.scpOpts.eps_log = 1e-7;
cfg.scpOpts.maxIter = 500;

% PGA — matched to structural_analysis_multisolver.m (no secondary exit)
cfg.pgaOpts.eps_pg  = 1e-6;
cfg.pgaOpts.maxIter = 1000;
cfg.pgaOpts.alpha0  = 1e-3;
cfg.pgaOpts.betaLS  = 0.5;
cfg.pgaOpts.c1      = 1e-4;

% SQP — matched to adversarial script
cfg.sqp.maxIter   = 50;
cfg.sqp.tolStep   = 1e-7;
cfg.sqp.tolKKT    = 1e-6;
cfg.sqp.tolFeas   = 1e-8;
cfg.sqp.alpha0    = 1.0;
cfg.sqp.lsMax     = 20;
cfg.sqp.lsShrink  = 0.5;
cfg.sqp.armijo    = 1e-4;
cfg.sqp.merit_rho = 50;
cfg.sqp.B0_scale  = 1.0;
cfg.sqp.bfgs_damp = true;
cfg.sqp.hess_reg  = 1e-10;

if exist('quadprog','file') ~= 2
    error('quadprog not found. SQP cannot be run.');
end
cfg.qpOpt = optimoptions('quadprog', 'Display', 'off', ...
    'OptimalityTolerance', 1e-12, 'ConstraintTolerance', 1e-12);

%% ========================= EXACT RNG REPLAY =========================
% Replay rng(42) + lhsdesign + all gen_adversarial calls in sequence,
% exactly as the adversarial script does, to guarantee identical S0
% matrices. Do not alter this block.

fprintf('Replaying rng(42) sequence to regenerate all adversarial starts...\n');
rng(42);

if exist('lhsdesign', 'file') == 2
    h_samples = cfg.lb + (cfg.ub - cfg.lb) * lhsdesign(cfg.NumChannels, cfg.N);
else
    warning('lhsdesign not available; using uniform random (may not match original).');
    h_samples = cfg.lb + (cfg.ub - cfg.lb) * rand(cfg.NumChannels, cfg.N);
end

all_S0  = cell(cfg.NumChannels, 1);
all_fam = cell(cfg.NumChannels, 1);
for ch = 1:cfg.NumChannels
    [all_S0{ch}, all_fam{ch}] = gen_adversarial(h_samples(ch,:), cfg);
end
fprintf('Done. Start matrix sizes: %d starts per channel.\n\n', size(all_S0{1}, 1));

%% ========================= MATCH BASINS TO INIT_IDs =========================
% For each feasible SQP basin (identified by channel + basin_obj in the
% new_basins CSV), find the matching raw run(s) in raw_runs to recover the
% init_id. The adversarial script stores the basin representative as the
% first run in the basin (find(mask,1)), but we pick the run with the
% highest final_obj among all runs assigned to this basin — this is the
% most representative point in the basin.
%
% Matching criterion: same channel, SQP, same_as_mrt=0, and
% |final_obj - basin_obj| / |basin_obj| < obj_match_tol.

obj_match_tol = 0.005;   % 0.5% relative tolerance for basin matching
mrt_tol       = 1e-3;    % rel-gap threshold: call it MRT if gap < 0.1%

raw_sqp_alt = raw(raw.solver == "SQP" & raw.same_as_mrt == 0, :);

% Build target list
targets = struct('ch',{}, 'init_id',{}, 'family',{}, 'rel_gap',{}, ...
                 'basin_obj_csv',{});

for bi = 1:height(nb_sqp)
    ch        = nb_sqp.channel(bi);
    basin_obj = nb_sqp.basin_obj(bi);
    family    = nb_sqp.found_by_family(bi);
    rel_gap   = nb_sqp.rel_gap_from_best(bi);

    ch_mask  = (raw_sqp_alt.channel == ch);
    obj_mask = abs(raw_sqp_alt.final_obj - basin_obj) ./ ...
               max(abs(basin_obj), 1e-12) < obj_match_tol;
    matches  = raw_sqp_alt(ch_mask & obj_mask, :);

    if isempty(matches)
        warning('No raw run matched for channel %d, basin_obj=%.4f — skipping.', ...
            ch, basin_obj);
        continue;
    end

    % Representative: run with the highest final_obj in this basin group
    [~, best_idx] = max(matches.final_obj);
    rep = matches(best_idx, :);

    t.ch           = ch;
    t.init_id      = rep.init_id;
    t.family       = string(family);
    t.rel_gap      = rel_gap;
    t.basin_obj_csv = basin_obj;
    targets(end+1) = t; %#ok<AGROW>
end

nT = numel(targets);
fprintf('%d / %d basins matched to raw runs.\n\n', nT, height(nb_sqp));

%% ========================= CROSS-SOLVER TEST =========================
% For each target:
%   (a) Re-run SQP from the matched start  → s_sqp  (basin endpoint)
%   (b) Run SCP-QCLP from s_sqp            → s_scp
%   (c) Run PGA       from s_sqp           → s_pga
%   (d) Record objectives and MRT convergence flags

out_ch             = zeros(nT, 1);
out_init_id        = zeros(nT, 1);
out_family         = strings(nT, 1);
out_rel_gap        = zeros(nT, 1);
out_sqp_obj        = zeros(nT, 1);   % objective at SQP endpoint
out_mrt_obj        = zeros(nT, 1);   % MRT reference objective
out_scp_obj        = zeros(nT, 1);   % SCP final objective
out_pga_obj        = zeros(nT, 1);   % PGA final objective
out_imp_scp        = zeros(nT, 1);   % scp_obj - sqp_obj  (improvement)
out_imp_pga        = zeros(nT, 1);   % pga_obj - sqp_obj
out_scp_mrt        = false(nT, 1);   % did SCP reach MRT?
out_pga_mrt        = false(nT, 1);   % did PGA reach MRT?
out_scp_iters      = zeros(nT, 1);
out_pga_iters      = zeros(nT, 1);
out_pga_pg         = zeros(nT, 1);
out_sqp_pg         = zeros(nT, 1);
out_pga_exit       = zeros(nT, 1);
out_pga_stop       = strings(nT, 1);
out_pga_stat       = false(nT, 1);
out_pga_cos        = zeros(nT, 1);
out_replay_gap     = zeros(nT, 1);
S_sqp              = zeros(nT, cfg.N);
S_scp              = zeros(nT, cfg.N);
S_pga              = zeros(nT, cfg.N);
S_reference        = zeros(nT, cfg.N);
PGA_info           = cell(nT, 1);
SQP_info           = cell(nT, 1);

fprintf('%-4s  %-8s  %-22s  %-9s  %-9s  %-9s  %-10s  %-10s\n', ...
    'Ch', 'init_id', 'family', 'SQP_obj', 'SCP_obj', 'PGA_obj', 'SCP', 'PGA');
fprintf('%s\n', repmat('-', 1, 90));

for ti = 1:nT
    t = targets(ti);
    h = h_samples(t.ch, :);

    % ---- MRT reference ----
    s_mrt0    = sqrt(cfg.P_T) * (h(:).' / norm(h));
    [s_mrt_fin, ~] = solver_scpqclp(h, s_mrt0, cfg.P_T, cfg.c, ...
        cfg.cos_term, cfg.Q, cfg.scpOpts);
    obj_mrt   = logmeanexp_obj(h, s_mrt_fin, cfg.c, cfg.cos_term);

    % ---- Recover SQP endpoint ----
    s0      = all_S0{t.ch}(t.init_id, :);
    s0_col  = project_nonneg_l2ball(s0(:), cfg.P_T);
    [s_sqp, info_sqp] = sqp_amplitude_solver_logobj(s0_col, h, cfg.P_T, ...
        cfg.R_s, cfg.eta, cfg.V_0, cfg.cos_term, cfg.qpOpt, cfg.sqp);
    s_sqp   = s_sqp(:).';
    obj_sqp = logmeanexp_obj(h, s_sqp, cfg.c, cfg.cos_term);

    % ---- SCP-QCLP from SQP endpoint ----
    [s_scp, info_scp] = solver_scpqclp(h, s_sqp, cfg.P_T, cfg.c, ...
        cfg.cos_term, cfg.Q, cfg.scpOpts);
    obj_scp   = logmeanexp_obj(h, s_scp, cfg.c, cfg.cos_term);
    scp_is_mrt = (abs(obj_scp - obj_mrt) / max(abs(obj_mrt), 1e-12)) < mrt_tol;

    % ---- PGA from SQP endpoint ----
    [s_pga, info_pga] = solver_pga(h, s_sqp, cfg.P_T, cfg.c, ...
        cfg.cos_term, cfg.Q, cfg.pgaOpts);
    obj_pga   = logmeanexp_obj(h, s_pga, cfg.c, cfg.cos_term);
    pga_is_mrt = (abs(obj_pga - obj_mrt) / max(abs(obj_mrt), 1e-12)) < mrt_tol;

    % ---- Store ----
    out_ch(ti)        = t.ch;
    out_init_id(ti)   = t.init_id;
    out_family(ti)    = t.family;
    out_rel_gap(ti)   = t.rel_gap;
    out_sqp_obj(ti)   = obj_sqp;
    out_mrt_obj(ti)   = obj_mrt;
    out_scp_obj(ti)   = obj_scp;
    out_pga_obj(ti)   = obj_pga;
    out_imp_scp(ti)   = obj_scp - obj_sqp;
    out_imp_pga(ti)   = obj_pga - obj_sqp;
    out_scp_mrt(ti)   = scp_is_mrt;
    out_pga_mrt(ti)   = pga_is_mrt;
    out_scp_iters(ti) = info_scp.iters;
    out_pga_iters(ti) = info_pga.iters;
    out_pga_pg(ti)    = info_pga.pg_norm;
    out_pga_exit(ti)  = info_pga.exitflag;
    out_pga_stop(ti)  = string(info_pga.stop_reason);
    out_pga_stat(ti)  = info_pga.converged;
    out_pga_cos(ti)   = dot(s_pga, s_mrt_fin) / ...
        max(norm(s_pga)*norm(s_mrt_fin), 1e-30);
    [~, grad_sqp] = logmeanexp_grad(h, s_sqp, cfg.c, cfg.cos_term);
    sqp_check = project_nonneg_l2ball( ...
        s_sqp + cfg.pgaOpts.alpha0*grad_sqp, cfg.P_T);
    out_sqp_pg(ti) = norm(sqp_check-s_sqp)/cfg.pgaOpts.alpha0;
    out_replay_gap(ti) = abs(obj_sqp-t.basin_obj_csv) / ...
        max(abs(t.basin_obj_csv), 1e-12);
    S_sqp(ti,:) = s_sqp;
    S_scp(ti,:) = s_scp;
    S_pga(ti,:) = s_pga;
    S_reference(ti,:) = s_mrt_fin;
    PGA_info{ti} = info_pga;
    SQP_info{ti} = info_sqp;

    fprintf('%4d  %8d  %-22s  %9.3f  %9.3f  %9.3f  %-10s  %-10s\n', ...
        t.ch, t.init_id, t.family, obj_sqp, obj_scp, obj_pga, ...
        ternary(scp_is_mrt, 'MRT', 'alt'), ...
        ternary(pga_is_mrt, 'MRT', 'alt'));
end

%% ========================= SUMMARY =========================
fprintf('\n%s\n', repmat('=', 1, 60));
fprintf('SUMMARY\n');
fprintf('%s\n', repmat('=', 1, 60));
fprintf('Total feasible SQP basins tested : %d\n', nT);
fprintf('SCP-QCLP → MRT                   : %d / %d  (%.1f%%)\n', ...
    sum(out_scp_mrt), nT, 100*mean(out_scp_mrt));
fprintf('PGA      → MRT                   : %d / %d  (%.1f%%)\n', ...
    sum(out_pga_mrt), nT, 100*mean(out_pga_mrt));
fprintf('Both     → MRT                   : %d / %d  (%.1f%%)\n', ...
    sum(out_scp_mrt & out_pga_mrt), nT, 100*mean(out_scp_mrt & out_pga_mrt));
fprintf('PGA stationary (residual <= %.0e): %d / %d\n', ...
    cfg.pgaOpts.eps_pg, sum(out_pga_stat), nT);
fprintf('PGA iteration limits / line-search failures: %d / %d\n', ...
    sum(out_pga_exit == 0), sum(out_pga_exit == -1));
fprintf('PGA residual min/median/max: %.3e / %.3e / %.3e\n', ...
    min(out_pga_pg), median(out_pga_pg), max(out_pga_pg));
fprintf('Minimum PGA cosine to SCP reference: %.12f\n', min(out_pga_cos));
fprintf('Largest relative SQP replay gap from archived basin objective: %.3e\n', ...
    max(out_replay_gap));
fprintf('MRT flags above use the historical objective-gap criterion.\n');
fprintf('Stationarity and cosine are reported separately.\n');
fprintf('\nObjective improvement (SQP endpoint → final):\n');
fprintf('  SCP-QCLP: mean=+%.4f  min=+%.4f  max=+%.4f\n', ...
    mean(out_imp_scp), min(out_imp_scp), max(out_imp_scp));
fprintf('  PGA:      mean=+%.4f  min=+%.4f  max=+%.4f\n', ...
    mean(out_imp_pga), min(out_imp_pga), max(out_imp_pga));

if sum(~out_scp_mrt) > 0 || sum(~out_pga_mrt) > 0
    fprintf('\nBasins NOT resolved to MRT:\n');
    for ti = 1:nT
        if ~out_scp_mrt(ti) || ~out_pga_mrt(ti)
            fprintf('  Ch%2d init_id=%3d fam=%-20s  SCP=%s  PGA=%s  sqp_obj=%.4f\n', ...
                out_ch(ti), out_init_id(ti), out_family(ti), ...
                ternary(out_scp_mrt(ti),'MRT','alt'), ...
                ternary(out_pga_mrt(ti),'MRT','alt'), ...
                out_sqp_obj(ti));
        end
    end
else
    fprintf('\nAll %d SQP endpoints resolved to the MRT basin under both SCP-QCLP and PGA.\n', nT);
end

%% ========================= SAVE =========================
T = table( ...
    out_ch, out_init_id, out_family, out_rel_gap, ...
    out_sqp_obj, out_mrt_obj, ...
    out_scp_obj, out_pga_obj, ...
    out_imp_scp, out_imp_pga, ...
    out_scp_mrt, out_pga_mrt, ...
    out_scp_iters, out_pga_iters, ...
    'VariableNames', { ...
        'channel', 'init_id', 'family', 'rel_gap_from_best', ...
        'sqp_endpoint_obj', 'mrt_obj', ...
        'scp_final_obj', 'pga_final_obj', ...
        'obj_improvement_scp', 'obj_improvement_pga', ...
        'scp_converged_to_mrt', 'pga_converged_to_mrt', ...
        'scp_iters', 'pga_iters'} );

T.pga_pg_norm = out_pga_pg;
T.sqp_pg_norm = out_sqp_pg;
T.pga_exitflag = out_pga_exit;
T.pga_stop_reason = out_pga_stop;
T.pga_stationarity_pass = out_pga_stat;
T.pga_cosine_to_reference = out_pga_cos;
T.sqp_replay_relative_gap = out_replay_gap;
writetable(T, 'sqp_basin_crosssolver_test_corrected.csv');
save('crosssolver_endpoints_corrected.mat', 'T', 'cfg', 'h_samples', ...
    'targets', 'S_sqp', 'S_scp', 'S_pga', 'S_reference', ...
    'PGA_info', 'SQP_info');
fprintf('\nSaved: sqp_basin_crosssolver_test_corrected.csv\n');
fprintf('Saved: crosssolver_endpoints_corrected.mat\n');


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function out = ternary(cond, a, b)
    if cond; out = a; else; out = b; end
end

% -------------------------------------------------------------------------
function [S0, fam_names] = gen_adversarial(h, cfg)
% Copied verbatim from adversarial_basin_search_multisolver.m.
% Must remain identical to preserve rng state replay.
    N = cfg.N; P_T = cfg.P_T; S0 = []; fam_names = {};
    s_mrt = sqrt(P_T) * (h(:).' / norm(h));

    for i = 1:N
        s = zeros(1,N); s(i) = sqrt(P_T);
        S0 = [S0; s]; fam_names{end+1} = 'unit_basis';
    end
    h_inv = 1 ./ max(h, 1e-12); s_anti = normalize_nn(h_inv, P_T);
    S0 = [S0; s_anti]; fam_names{end+1} = 'anti_mrt';
    for k = 1:5
        S0 = [S0; normalize_nn(s_anti .* exp(0.3*randn(1,N)), P_T)];
        fam_names{end+1} = 'anti_mrt_perturbed';
    end
    raw_anti = max(-s_mrt, 0);
    if norm(raw_anti) > 1e-15
        S0 = [S0; normalize_nn(raw_anti, P_T)];
    else
        S0 = [S0; normalize_nn(double(h < median(sort(h))), P_T)];
    end
    fam_names{end+1} = 'antipodal';
    pairs = nchoosek(1:N, 2);
    if size(pairs,1) > 40
        pairs = pairs(randperm(size(pairs,1), 40), :);
    end
    for k = 1:size(pairs,1)
        s = zeros(1,N);
        s(pairs(k,1)) = sqrt(P_T/2); s(pairs(k,2)) = sqrt(P_T/2);
        S0 = [S0; s]; fam_names{end+1} = 'two_channel';
    end
    [~, si] = sort(h);
    for K = [1,2,4,8]
        if K > N; continue; end
        s = zeros(1,N); s(si(1:K)) = sqrt(P_T/K);
        S0 = [S0; s]; fam_names{end+1} = sprintf('worst_%d', K);
    end
    if exist('sobolset','file') == 2
        p = sobolset(N, 'Skip', 1e3, 'Leap', 1e2); pts = net(p, cfg.n_sobol);
        for k = 1:cfg.n_sobol
            S0 = [S0; normalize_nn(pts(k,:), P_T)];
            fam_names{end+1} = 'sobol';
        end
    else
        for k = 1:cfg.n_sobol
            S0 = [S0; normalize_nn(abs(randn(1,N)), P_T)];
            fam_names{end+1} = 'stratified_random';
        end
    end
    c_val = sqrt(2*cfg.R_s) / (cfg.eta * cfg.V_0);
    for k = 1:cfg.n_grad_oppose
        s_tmp = normalize_nn(abs(randn(1,N)), P_T);
        [~, grad] = logmeanexp_grad(h, s_tmp, c_val, cfg.cos_term);
        mrt_dir = s_mrt / norm(s_mrt);
        grad_orth = grad - (grad*mrt_dir') * mrt_dir;
        if norm(grad_orth) > 1e-12
            S0 = [S0; normalize_nn(s_tmp + 0.5*grad_orth/norm(grad_orth), P_T)];
        else
            S0 = [S0; normalize_nn(-grad + abs(min(-grad,0)), P_T)];
        end
        fam_names{end+1} = 'grad_oppose';
    end
    for k = 1:cfg.n_basin_hop
        s_base = normalize_nn(abs(randn(1,N)), P_T);
        sigma = cfg.hop_sigmas(randi(numel(cfg.hop_sigmas)));
        S0 = [S0; normalize_nn(s_base + sigma*randn(1,N), P_T)];
        fam_names{end+1} = 'basin_hop';
    end
    fam_names = fam_names(:);
end

% -------------------------------------------------------------------------
function s = normalize_nn(raw, P_T)
    raw = max(raw, 0); nr = norm(raw);
    if nr <= 1e-15; s = sqrt(P_T/numel(raw)) * ones(1,numel(raw));
    else; s = sqrt(P_T) * raw / nr; end
end

% -------------------------------------------------------------------------
function s_proj = project_nonneg_l2ball(s, P)
    u = max(s, 0); pwr = sum(u.^2);
    if pwr > P && pwr > 0; s_proj = sqrt(P/pwr) * u;
    else; s_proj = u; end
end

% -------------------------------------------------------------------------
function logf = logmeanexp_obj(h, s, c, cos_term)
    x = c * ((s(:).' .* h(:).') * cos_term);
    m = max(x); logf = m + log(mean(exp(x - m)));
end

% -------------------------------------------------------------------------
function [logf, grad] = logmeanexp_grad(h, s, c, cos_term)
    h = h(:).'; s = s(:).'; [~, Q] = size(cos_term);
    x = c * ((s .* h) * cos_term); m = max(x); z = exp(x - m); Z = sum(z);
    logf = m + log(Z) - log(Q); w = z / Z;
    grad = c * (h .* ((cos_term * w(:)).'));
end

% -------------------------------------------------------------------------
% SCP-QCLP — copied verbatim from structural_analysis_multisolver.m
function [s_opt, info] = solver_scpqclp(h, s0, P_T, c, cos_term, Q, opts)
    s = project_nonneg_l2ball(s0, P_T);
    x = c * ((s .* h) * cos_term);
    m = max(x); logf_prev = m + log(mean(exp(x - m)));
    iter = 0;
    while iter < opts.maxIter
        w    = exp(x - max(x));
        beta = c * (h .* ((cos_term * w(:))' / Q));
        bn2  = sum(beta.^2);
        if bn2 < 1e-30; s_new = s; else; s_new = sqrt(P_T/bn2) * beta; end
        x_new    = c * ((s_new .* h) * cos_term);
        m_new    = max(x_new); logf_new = m_new + log(mean(exp(x_new - m_new)));
        rel_logf = abs(logf_new - logf_prev) / max(abs(logf_prev), 1e-12);
        fp_res   = norm(s_new - s) / max(norm(s), 1e-12);
        s = s_new; x = x_new; logf_prev = logf_new; iter = iter + 1;
        if rel_logf <= opts.eps_log && fp_res <= opts.eps_fp; break; end
    end
    s_opt = s; info.iters = iter; info.logf = logf_prev; info.exitflag = 1;
end

% -------------------------------------------------------------------------
% PGA — repaired projected Armijo and returned-point stationarity.
% Identical to corrected Step 1; no objective-change stopping rule.
function [s_opt, info] = solver_pga(h, s0, P_T, c, cos_term, Q, opts)
    % Return row amplitudes, matching the script's solver interface.
    s = project_nonneg_l2ball(s0(:).', P_T);
    [logf_prev, grad] = logmeanexp_grad(h, s, c, cos_term);

    alpha_cert = opts.alpha0;  % fixed stationarity step, never backtracked
    alpha_min  = 1e-16;
    iter       = 0;            % number of accepted updates
    stop_reason = 'iteration_limit';
    exitflag    = 0;

    while iter < opts.maxIter
        % Check the current point before attempting an update.
        s_check = project_nonneg_l2ball(s + alpha_cert*grad, P_T);
        pg_norm = norm(s_check - s) / alpha_cert;
        if pg_norm <= opts.eps_pg
            stop_reason = 'stationarity';
            exitflag = 1;
            break;
        end

        % Armijo improvement based on the actual projected displacement.
        alpha = opts.alpha0;
        accepted = false;
        while alpha >= alpha_min
            s_trial = project_nonneg_l2ball(s + alpha*grad, P_T);
            [f_trial, grad_trial] = logmeanexp_grad(h, s_trial, c, cos_term);
            d = s_trial - s;
            predicted_gain = dot(grad(:), d(:));
            if f_trial >= logf_prev + opts.c1 * predicted_gain
                accepted = true;
                break;
            end
            alpha = alpha * opts.betaLS;
        end

        if ~accepted
            % A rejected trial must not replace the last accepted iterate.
            stop_reason = 'line_search_failed';
            exitflag = -1;
            break;
        end

        s         = s_trial;
        grad      = grad_trial;
        logf_prev = f_trial;
        iter      = iter + 1;
    end

    % Always certify the returned point, including at the iteration limit.
    s_check = project_nonneg_l2ball(s + alpha_cert*grad, P_T);
    pg_norm = norm(s_check - s) / alpha_cert;
    converged = pg_norm <= opts.eps_pg;
    if converged
        stop_reason = 'stationarity';
        exitflag = 1;
    end

    s_opt           = s;
    info.iters      = iter;
    info.pg_norm    = pg_norm;
    info.logf       = logf_prev;
    info.pow_vio    = max(0, sum(s.^2) - P_T);
    info.min_s      = min(s);
    info.converged  = converged;
    info.stop_reason = stop_reason;
    % 1 = stationary; 0 = iteration limit; -1 = line search failed.
    info.exitflag   = exitflag;
end

% -------------------------------------------------------------------------
% SQP — copied verbatim from adversarial_basin_search_multisolver.m
function [s,info] = sqp_amplitude_solver_logobj(s0,h,P_T,R_s,eta,V_0,cos_term,qpOpt,opts)
    N = numel(s0); s = project_nonneg_l2ball(s0(:), P_T);
    merit = @(Fv,gv,sv) Fv + opts.merit_rho*max(0,gv) + opts.merit_rho*sum(max(0,-sv));
    B = opts.B0_scale * eye(N);
    [flog,gradflog] = f_grad_logexp(s.',h,R_s,eta,V_0,cos_term);
    F = -flog; gradF = -gradflog(:); g = sum(s.^2)-P_T; gradg = 2*s;
    lambda_pow = 0; nu_lb = zeros(N,1); phi_prev = merit(F,g,s);
    info.exitflag = 0; info.iters = 0; info.kkt_res = Inf;
    for it = 1:opts.maxIter
        info.iters = it;
        gradL_cur = gradF + lambda_pow*gradg - nu_lb;
        B_qp = 0.5*(B+B.') + opts.hess_reg*eye(N);
        Aineq = [gradg.'; -eye(N)]; bineq = [-g; s];
        [d,~,qpflag,~,lambdaQP] = quadprog(B_qp,gradF,Aineq,bineq,[],[],[],[],[],qpOpt);
        if qpflag <= 0 || isempty(d); info.exitflag = -1; break; end
        lam_pow_new = lambdaQP.ineqlin(1); nu_lb_new = lambdaQP.ineqlin(2:end);
        model_dec = gradF.'*d + 0.5*d.'*B_qp*d;
        alpha = opts.alpha0; accepted = false;
        for ls = 1:opts.lsMax
            s_trial = project_nonneg_l2ball(s + alpha*d, P_T);
            [flog_t,gradflog_t] = f_grad_logexp(s_trial.',h,R_s,eta,V_0,cos_term);
            F_t = -flog_t; g_t = sum(s_trial.^2) - P_T;
            if merit(F_t,g_t,s_trial) <= phi_prev - opts.armijo*alpha*max(abs(model_dec),1e-16)
                accepted = true; break;
            end
            alpha = alpha * opts.lsShrink;
        end
        if ~accepted; info.exitflag = -2; break; end
        s_old = s; s = s_trial; F = F_t; gradF = -gradflog_t(:);
        g = g_t; gradg = 2*s; phi_prev = merit(F,g,s);
        lambda_pow = max(0,lam_pow_new); nu_lb = max(0,nu_lb_new);
        gradL_new = gradF + lambda_pow*gradg - nu_lb;
        p = s-s_old; y = gradL_new-gradL_cur; pn = norm(p);
        if pn > 1e-15
            Bp = B*p; pBp = p.'*Bp;
            if pBp <= 0
                yp = y.'*p;
                if yp > 1e-12; B = (yp/(p.'*p))*eye(N); else; B = opts.B0_scale*eye(N); end
            else
                yp = y.'*p;
                if yp < 0.2*pBp
                    theta = (0.8*pBp)/(pBp-yp); y = theta*y+(1-theta)*Bp; yp = y.'*p;
                end
                if yp > 1e-12; B = B-(Bp*Bp.')/pBp+(y*y.')/yp; end
            end
        end
        kkt_res = max([norm(gradL_new,Inf), max(0,g), max(0,-min(s)), ...
            abs(lambda_pow*g), norm(min(s,nu_lb),Inf), ...
            max(0,-lambda_pow), max(0,-min(nu_lb))]);
        info.kkt_res = kkt_res;
        if kkt_res <= opts.tolKKT; info.exitflag = 2; break; end
        if pn <= opts.tolStep*max(1,norm(s)); info.exitflag = 1; break; end
    end
    if info.exitflag == 0; info.exitflag = 3; end
    info.final_Flog = -F; info.final_g = g; s = s(:).';
end

% -------------------------------------------------------------------------
function [flog,gradflog] = f_grad_logexp(s,h,R_s,eta,V_0,cos_term)
    s = s(:).'; h = h(:).'; [~,Q] = size(cos_term);
    c  = sqrt(2*R_s)/(eta*V_0); cy = c*((s.*h)*cos_term); m = max(cy);
    zs = exp(cy-m); Z = sum(zs); flog = m+log(Z)-log(Q);
    gradflog = c*(h(:).*(cos_term*(zs/Z)'));
end