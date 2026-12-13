% =========================================================================
% step2_adversarial_basin_search_corrected.m
%
% PURPOSE:
%   Adversarial basin search running ALL THREE solvers independently:
%     (1) SCP-QCLP  - closed-form sequential convex update
%     (2) PGA       - projected gradient ascent with Armijo backtracking
%     (3) SQP       - validated Powell-damped BFGS (from generate_HS_data)
%
% CHANGES VS v2:
%   (a) Nonmaterial basins are NOT counted as new basins.
%   (b) Nonmaterial basins are NOT counted in reported basin totals.
%   (c) Reported basin count now means MATERIAL basins only:
%         - MRT basin always counted
%         - non-MRT basin counted only if rel_gap > material_gap
%
% PGA uses the repaired Step 1 function, with projected Armijo and
% fixed-step stationarity. Objective plateaus do not imply success.
% Endpoint clustering and stationarity are recorded separately.
%
% OUTPUTS:
%   adversarial_raw_runs_multisolver_corrected.csv
%   adversarial_solver_channel_summary_corrected.csv
%   adversarial_new_basins_multisolver_corrected.csv
% =========================================================================

clear; clc; rng(42);

fprintf('==========================================================\n');
fprintf('Corrected PGA: projected Armijo and fixed-step stationarity.\n');
fprintf('Reported basin counts in this script are MATERIAL basins only.\n');
fprintf('==========================================================\n\n');

%% ========================= USER SETTINGS =========================
cfg = struct();

cfg.f_c     = 915e6;
cfg.N       = 16;
cfg.B       = [910e6, 920e6];
cfg.Delta_f = (cfg.B(2) - cfg.B(1)) / cfg.N;
cfg.f       = cfg.B(1) + cfg.Delta_f : cfg.Delta_f : cfg.B(2);
cfg.omega   = 2*pi*cfg.f;
cfg.T       = 1/cfg.Delta_f;

cfg.P_T = 1;
cfg.R_s = 50;
cfg.V_0 = 25.86e-3;
cfg.eta = 1.05;

cfg.NumChannels = 20;
cfg.lb = 0.001;
cfg.ub = 0.5;

cfg.Q        = 2000;
cfg.Delta_t  = cfg.T / cfg.Q;
cfg.time_vec = (1:cfg.Q) * cfg.Delta_t;

cfg.psi = zeros(1, cfg.N);
cfg.phi = -cfg.psi;

cfg.n_sobol       = 50;
cfg.n_grad_oppose = 20;
cfg.n_basin_hop   = 30;
cfg.hop_sigmas    = [0.1, 0.3, 0.5, 1.0, 2.0];

cfg.obj_tol      = 1e-4;
cfg.dist_tol     = 1e-2;
cfg.material_gap = 1e-2;   % only basins with rel_gap > material_gap are reported

% SCP-QCLP opts — matched to structural_analysis_multisolver.m
cfg.scpOpts.eps_fp  = 1e-7;
cfg.scpOpts.eps_log = 1e-7;
cfg.scpOpts.maxIter = 500;

% PGA opts — matched to structural_analysis_multisolver.m
cfg.pgaOpts.eps_pg      = 1e-6;
cfg.pgaOpts.maxIter     = 1000;
cfg.pgaOpts.alpha0      = 1e-3;
cfg.pgaOpts.betaLS      = 0.5;
cfg.pgaOpts.c1          = 1e-4;

% SQP settings — matched exactly to Waveform_Optimization_logsumSQP.m
cfg.useSQP = (exist('quadprog','file') == 2);
cfg.sqp = struct();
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

if cfg.useSQP
    cfg.qpOpt = optimoptions('quadprog','Display','off', ...
        'OptimalityTolerance',1e-12,'ConstraintTolerance',1e-12);
else
    warning('quadprog not found. SQP will be skipped.');
    cfg.qpOpt = [];
end

%% ========================= PRECOMPUTE =========================
args         = cfg.omega' * cfg.time_vec + (cfg.psi + cfg.phi)';
cfg.cos_term = cos(args);
cfg.c        = sqrt(2*cfg.R_s) / (cfg.eta * cfg.V_0);

if exist('lhsdesign','file') == 2
    h_samples = cfg.lb + (cfg.ub-cfg.lb)*lhsdesign(cfg.NumChannels, cfg.N);
else
    warning('lhsdesign not available; using uniform random.');
    h_samples = cfg.lb + (cfg.ub-cfg.lb)*rand(cfg.NumChannels, cfg.N);
end

%% ========================= SOLVER LIST =========================
solver_names = {'SCP_QCLP','PGA'};
if cfg.useSQP
    solver_names{end+1} = 'SQP';
end
nSolvers = numel(solver_names);
fprintf('Solvers: %s\n\n', strjoin(solver_names,', '));

%% ========================= STORAGE =========================
maxRows = cfg.NumChannels * nSolvers * 500;

raw_ch      = zeros(maxRows,1);
raw_solver  = strings(maxRows,1);
raw_family  = strings(maxRows,1);
raw_init_id = zeros(maxRows,1);
raw_obj     = zeros(maxRows,1);
raw_iters   = zeros(maxRows,1);
raw_exit    = zeros(maxRows,1);
raw_basin   = zeros(maxRows,1);
raw_is_mrt  = zeros(maxRows,1);
raw_power   = zeros(maxRows,1);
raw_pg       = zeros(maxRows,1);
raw_stat     = false(maxRows,1);
raw_stop     = strings(maxRows,1);
raw_s        = zeros(maxRows,cfg.N);
all_S0       = cell(cfg.NumChannels,1);
all_families = cell(cfg.NumChannels,1);
rec = 0;

maxSum = cfg.NumChannels*nSolvers;
sum_ch          = zeros(maxSum,1);
sum_solver      = strings(maxSum,1);
sum_mrt_obj     = zeros(maxSum,1);
sum_best_obj    = zeros(maxSum,1);
sum_nbasins     = zeros(maxSum,1);
sum_new_found   = zeros(maxSum,1);
sum_degen_found = zeros(maxSum,1);
sum_rec = 0;

nb_ch       = zeros(maxRows,1);
nb_solver   = strings(maxRows,1);
nb_family   = strings(maxRows,1);
nb_obj      = zeros(maxRows,1);
nb_relgap   = zeros(maxRows,1);
nb_power    = zeros(maxRows,1);
nb_s        = zeros(maxRows,cfg.N);
nb_is_degen = false(maxRows,1);
nb_rec = 0;

%% ========================= MAIN LOOP =========================
fprintf('Adversarial search: %d channels x %d solvers\n\n', cfg.NumChannels, nSolvers);

for ch = 1:cfg.NumChannels
    h = h_samples(ch,:);
    [S0, fam_names] = gen_adversarial(h, cfg);
    all_S0{ch} = S0;
    all_families{ch} = fam_names;
    nStarts = size(S0,1);
    s_mrt0  = sqrt(cfg.P_T) * (h(:).' / norm(h));

    for si = 1:nSolvers
        sname = solver_names{si};
        [s_mrt_fin, ~, obj_mrt] = run_solver(sname, s_mrt0, h, cfg);

        local_S   = zeros(nStarts, cfg.N);
        local_obj = zeros(nStarts, 1);
        local_rec_start = rec + 1;

        for j = 1:nStarts
            [s_fin, info, flog] = run_solver(sname, S0(j,:), h, cfg);
            local_S(j,:)  = s_fin;
            local_obj(j)  = flog;

            rec = rec + 1;
            raw_ch(rec)      = ch;
            raw_solver(rec)  = sname;
            raw_family(rec)  = fam_names{j};
            raw_init_id(rec) = j;
            raw_obj(rec)     = flog;
            raw_iters(rec)   = info.iters;
            raw_exit(rec)    = info.exitflag;
            raw_power(rec)   = sum(s_fin.^2);
            raw_s(rec,:)     = s_fin;
            [~, grad_fin] = logmeanexp_grad(h, s_fin, cfg.c, cfg.cos_term);
            cert_step = cfg.pgaOpts.alpha0;
            s_check = project_nonneg_l2ball(s_fin+cert_step*grad_fin, cfg.P_T);
            raw_pg(rec) = norm(s_check-s_fin)/cert_step;
            raw_stat(rec) = raw_pg(rec) <= cfg.pgaOpts.eps_pg;
            if isfield(info, 'stop_reason')
                raw_stop(rec) = string(info.stop_reason);
            else
                raw_stop(rec) = "solver_exitflag_" + string(info.exitflag);
            end
        end

        S_all   = [s_mrt_fin; local_S];
        obj_all = [obj_mrt;   local_obj];
        fam_all = [{'mrt_ref'}; fam_names(:)];

        basin_ids   = cluster_endpoints(S_all, obj_all, cfg.P_T, cfg.obj_tol, cfg.dist_tol);
        mrt_basin   = basin_ids(1);
        best_obj_ch = max(obj_all);

        for j = 1:nStarts
            idx = local_rec_start + j - 1;
            raw_basin(idx)  = basin_ids(j+1);
            raw_is_mrt(idx) = (basin_ids(j+1) == mrt_basin);
        end

        % Families considered physically degenerate:
        % these are starts no real system would ever use — all power on
        % one tone, two tones, or the K weakest tones only.
        % Basins found ONLY by these families are treated as degenerate.
        degenerate_families = {'unit_basis','two_channel','worst_1', ...
                               'worst_2','worst_4','worst_8'};

        unique_b = unique(basin_ids);

        % Count only MATERIAL basins in reported totals:
        %   - MRT basin always counted
        %   - non-MRT basin counted only if rel_gap > material_gap
        material_basin_count = 1;   % include MRT basin
        new_basins_ch = 0;
        degen_basins_ch = 0;

        for b = unique_b(:)'
            if b == mrt_basin
                continue;
            end

            mask    = (basin_ids == b);
            rep_obj = max(obj_all(mask));
            rel_gap = (best_obj_ch - rep_obj) / max(abs(best_obj_ch), 1e-12);

            % Ignore nonmaterial basins entirely
            if rel_gap <= cfg.material_gap
                continue;
            end

            material_basin_count = material_basin_count + 1;

            % Determine if this material basin is reachable only from
            % degenerate (unphysical) starts
            fams_reaching_b = unique(fam_all(mask));
            is_degen = all(ismember(fams_reaching_b, degenerate_families));

            if is_degen
                degen_basins_ch = degen_basins_ch + 1;
            else
                new_basins_ch = new_basins_ch + 1;
            end

            rep_idx = find(mask, 1);
            s_rep   = S_all(rep_idx,:);

            nb_rec = nb_rec + 1;
            nb_ch(nb_rec)       = ch;
            nb_solver(nb_rec)   = sname;
            nb_family(nb_rec)   = string(fam_all{rep_idx});
            nb_obj(nb_rec)      = rep_obj;
            nb_relgap(nb_rec)   = rel_gap;
            nb_power(nb_rec)    = sum(s_rep.^2);
            nb_s(nb_rec,:)      = s_rep;
            nb_is_degen(nb_rec) = is_degen;
        end

        sum_rec = sum_rec + 1;
        sum_ch(sum_rec)          = ch;
        sum_solver(sum_rec)      = sname;
        sum_mrt_obj(sum_rec)     = obj_mrt;
        sum_best_obj(sum_rec)    = best_obj_ch;
        sum_nbasins(sum_rec)     = material_basin_count;
        sum_new_found(sum_rec)   = new_basins_ch;
        sum_degen_found(sum_rec) = degen_basins_ch;

        fprintf(['Ch %2d/%2d | %-8s | MRT:%8.3f | best:%8.3f | ' ...
                 'material_basins:%d | feasible_new:%d | degen_new:%d\n'], ...
            ch, cfg.NumChannels, sname, obj_mrt, best_obj_ch, ...
            material_basin_count, new_basins_ch, degen_basins_ch);
    end
end

%% ========================= SAVE =========================
raw_ch      = raw_ch(1:rec);
raw_solver  = raw_solver(1:rec);
raw_family  = raw_family(1:rec);
raw_init_id = raw_init_id(1:rec);
raw_obj     = raw_obj(1:rec);
raw_iters   = raw_iters(1:rec);
raw_exit    = raw_exit(1:rec);
raw_basin   = raw_basin(1:rec);
raw_is_mrt  = raw_is_mrt(1:rec);
raw_power   = raw_power(1:rec);

raw_pg   = raw_pg(1:rec);
raw_stat = raw_stat(1:rec);
raw_stop = raw_stop(1:rec);
raw_s    = raw_s(1:rec,:);
T_raw = table(raw_ch,raw_solver,raw_family,raw_init_id,raw_obj, ...
    raw_iters,raw_exit,raw_basin,raw_is_mrt,raw_power, ...
    raw_pg,raw_stat,raw_stop, ...
    'VariableNames',{'channel','solver','family','init_id','final_obj', ...
    'iters','exitflag','basin_id','same_as_mrt','final_power', ...
    'pg_norm','stationarity_pass','stop_reason'});
writetable(T_raw,'adversarial_raw_runs_multisolver_corrected.csv');

writetable(table(sum_ch(1:sum_rec),sum_solver(1:sum_rec), ...
    sum_mrt_obj(1:sum_rec),sum_best_obj(1:sum_rec), ...
    sum_nbasins(1:sum_rec),sum_new_found(1:sum_rec),sum_degen_found(1:sum_rec), ...
    'VariableNames',{'channel','solver','mrt_obj','best_obj_found', ...
    'material_num_basins','num_feasible_new_basins','num_degenerate_basins'}), ...
    'adversarial_solver_channel_summary_corrected.csv');

save('adversarial_endpoints_corrected.mat', 'cfg', 'h_samples', ...
    'all_S0', 'all_families', 'raw_s', 'T_raw', 'nb_s', 'nb_rec');

fprintf('\nPGA ENDPOINT SUMMARY\n');
pga_rows = raw_solver == "PGA";
fprintf('Same MRT cluster: %d / %d\n', sum(raw_is_mrt(pga_rows)), sum(pga_rows));
fprintf('Stationary: %d / %d\n', sum(raw_stat(pga_rows)), sum(pga_rows));
fprintf('Iteration limits / line-search failures: %d / %d\n', ...
    sum(raw_exit(pga_rows)==0), sum(raw_exit(pga_rows)==-1));
fprintf('PG residual min/median/max: %.3e / %.3e / %.3e\n', ...
    min(raw_pg(pga_rows)), median(raw_pg(pga_rows)), max(raw_pg(pga_rows)));

if nb_rec > 0
    T_nb = table(nb_ch(1:nb_rec),nb_solver(1:nb_rec),nb_family(1:nb_rec), ...
        nb_obj(1:nb_rec),nb_relgap(1:nb_rec),nb_power(1:nb_rec), ...
        nb_is_degen(1:nb_rec), ...
        'VariableNames',{'channel','solver','found_by_family', ...
        'basin_obj','rel_gap_from_best','final_power','is_degenerate'});
    writetable(T_nb,'adversarial_new_basins_multisolver_corrected.csv');

    n_feas  = sum(~nb_is_degen(1:nb_rec));
    n_degen = sum( nb_is_degen(1:nb_rec));
    fprintf('\n*** %d material alternative basin(s): %d feasible, %d degenerate ***\n', ...
        nb_rec, n_feas, n_degen);
    disp(T_nb);
else
    writetable(table(),'adversarial_new_basins_multisolver_corrected.csv');
    fprintf('\n*** No material alternative basins found under any solver. ***\n');
end

fprintf('\nFamily occupancy per solver:\n');
for si = 1:nSolvers
    sname = solver_names{si};
    mask_s = (raw_solver == sname);
    fprintf('\n  %s\n', sname);
    for fam = unique(raw_family(mask_s))'
        m = mask_s & (raw_family == fam);
        fprintf('    %-24s n=%4d  same_mrt=%.3f  mean_obj=%.2f\n', ...
            fam, sum(m), mean(raw_is_mrt(m)), mean(raw_obj(m)));
    end
end

% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function [s_fin, info, flog] = run_solver(sname, s0, h, cfg)
    s0 = project_nonneg_l2ball(s0(:).', cfg.P_T);
    switch sname
        case 'SCP_QCLP'
            [s_fin, info] = solver_scpqclp(h, s0, cfg.P_T, cfg.c, ...
                cfg.cos_term, cfg.Q, cfg.scpOpts);
            s_fin = s_fin(:).';
        case 'PGA'
            [s_fin, info] = solver_pga(h, s0, cfg.P_T, cfg.c, ...
                cfg.cos_term, cfg.Q, cfg.pgaOpts);
            s_fin = s_fin(:).';
        case 'SQP'
            [s_fin, info] = sqp_amplitude_solver_logobj(s0(:), h, cfg.P_T, ...
                cfg.R_s, cfg.eta, cfg.V_0, cfg.cos_term, cfg.qpOpt, cfg.sqp);
            s_fin = s_fin(:).';
        otherwise
            error('Unknown solver: %s', sname);
    end
    flog = logmeanexp_obj(h, s_fin, cfg.c, cfg.cos_term);
end

% -------------------------------------------------------------------------
% Adversarial start generation — completely solver-neutral.
% Basin-hop uses random feasible points + perturbation (no SCP step).
% -------------------------------------------------------------------------
function [S0, fam_names] = gen_adversarial(h, cfg)
    N = cfg.N;
    P_T = cfg.P_T;
    S0 = [];
    fam_names = {};

    s_mrt = sqrt(P_T) * (h(:).' / norm(h));

    % 1) Unit basis
    for i = 1:N
        s = zeros(1,N);
        s(i) = sqrt(P_T);
        S0 = [S0; s];
        fam_names{end+1} = 'unit_basis';
    end

    % 2) Anti-MRT
    h_inv = 1 ./ max(h, 1e-12);
    s_anti = normalize_nn(h_inv, P_T);
    S0 = [S0; s_anti];
    fam_names{end+1} = 'anti_mrt';
    for k = 1:5
        S0 = [S0; normalize_nn(s_anti .* exp(0.3*randn(1,N)), P_T)];
        fam_names{end+1} = 'anti_mrt_perturbed';
    end

    % 3) Antipodal
    raw_anti = max(-s_mrt, 0);
    if norm(raw_anti) > 1e-15
        S0 = [S0; normalize_nn(raw_anti, P_T)];
    else
        S0 = [S0; normalize_nn(double(h < median(sort(h))), P_T)];
    end
    fam_names{end+1} = 'antipodal';

    % 4) Two-channel splits
    pairs = nchoosek(1:N,2);
    if size(pairs,1) > 40
        pairs = pairs(randperm(size(pairs,1),40),:);
    end
    for k = 1:size(pairs,1)
        s = zeros(1,N);
        s(pairs(k,1)) = sqrt(P_T/2);
        s(pairs(k,2)) = sqrt(P_T/2);
        S0 = [S0; s];
        fam_names{end+1} = 'two_channel';
    end

    % 5) Worst-K
    [~, si] = sort(h);
    for K = [1,2,4,8]
        if K > N
            continue;
        end
        s = zeros(1,N);
        s(si(1:K)) = sqrt(P_T/K);
        S0 = [S0; s];
        fam_names{end+1} = sprintf('worst_%d',K);
    end

    % 6) Sobol quasi-random
    if exist('sobolset','file') == 2
        p = sobolset(N,'Skip',1e3,'Leap',1e2);
        pts = net(p,cfg.n_sobol);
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

    % 7) Gradient-opposition
    c_val = sqrt(2*cfg.R_s) / (cfg.eta*cfg.V_0);
    for k = 1:cfg.n_grad_oppose
        s_tmp = normalize_nn(abs(randn(1,N)), P_T);
        [~, grad] = logmeanexp_grad(h, s_tmp, c_val, cfg.cos_term);
        mrt_dir = s_mrt / norm(s_mrt);
        grad_orth = grad - (grad*mrt_dir')*mrt_dir;
        if norm(grad_orth) > 1e-12
            S0 = [S0; normalize_nn(s_tmp + 0.5*grad_orth/norm(grad_orth), P_T)];
        else
            S0 = [S0; normalize_nn(-grad + abs(min(-grad,0)), P_T)];
        end
        fam_names{end+1} = 'grad_oppose';
    end

    % 8) Basin-hop — solver-neutral: perturb random feasible point directly
    for k = 1:cfg.n_basin_hop
        s_base = normalize_nn(abs(randn(1,N)), P_T);
        sigma = cfg.hop_sigmas(randi(numel(cfg.hop_sigmas)));
        S0 = [S0; normalize_nn(s_base + sigma*randn(1,N), P_T)];
        fam_names{end+1} = 'basin_hop';
    end

    fam_names = fam_names(:);
end

function s = normalize_nn(raw, P_T)
    raw = max(raw, 0);
    nr = norm(raw);
    if nr <= 1e-15
        s = sqrt(P_T/numel(raw)) * ones(1,numel(raw));
    else
        s = sqrt(P_T) * raw / nr;
    end
end

function basin_ids = cluster_endpoints(S, objs, P_T, obj_tol, dist_tol)
    n = size(S,1);
    basin_ids = zeros(n,1);
    rep_idx   = zeros(n,1);
    nBasins   = 0;

    for i = 1:n
        assigned = false;
        for b = 1:nBasins
            r = rep_idx(b);
            relgap = abs(objs(i) - objs(r)) / max(abs(objs(r)), 1e-12);
            dist   = norm(S(i,:) - S(r,:)) / max(sqrt(P_T), 1e-12);
            if relgap <= obj_tol && dist <= dist_tol
                basin_ids(i) = b;
                assigned = true;
                break;
            end
        end
        if ~assigned
            nBasins = nBasins + 1;
            rep_idx(nBasins) = i;
            basin_ids(i) = nBasins;
        end
    end
end

function s_proj = project_nonneg_l2ball(s, P)
    u = max(s,0);
    pwr = sum(u.^2);
    if pwr > P && pwr > 0
        s_proj = sqrt(P/pwr) * u;
    else
        s_proj = u;
    end
end

% =========================================================================
% VALIDATED SCP-QCLP — copied verbatim from structural_analysis_multisolver.m
% Stopping: fp_residual <= eps_fp AND rel_logf <= eps_log (dual criterion)
% =========================================================================
function [s_opt, info] = solver_scpqclp(h, s0, P_T, c, cos_term, Q, opts)
    s = project_nonneg_l2ball(s0, P_T);
    x         = c * ((s .* h) * cos_term);
    m         = max(x);
    logf_prev = m + log(mean(exp(x - m)));
    iter = 0;

    while iter < opts.maxIter
        w    = exp(x - max(x));
        beta = c * (h .* ((cos_term * w(:))' / Q));
        bn2  = sum(beta.^2);
        if bn2 < 1e-30
            s_new = s;
        else
            s_new = sqrt(P_T / bn2) * beta;
        end

        x_new    = c * ((s_new .* h) * cos_term);
        m_new    = max(x_new);
        logf_new = m_new + log(mean(exp(x_new - m_new)));

        rel_logf = abs(logf_new - logf_prev) / max(abs(logf_prev), 1e-12);
        fp_res   = norm(s_new - s) / max(norm(s), 1e-12);

        s = s_new;
        x = x_new;
        logf_prev = logf_new;
        iter = iter + 1;

        if rel_logf <= opts.eps_log && fp_res <= opts.eps_fp
            break;
        end
    end

    fp_res_final = norm(project_nonneg_l2ball(s + 0, P_T) - s) / max(norm(s), 1e-12);
    s_opt = s;
    info.iters    = iter;
    info.fp_res   = fp_res_final;
    info.logf     = logf_prev;
    info.pow_vio  = max(0, sum(s.^2) - P_T);
    info.min_s    = min(s);
    info.exitflag = 1;
end

% =========================================================================
% PGA — repaired function identical to corrected Step 1
% Stopping: projected gradient mapping norm <= eps_pg
% =========================================================================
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

% =========================================================================
% HELPERS — copied verbatim from structural_analysis_multisolver.m
% =========================================================================
function logf = logmeanexp_obj(h, s, c, cos_term)
    x    = c * ((s(:).' .* h(:).') * cos_term);
    m    = max(x);
    logf = m + log(mean(exp(x - m)));
end

function [logf, grad] = logmeanexp_grad(h, s, c, cos_term)
    h = h(:).';
    s = s(:).';
    [~, Q] = size(cos_term);
    x = c * ((s .* h) * cos_term);
    m = max(x);
    z = exp(x - m);
    Z = sum(z);
    logf = m + log(Z) - log(Q);
    w = z / Z;
    grad = c * (h .* ((cos_term * w(:)).'));
end

% =========================================================================
% VALIDATED SQP — copied verbatim from Waveform_Optimization_logsumSQP.m
%
% Key correctness properties:
%   - Power constraint is INEQUALITY: gradg'*d <= -g  (not equality)
%   - Every trial iterate projected onto {s>=0, ||s||^2<=P_T} before eval
%   - Full KKT residual (stationarity, primal feas, complementarity, dual feas)
%   - Powell-damped BFGS with positive-definite safeguard
% =========================================================================
function [s,info]=sqp_amplitude_solver_logobj(s0,h,P_T,R_s,eta,V_0,cos_term,qpOpt,opts)
    N = numel(s0);
    s = project_nonneg_l2ball(s0(:),P_T);

    merit = @(Fv,gv,sv) Fv + opts.merit_rho*max(0,gv) + opts.merit_rho*sum(max(0,-sv));
    B = opts.B0_scale * eye(N);

    [flog,gradflog] = f_grad_logexp(s.',h,R_s,eta,V_0,cos_term);
    F = -flog;
    gradF = -gradflog(:);

    g = sum(s.^2) - P_T;
    gradg = 2*s;

    lambda_pow = 0;
    nu_lb = zeros(N,1);

    phi_prev = merit(F,g,s);

    info.exitflag = 0;
    info.iters    = 0;
    info.kkt_res  = Inf;
    info.final_g  = g;
    info.final_Flog = -F;

    for it = 1:opts.maxIter
        info.iters = it;

        gradL_cur = gradF + lambda_pow*gradg - nu_lb;
        B_qp = 0.5*(B+B.') + opts.hess_reg*eye(N);

        % INEQUALITY power constraint: gradg'*d <= -g  (i.e. ||s+d||^2 <= P_T)
        % Non-negativity: -d <= s
        Aineq = [gradg.'; -eye(N)];
        bineq = [-g; s];

        [d,~,qpflag,~,lambdaQP] = quadprog(B_qp,gradF,Aineq,bineq,[],[],[],[],[],qpOpt);
        if qpflag <= 0 || isempty(d)
            info.exitflag = -1;
            break;
        end

        lam_pow_new = lambdaQP.ineqlin(1);
        nu_lb_new   = lambdaQP.ineqlin(2:end);
        model_dec   = gradF.'*d + 0.5*d.'*B_qp*d;

        alpha = opts.alpha0;
        accepted = false;
        for ls = 1:opts.lsMax
            s_trial = project_nonneg_l2ball(s + alpha*d, P_T);
            [flog_t,gradflog_t] = f_grad_logexp(s_trial.',h,R_s,eta,V_0,cos_term);
            F_t = -flog_t;
            g_t = sum(s_trial.^2) - P_T;

            if merit(F_t,g_t,s_trial) <= phi_prev - opts.armijo*alpha*max(abs(model_dec),1e-16)
                accepted = true;
                break;
            end
            alpha = alpha * opts.lsShrink;
        end

        if ~accepted
            info.exitflag = -2;
            break;
        end

        s_old = s;
        s = s_trial;
        F = F_t;
        gradF = -gradflog_t(:);
        g = g_t;
        gradg = 2*s;
        phi_prev = merit(F,g,s);
        lambda_pow = max(0,lam_pow_new);
        nu_lb      = max(0,nu_lb_new);

        % Powell-damped BFGS
        gradL_new = gradF + lambda_pow*gradg - nu_lb;
        p  = s - s_old;
        y  = gradL_new - gradL_cur;
        pn = norm(p);

        if pn > 1e-15
            Bp  = B*p;
            pBp = p.'*Bp;
            if pBp <= 0
                yp = y.'*p;
                if yp > 1e-12
                    B = (yp/(p.'*p))*eye(N);
                else
                    B = opts.B0_scale*eye(N);
                end
            else
                yp = y.'*p;
                if yp < 0.2*pBp
                    theta = (0.8*pBp)/(pBp-yp);
                    y = theta*y + (1-theta)*Bp;
                    yp = y.'*p;
                end
                if yp > 1e-12
                    B = B - (Bp*Bp.')/pBp + (y*y.')/yp;
                end
            end
        end

        % Full KKT residual
        kkt_res = max([norm(gradL_new,Inf), max(0,g), max(0,-min(s)), ...
                       abs(lambda_pow*g), norm(min(s,nu_lb),Inf), ...
                       max(0,-lambda_pow), max(0,-min(nu_lb))]);
        info.kkt_res = kkt_res;

        if kkt_res <= opts.tolKKT
            info.exitflag = 2;
            break;
        end
        if pn <= opts.tolStep * max(1,norm(s))
            info.exitflag = 1;
            break;
        end
    end

    if info.exitflag == 0
        info.exitflag = 3;
    end
    info.final_Flog = -F;
    info.final_g    = g;
    s = s(:).';
end

function [flog,gradflog] = f_grad_logexp(s,h,R_s,eta,V_0,cos_term)
    s = s(:).';
    h = h(:).';
    [~,Q] = size(cos_term);

    c  = sqrt(2*R_s)/(eta*V_0);
    cy = c*((s.*h)*cos_term);
    m  = max(cy);
    zs = exp(cy-m);
    Z  = sum(zs);

    flog = m + log(Z) - log(Q);
    gradflog = c*(h(:).*(cos_term*(zs/Z)'));
end