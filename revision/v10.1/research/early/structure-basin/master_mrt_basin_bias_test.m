% =========================================================================
% master_mrt_basin_bias_test_fixedsqp.m
%
% Checks whether MRT initialization is basin-biased by comparing basin
% occupancy across multiple initialization families and multiple solvers:
%   1) exact stabilized SCP-QCLP update
%   2) PGA (projected gradient ascent)
%   3) practical SQP (quadprog-based) -- FIXED VERSION
%
% Outputs:
%   basin_bias_raw_runs.csv
%   basin_bias_channel_solver_summary.csv
%   basin_bias_family_summary.csv
%
% Notes:
% - This is a one-file, copy-pasteable script.
% - Uses a common stable log-mean-exp objective evaluator for all solvers.
% - The SCP-QCLP block below matches your stabilized update structure.
% - The only substantive change from the previous version is the FIXED SQP:
%   every accepted SQP iterate is projected onto {s>=0, ||s||^2<=P_T}
%   before evaluation, preventing infeasible objective inflation.
% =========================================================================

clear; clc; rng(1);

%% ========================= USER SETTINGS =========================
cfg = struct();

% System
cfg.f_c = 915e6;
cfg.N   = 16;
cfg.B   = [910e6, 920e6];
cfg.Delta_f = (cfg.B(2) - cfg.B(1)) / cfg.N;
cfg.f       = cfg.B(1) + cfg.Delta_f : cfg.Delta_f : cfg.B(2);
cfg.omega   = 2*pi*cfg.f;
cfg.T       = 1/cfg.Delta_f;

% Fairness-critical params (keep same for all solvers)
cfg.P_T = 1;                 % <-- change to 10 if you want that regime
cfg.R_s = 50;
cfg.V_0 = 25.86e-3;
cfg.eta = 1.05;

% Channel sampling
cfg.NumChannels = 20;        % start small; increase later
cfg.lb = 0.001;
cfg.ub = 0.5;

% Time discretization
cfg.Q = 2000;                % start small; increase later
cfg.Delta_t  = cfg.T / cfg.Q;
cfg.time_vec = (1:cfg.Q) * cfg.Delta_t;

% Phases
cfg.psi = zeros(1, cfg.N);
cfg.phi = -cfg.psi;

% Init-family counts
cfg.n_mrt_small = 5;
cfg.n_mrt_large = 5;
cfg.n_random    = 10;
cfg.n_sparse    = 5;
cfg.n_perm      = 5;

% Basin clustering thresholds
cfg.obj_tol  = 1e-4;         % relative objective gap threshold
cfg.dist_tol = 1e-2;         % normalized solution distance threshold

% SCP-QCLP settings
cfg.scp_epsilon = 1e-7;
cfg.scp_maxIter = 300;

% PGA settings
cfg.pga_epsilon = 1e-7;
cfg.pga_maxIter = 300;
cfg.alpha0      = 1e-3;
cfg.betaLS      = 0.5;
cfg.c1          = 1e-4;

% SQP settings
cfg.useSQP = (exist('quadprog','file') == 2);
cfg.sqp = struct();
cfg.sqp.maxIter    = 50;
cfg.sqp.tolStep    = 1e-7;
cfg.sqp.tolKKT     = 1e-6;
cfg.sqp.tolFeas    = 1e-8;
cfg.sqp.alpha0     = 1.0;
cfg.sqp.lsMax      = 20;
cfg.sqp.lsShrink   = 0.5;
cfg.sqp.armijo     = 1e-4;
cfg.sqp.merit_rho  = 50;
cfg.sqp.B0_scale   = 1.0;
cfg.sqp.bfgs_damp  = true;
cfg.sqp.hess_reg   = 1e-10;

if cfg.useSQP
    cfg.qpOpt = optimoptions('quadprog', ...
        'Display','off', ...
        'OptimalityTolerance', 1e-12, ...
        'ConstraintTolerance', 1e-12);
else
    warning('quadprog not found. SQP will be skipped.');
    cfg.qpOpt = [];
end

%% ========================= PRECOMPUTE =========================
args = cfg.omega' * cfg.time_vec + (cfg.psi + cfg.phi)';   % N x Q
cfg.cos_term = cos(args);                                  % N x Q
cfg.c = sqrt(2*cfg.R_s) / (cfg.eta * cfg.V_0);

% Channel samples (LHS if available, else uniform random)
if exist('lhsdesign','file') == 2
    h_samples = cfg.lb + (cfg.ub - cfg.lb) * lhsdesign(cfg.NumChannels, cfg.N);
else
    warning('lhsdesign not found. Falling back to uniform random sampling.');
    h_samples = cfg.lb + (cfg.ub - cfg.lb) * rand(cfg.NumChannels, cfg.N);
end

%% ========================= SOLVER LIST =========================
solver_names = {'SCP_QCLP', 'PGA'};
if cfg.useSQP
    solver_names{end+1} = 'SQP';
end
nSolvers = numel(solver_names);

%% ========================= STORAGE =========================
numStartsPerChannel = 2 + cfg.n_mrt_small + cfg.n_mrt_large + ...
                      cfg.n_random + cfg.n_sparse + cfg.n_perm;
maxRuns = cfg.NumChannels * numStartsPerChannel * nSolvers;

channel_idx_col = zeros(maxRuns,1);
solver_name_col = cell(maxRuns,1);
family_name_col = cell(maxRuns,1);
init_idx_col    = zeros(maxRuns,1);
iters_col       = zeros(maxRuns,1);
exitflag_col    = zeros(maxRuns,1);
final_obj_col   = zeros(maxRuns,1);
kkt_res_col     = NaN(maxRuns,1);
basin_id_col    = zeros(maxRuns,1);
same_as_mrt_col = zeros(maxRuns,1);

rec = 0;

% channel-solver summary
cs_channel_idx    = zeros(cfg.NumChannels * nSolvers, 1);
cs_solver_name    = cell(cfg.NumChannels * nSolvers, 1);
cs_num_runs       = zeros(cfg.NumChannels * nSolvers, 1);
cs_num_basins     = zeros(cfg.NumChannels * nSolvers, 1);
cs_mrt_basin_id   = zeros(cfg.NumChannels * nSolvers, 1);
cs_mrt_basin_mass = zeros(cfg.NumChannels * nSolvers, 1);
cs_dom_basin_id   = zeros(cfg.NumChannels * nSolvers, 1);
cs_dom_basin_mass = zeros(cfg.NumChannels * nSolvers, 1);

cs_rec = 0;

%% ========================= MAIN LOOP =========================
fprintf('Running %d channels, %d starts/channel, solvers: ', ...
    cfg.NumChannels, numStartsPerChannel);
fprintf('%s ', solver_names{:});
fprintf('\n\n');

for ch = 1:cfg.NumChannels
    h = h_samples(ch, :);

    [S0, family_names_this] = generate_init_families(h, cfg);

    for sidx = 1:nSolvers
        solver_name = solver_names{sidx};

        local_S      = zeros(size(S0,1), cfg.N);
        local_obj    = zeros(size(S0,1), 1);
        local_rec_ix = zeros(size(S0,1), 1);

        for j = 1:size(S0,1)
            s0 = S0(j,:);

            switch solver_name
                case 'SCP_QCLP'
                    [s_fin, info] = run_scp_qclp_exact_stable( ...
                        s0, h, cfg.P_T, cfg.c, cfg.cos_term, ...
                        cfg.scp_epsilon, cfg.scp_maxIter);

                    flog = eval_flog_common(cfg.c, h, s_fin, cfg.cos_term);
                    kkt  = NaN;

                case 'PGA'
                    [s_fin, info] = run_pga_logobj( ...
                        s0, h, cfg.P_T, cfg.c, cfg.cos_term, ...
                        cfg.pga_epsilon, cfg.pga_maxIter, ...
                        cfg.alpha0, cfg.betaLS, cfg.c1);

                    flog = eval_flog_common(cfg.c, h, s_fin, cfg.cos_term);
                    kkt  = NaN;

                case 'SQP'
                    [s_fin, info] = sqp_amplitude_solver_logobj_fixed( ...
                        s0(:), h, cfg.P_T, cfg.R_s, cfg.eta, cfg.V_0, ...
                        cfg.cos_term, cfg.qpOpt, cfg.sqp);

                    flog = eval_flog_common(cfg.c, h, s_fin(:).', cfg.cos_term);
                    kkt  = info.kkt_res;
            end

            rec = rec + 1;
            local_rec_ix(j) = rec;

            channel_idx_col(rec) = ch;
            solver_name_col{rec} = solver_name;
            family_name_col{rec} = family_names_this{j};
            init_idx_col(rec)    = j;
            iters_col(rec)       = info.iters;
            exitflag_col(rec)    = info.exitflag;
            final_obj_col(rec)   = flog;
            kkt_res_col(rec)     = kkt;

            local_S(j,:)   = s_fin(:).';
            local_obj(j)   = flog;
        end

        % Cluster endpoints into empirical basins for this channel+solver
        basin_ids = cluster_endpoints(local_S, local_obj, cfg.P_T, ...
                                      cfg.obj_tol, cfg.dist_tol);

        % Reference MRT basin
        mrt_idx = find(strcmp(family_names_this, 'mrt'), 1, 'first');
        if isempty(mrt_idx)
            error('MRT initialization not found in family list.');
        end
        mrt_basin_id = basin_ids(mrt_idx);
        same_as_mrt  = (basin_ids == mrt_basin_id);

        % Write basin results back to global storage
        for j = 1:numel(local_rec_ix)
            basin_id_col(local_rec_ix(j))    = basin_ids(j);
            same_as_mrt_col(local_rec_ix(j)) = same_as_mrt(j);
        end

        % Channel-solver summary
        cs_rec = cs_rec + 1;
        cs_channel_idx(cs_rec)  = ch;
        cs_solver_name{cs_rec}  = solver_name;
        cs_num_runs(cs_rec)     = numel(basin_ids);
        cs_num_basins(cs_rec)   = numel(unique(basin_ids));
        cs_mrt_basin_id(cs_rec) = mrt_basin_id;

        counts = accumarray(basin_ids, 1);
        cs_mrt_basin_mass(cs_rec) = counts(mrt_basin_id) / numel(basin_ids);

        [dom_mass, dom_id] = max(counts);
        cs_dom_basin_id(cs_rec)   = dom_id;
        cs_dom_basin_mass(cs_rec) = dom_mass / numel(basin_ids);
    end

    fprintf('Channel %d / %d complete\n', ch, cfg.NumChannels);
end

%% ========================= TRIM STORAGE =========================
channel_idx_col = channel_idx_col(1:rec);
solver_name_col = solver_name_col(1:rec);
family_name_col = family_name_col(1:rec);
init_idx_col    = init_idx_col(1:rec);
iters_col       = iters_col(1:rec);
exitflag_col    = exitflag_col(1:rec);
final_obj_col   = final_obj_col(1:rec);
kkt_res_col     = kkt_res_col(1:rec);
basin_id_col    = basin_id_col(1:rec);
same_as_mrt_col = same_as_mrt_col(1:rec);

cs_channel_idx    = cs_channel_idx(1:cs_rec);
cs_solver_name    = cs_solver_name(1:cs_rec);
cs_num_runs       = cs_num_runs(1:cs_rec);
cs_num_basins     = cs_num_basins(1:cs_rec);
cs_mrt_basin_id   = cs_mrt_basin_id(1:cs_rec);
cs_mrt_basin_mass = cs_mrt_basin_mass(1:cs_rec);
cs_dom_basin_id   = cs_dom_basin_id(1:cs_rec);
cs_dom_basin_mass = cs_dom_basin_mass(1:cs_rec);

%% ========================= SAVE RAW TABLE =========================
T_raw = table( ...
    channel_idx_col, ...
    string(solver_name_col), ...
    string(family_name_col), ...
    init_idx_col, ...
    iters_col, ...
    exitflag_col, ...
    final_obj_col, ...
    kkt_res_col, ...
    basin_id_col, ...
    same_as_mrt_col, ...
    'VariableNames', { ...
        'channel_idx', 'solver_name', 'family_name', 'init_idx', ...
        'iters', 'exitflag', 'final_obj', 'kkt_res', ...
        'basin_id', 'same_as_mrt_basin'});

writetable(T_raw, 'basin_bias_raw_runs.csv');

%% ========================= SAVE CHANNEL-SOLVER SUMMARY =========================
T_cs = table( ...
    cs_channel_idx, ...
    string(cs_solver_name), ...
    cs_num_runs, ...
    cs_num_basins, ...
    cs_mrt_basin_id, ...
    cs_mrt_basin_mass, ...
    cs_dom_basin_id, ...
    cs_dom_basin_mass, ...
    'VariableNames', { ...
        'channel_idx', 'solver_name', 'num_runs', 'num_basins', ...
        'mrt_basin_id', 'mrt_basin_mass', ...
        'dominant_basin_id', 'dominant_basin_mass'});

writetable(T_cs, 'basin_bias_channel_solver_summary.csv');

%% ========================= SAVE FAMILY SUMMARY =========================
allFamilies = unique(string(family_name_col));
allSolvers  = unique(string(solver_name_col));

rows = numel(allFamilies) * numel(allSolvers);
fs_solver_name      = strings(rows,1);
fs_family_name      = strings(rows,1);
fs_n_runs           = zeros(rows,1);
fs_mean_same_as_mrt = zeros(rows,1);
fs_mean_iters       = zeros(rows,1);
fs_mean_final_obj   = zeros(rows,1);

rr = 0;
for si = 1:numel(allSolvers)
    for fi = 1:numel(allFamilies)
        rr = rr + 1;
        mask = strcmp(string(solver_name_col), allSolvers(si)) & ...
               strcmp(string(family_name_col), allFamilies(fi));

        fs_solver_name(rr) = allSolvers(si);
        fs_family_name(rr) = allFamilies(fi);
        fs_n_runs(rr)      = sum(mask);

        if any(mask)
            fs_mean_same_as_mrt(rr) = mean(same_as_mrt_col(mask));
            fs_mean_iters(rr)       = mean(iters_col(mask));
            fs_mean_final_obj(rr)   = mean(final_obj_col(mask));
        else
            fs_mean_same_as_mrt(rr) = NaN;
            fs_mean_iters(rr)       = NaN;
            fs_mean_final_obj(rr)   = NaN;
        end
    end
end

T_fs = table( ...
    fs_solver_name, ...
    fs_family_name, ...
    fs_n_runs, ...
    fs_mean_same_as_mrt, ...
    fs_mean_iters, ...
    fs_mean_final_obj, ...
    'VariableNames', { ...
        'solver_name', 'family_name', 'n_runs', ...
        'prob_same_as_mrt_basin', 'mean_iters', 'mean_final_obj'});

writetable(T_fs, 'basin_bias_family_summary.csv');

%% ========================= PRINT QUICK SUMMARY =========================
fprintf('\nSaved:\n');
fprintf('  basin_bias_raw_runs.csv\n');
fprintf('  basin_bias_channel_solver_summary.csv\n');
fprintf('  basin_bias_family_summary.csv\n\n');

disp(T_fs);

% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function [S0, family_names] = generate_init_families(h, cfg)
    N   = cfg.N;
    P_T = cfg.P_T;

    S0 = [];
    family_names = {};

    % 1) Uniform
    s_uniform = sqrt(P_T/N) * ones(1, N);
    S0 = [S0; s_uniform];
    family_names{end+1,1} = 'uniform';

    % 2) Exact MRT
    s_mrt = sqrt(P_T) * (h(:).' / norm(h));
    S0 = [S0; s_mrt];
    family_names{end+1,1} = 'mrt';

    % 3) Small MRT perturbations
    for k = 1:cfg.n_mrt_small
        raw = s_mrt .* exp(0.10 * randn(1, N));
        s0  = normalize_nonneg_to_power(raw, P_T);
        S0 = [S0; s0];
        family_names{end+1,1} = 'mrt_small';
    end

    % 4) Large MRT perturbations
    for k = 1:cfg.n_mrt_large
        raw = s_mrt .* exp(0.50 * randn(1, N));
        s0  = normalize_nonneg_to_power(raw, P_T);
        S0 = [S0; s0];
        family_names{end+1,1} = 'mrt_large';
    end

    % 5) Random feasible positive starts
    for k = 1:cfg.n_random
        raw = abs(randn(1, N));
        s0  = normalize_nonneg_to_power(raw, P_T);
        S0 = [S0; s0];
        family_names{end+1,1} = 'random';
    end

    % 6) Sparse feasible starts
    for k = 1:cfg.n_sparse
        raw = zeros(1, N);
        nz = randperm(N, randi([1, max(2, ceil(N/4))]));
        raw(nz) = abs(randn(1, numel(nz)));
        s0 = normalize_nonneg_to_power(raw, P_T);
        S0 = [S0; s0];
        family_names{end+1,1} = 'sparse';
    end

    % 7) Permuted MRT starts
    for k = 1:cfg.n_perm
        raw = s_mrt(randperm(N));
        s0  = normalize_nonneg_to_power(raw, P_T);
        S0 = [S0; s0];
        family_names{end+1,1} = 'permuted_mrt';
    end
end

function s = normalize_nonneg_to_power(raw, P_T)
    raw = max(raw, 0);
    nr = norm(raw);
    if nr <= 1e-15
        s = sqrt(P_T/numel(raw)) * ones(1, numel(raw));
    else
        s = sqrt(P_T) * raw / nr;
    end
end

function basin_ids = cluster_endpoints(S, objs, P_T, obj_tol, dist_tol)
    n = size(S,1);
    basin_ids = zeros(n,1);
    rep_idx = zeros(n,1);
    nBasins = 0;

    for i = 1:n
        assigned = false;
        for b = 1:nBasins
            r = rep_idx(b);

            relgap = abs(objs(i) - objs(r)) / max(abs(objs(r)), 1e-12);
            dist   = norm(S(i,:) - S(r,:)) / max(sqrt(P_T), 1e-12);

            if (relgap <= obj_tol) && (dist <= dist_tol)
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

function flog = eval_flog_common(c, h, s, cos_term)
    h = h(:).';
    s = s(:).';
    Q = size(cos_term, 2);

    x = c * ((s .* h) * cos_term);
    m = max(x);
    flog = m + log(sum(exp(x - m))) - log(Q);
end

% -------------------------------------------------------------------------
% EXACT stabilized SCP-QCLP structure matching your code
% -------------------------------------------------------------------------
function [s, info] = run_scp_qclp_exact_stable(s0, h, P_T, c, cos_term, epsilon, maxIter)
    s = project_nonneg_l2ball(s0(:).', P_T);

    x = c * ((s .* h) * cos_term);
    m = max(x);
    logf_prev = m + log(mean(exp(x - m)));

    relchg = Inf;
    iter = 0;
    exitflag = 0;

    while (relchg > epsilon) && (iter < maxIter)
        x = c * ((s .* h) * cos_term);
        m = max(x);
        w = exp(x - m);

        beta = c * ( h .* ( (cos_term * w(:))' / size(cos_term, 2) ) );

        beta_norm2 = sum(beta.^2);
        if beta_norm2 <= 1e-30
            exitflag = -1;
            break;
        end

        s = sqrt(P_T / beta_norm2) * beta;

        x_new = c * ((s .* h) * cos_term);
        m2 = max(x_new);
        logf_new = m2 + log(mean(exp(x_new - m2)));

        relchg = abs(logf_new - logf_prev) / max(abs(logf_prev), 1e-12);
        logf_prev = logf_new;
        iter = iter + 1;
    end

    if exitflag == 0
        if iter >= maxIter
            exitflag = 2;
        else
            exitflag = 1;
        end
    end

    info.iters      = iter;
    info.exitflag   = exitflag;
    info.final_flog = logf_prev;
end

% -------------------------------------------------------------------------
% PGA
% -------------------------------------------------------------------------
function [s, info] = run_pga_logobj(s0, h, P_T, c, cos_term, epsilon, maxIter, alpha0, betaLS, c1)
    s = project_nonneg_l2ball(s0(:).', P_T);

    [f_prev, grad] = flog_and_grad_from_s(c, h, s, cos_term);

    rel_change = Inf;
    iter = 0;

    while (rel_change > epsilon) && (iter < maxIter)
        iter = iter + 1;

        grad_norm2 = sum(grad.^2);
        alpha = alpha0;

        while true
            s_trial = s + alpha * grad;
            s_trial = project_nonneg_l2ball(s_trial, P_T);

            [f_trial, grad_trial] = flog_and_grad_from_s(c, h, s_trial, cos_term);

            if f_trial >= f_prev + c1 * alpha * grad_norm2
                break;
            end

            alpha = alpha * betaLS;
            if alpha < 1e-16
                break;
            end
        end

        s = s_trial;
        grad = grad_trial;

        rel_change = abs(f_trial - f_prev) / max(abs(f_prev), 1e-12);
        f_prev = f_trial;
    end

    info.iters      = iter;
    info.exitflag   = 1;
    info.final_flog = f_prev;
end

function [f_log, grad] = flog_and_grad_from_s(c, h, s, cos_term)
    h = h(:).';
    s = s(:).';
    [~, Q] = size(cos_term);

    x = c * ((s .* h) * cos_term);
    m = max(x);
    z = exp(x - m);
    Z = sum(z);

    f_log = m + log(Z) - log(Q);
    w = z / Z;

    grad = c * (h .* ((cos_term * w(:))'));
end

function s_proj = project_nonneg_l2ball(s, P)
    u = max(s, 0);
    pwr = sum(u.^2);
    if pwr > P && pwr > 0
        s_proj = sqrt(P/pwr) * u;
    else
        s_proj = u;
    end
end

% -------------------------------------------------------------------------
% FIXED SQP
% -------------------------------------------------------------------------
function [s, info] = sqp_amplitude_solver_logobj_fixed(s0, h, P_T, R_s, eta, V_0, ...
                                                       cos_term, qpOpt, opts)

N = numel(s0);
s = project_nonneg_l2ball(s0(:), P_T);   % feasible column vector

merit = @(Fval, gval, sval) ...
    Fval + opts.merit_rho * max(0, gval) + opts.merit_rho * sum(max(0, -sval));

B = opts.B0_scale * eye(N);

[flog, gradflog] = f_grad_logexp_fixed(s.', h, R_s, eta, V_0, cos_term);
F     = -flog;
gradF = -gradflog(:);

g     = sum(s.^2) - P_T;
gradg = 2*s;

lambda_pow = 0;
nu_lb      = zeros(N,1);

phi_prev = merit(F, g, s);

info.exitflag    = 0;
info.iters       = 0;
info.kkt_res     = Inf;
info.final_g     = g;
info.final_flog  = -F;
info.final_power = sum(s.^2);

for it = 1:opts.maxIter
    info.iters = it;

    gradL_cur = gradF + lambda_pow * gradg - nu_lb;
    B_qp = 0.5 * (B + B.') + opts.hess_reg * eye(N);

    Aineq = [gradg.'; -eye(N)];
    bineq = [-g; s];

    [d, ~, exitflag_qp, ~, lambdaQP] = ...
        quadprog(B_qp, gradF, Aineq, bineq, [], [], [], [], [], qpOpt);

    if exitflag_qp <= 0 || isempty(d)
        info.exitflag = -1;
        break;
    end

    lam_pow_new = lambdaQP.ineqlin(1);
    nu_lb_new   = lambdaQP.ineqlin(2:end);

    model_decrease = gradF.' * d + 0.5 * d.' * B_qp * d;

    alpha    = opts.alpha0;
    accepted = false;

    for ls = 1:opts.lsMax
        s_raw = s + alpha * d;

        % CRITICAL FIX: project before evaluation
        s_trial = project_nonneg_l2ball(s_raw, P_T);

        [flog_trial, gradflog_trial] = ...
            f_grad_logexp_fixed(s_trial.', h, R_s, eta, V_0, cos_term);

        F_trial = -flog_trial;
        g_trial = sum(s_trial.^2) - P_T;

        phi_trial = merit(F_trial, g_trial, s_trial);

        if phi_trial <= phi_prev - opts.armijo * alpha * max(abs(model_decrease), 1e-16)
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

    s     = s_trial;
    F     = F_trial;
    gradF = -gradflog_trial(:);
    g     = g_trial;
    gradg = 2*s;

    phi_prev = phi_trial;

    lambda_pow = max(0, lam_pow_new);
    nu_lb      = max(0, nu_lb_new);

    gradL_new = gradF + lambda_pow * gradg - nu_lb;

    p = s - s_old;
    y = gradL_new - gradL_cur;

    pnorm = norm(p, 2);

    if pnorm > 1e-15
        if opts.bfgs_damp
            Bp  = B * p;
            pBp = p.' * Bp;

            if pBp <= 0
                yp_raw = y.' * p;
                if yp_raw > 1e-12
                    B = (yp_raw / (p.' * p)) * eye(N);
                else
                    B = opts.B0_scale * eye(N);
                end
            else
                yp = y.' * p;

                if yp < 0.2 * pBp
                    theta = (0.8 * pBp) / (pBp - yp);
                    y  = theta * y + (1 - theta) * Bp;
                    yp = y.' * p;
                end

                if yp > 1e-12
                    B = B - (Bp * Bp.') / pBp + (y * y.') / yp;
                end
            end
        else
            yp = y.' * p;
            if yp > 1e-12
                Bp  = B * p;
                pBp = p.' * Bp;
                if pBp > 1e-12
                    B = B - (Bp * Bp.') / pBp + (y * y.') / yp;
                end
            end
        end
    end

    kkt_stationarity = norm(gradL_new, Inf);
    kkt_primal_ineq  = max(0, g);
    kkt_primal_bound = max(0, -min(s));

    kkt_comp1 = abs(lambda_pow * g);
    kkt_comp2 = norm(min(s, nu_lb), Inf);

    kkt_dual_lambda = max(0, -lambda_pow);
    kkt_dual_nu     = max(0, -min(nu_lb));

    kkt_res = max([kkt_stationarity, ...
                   kkt_primal_ineq, ...
                   kkt_primal_bound, ...
                   kkt_comp1, ...
                   kkt_comp2, ...
                   kkt_dual_lambda, ...
                   kkt_dual_nu]);

    info.kkt_res = kkt_res;

    if kkt_res <= opts.tolKKT
        info.exitflag = 2;
        break;
    end

    if pnorm <= opts.tolStep * max(1, norm(s, 2))
        info.exitflag = 1;
        break;
    end
end

if info.exitflag == 0
    info.exitflag = 3;
end

info.final_flog  = -F;
info.final_g     = g;
info.final_power = sum(s.^2);
info.lambda_pow  = lambda_pow;

if g > opts.tolFeas
    warning('SQP final constraint violation g = %.3e', g);
end

end

function [flog, gradflog] = f_grad_logexp_fixed(s, h, R_s, eta, V_0, cos_term)
    s = s(:).';
    h = h(:).';
    [~, Q] = size(cos_term);

    c = sqrt(2*R_s) / (eta * V_0);

    y  = (s .* h) * cos_term;
    cy = c * y;

    m   = max(cy);
    z_s = exp(cy - m);
    Z   = sum(z_s);

    flog = m + log(Z) - log(Q);

    w = z_s / Z;
    gradflog = c * (h(:) .* (cos_term * w(:)));
end