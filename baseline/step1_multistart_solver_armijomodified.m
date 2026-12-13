% =========================================================================
% Structural_Analysis_MultiSolver.m
%
% Solver-agnostic structural analysis for rectenna-aware waveform
% optimization.  Three solvers are compared on identical problems:
%
%   (1) SCP-QCLP  — closed-form fixed-point update (log-sum-exp stable)
%   (2) PGA/PGD   — projected gradient ascent with Armijo line search
%   (3) SQP       — practical SQP with KKT-based stopping
%
% Three structural tests:
%   Test 1 — Multi-start solution concentration (per solver)
%   Test 2 — Fast-region timing: wall-clock time vs perturbation epsilon
%   Test 3 — Predictor scatter: time vs cos(s0,s*) and time vs Δlogf
%
% Stopping rules
%   SCP-QCLP : fp_residual ≤ eps_fp  AND  rel_logf ≤ eps_log  (dual)
%   PGA/PGD  : projected gradient mapping norm ≤ eps_pg
%   SQP      : KKT residual ≤ tol_kkt  (see solver for components)
%
% Reporting metrics (identical across solvers):
%   wall_time, final logf(s_end), power violation, min(s)
%
% NOTE: logf evaluated everywhere as m + log(mean(exp(x-m))), never
%       via direct exp, so no Inf / NaN can appear.
% =========================================================================

clear; clc; rng(1);

%% =========================================================
%% 0. SYSTEM PARAMETERS  (shared by all solvers)
%% =========================================================
N       = 16;
B       = [910e6, 920e6];
Delta_f = (B(2)-B(1)) / N;
T       = 1 / Delta_f;
f       = B(1)+Delta_f : Delta_f : B(2);
omega   = 2*pi*f;

P_T     = 1;                    % power constraint
R_s     = 50;
V_0     = 25.86e-3;             % thermal voltage [V]
eta     = 1.05;
c_exp   = sqrt(2*R_s)/(eta*V_0);   % exponent constant

psi = zeros(1,N);  phi = -psi;

Q        = 10000;
time_vec = (1:Q)*(T/Q);
cos_term = cos(omega'*time_vec + (psi+phi)');   % N x Q  (precomputed once)

%% =========================================================
%% 1. CHANNEL INSTANCES  (LHS, 36 x N)
%% =========================================================
NumChannels = 36;
lb = 0.001;  ub = 0.5;
rng(1);
h_matrix = lb + (ub-lb)*lhsdesign(NumChannels, N);   % 36 x 16

%% =========================================================
%% 2. GLOBAL SOLVER SETTINGS
%% =========================================================

% --- SCP-QCLP ---
scpOpts.eps_fp   = 1e-7;     % fixed-point residual threshold
scpOpts.eps_log  = 1e-7;     % relative logf change threshold
scpOpts.maxIter  = 500;

% --- PGA/PGD ---
pgaOpts.eps_pg   = 1e-6;     % projected-gradient mapping norm threshold
pgaOpts.maxIter  = 1000;
pgaOpts.alpha0   = 1e-3;     % initial step size
pgaOpts.betaLS   = 0.5;      % backtracking factor
pgaOpts.c1       = 1e-4;     % Armijo parameter

% --- SQP ---
sqpOpts.maxIter   = 100;
sqpOpts.tolStep   = 1e-7;
sqpOpts.tolKKT    = 1e-6;
sqpOpts.tolFeas   = 1e-8;
sqpOpts.alpha0    = 1.0;
sqpOpts.lsMax     = 20;
sqpOpts.lsShrink  = 0.5;
sqpOpts.armijo    = 1e-4;
sqpOpts.merit_rho = 50;
sqpOpts.B0_scale  = 1.0;
sqpOpts.bfgs_damp = true;
sqpOpts.hess_reg  = 1e-10;

qpOpt = optimoptions('quadprog', ...
    'Display','off', ...
    'OptimalityTolerance',  1e-12, ...
    'ConstraintTolerance',  1e-12);

%% =========================================================
%% 3. TEST 1 — MULTI-START SOLUTION CONCENTRATION
%% =========================================================
NumRestarts = 20;     % random feasible inits per channel

solverNames = {'SCP-QCLP','PGA','SQP'};
nSolvers    = numel(solverNames);

% Pre-allocate: (NumChannels x nSolvers)
T1_cos_mean = zeros(NumChannels, nSolvers);
T1_cos_min  = zeros(NumChannels, nSolvers);
T1_logf_std = zeros(NumChannels, nSolvers);
T1_PGA_info = cell(NumChannels, NumRestarts);  % PGA endpoint diagnostics

fprintf('=== Test 1: Multi-start concentration ===\n');

for iCh = 1:NumChannels
    h = h_matrix(iCh,:);

    for iSol = 1:nSolvers
        S_ms    = zeros(NumRestarts, N);
        logF_ms = zeros(NumRestarts, 1);

        for r = 1:NumRestarts
            s0 = random_feasible_s(N, P_T);

            switch iSol
                case 1   % SCP-QCLP
                    [sr, ~] = solver_scpqclp(h, s0, P_T, c_exp, cos_term, Q, scpOpts);
                case 2   % PGA
                    [sr, pga_info] = solver_pga(h, s0, P_T, c_exp, cos_term, Q, pgaOpts);
                    T1_PGA_info{iCh, r} = pga_info;
                case 3   % SQP
                    [sr, ~] = solver_sqp(h, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, sqpOpts);
            end

            S_ms(r,:)   = sr;
            logF_ms(r)  = logmeanexp_obj(h, sr, c_exp, cos_term);
        end

        % cosine to mean solution
        s_mean      = mean(S_ms, 1);
        cos_to_mean = zeros(NumRestarts,1);
        for r = 1:NumRestarts
            cos_to_mean(r) = cosine_sim(S_ms(r,:), s_mean);
        end

        T1_cos_mean(iCh, iSol) = mean(cos_to_mean);
        T1_cos_min(iCh,  iSol) = min(cos_to_mean);
        T1_logf_std(iCh, iSol) = std(logF_ms);
    end

    fprintf('  Ch %2d/%d done\n', iCh, NumChannels);
end

%% =========================================================
%% 4. TEST 2 — FAST REGION: WALL-CLOCK TIME vs EPSILON
%% =========================================================
eps_list   = linspace(0.001, 0.10, 20);
NumPerturb = 30;

% Storage: cell arrays, one per solver
nTrials = NumChannels * numel(eps_list) * NumPerturb;
T2_eps    = zeros(nTrials, 1);
T2_cos0   = zeros(nTrials, 1);
T2_logf_s = zeros(nTrials, 1);    % logf(s*) for reference
T2_time   = zeros(nTrials, nSolvers);
T2_logf   = zeros(nTrials, nSolvers);
T2_powvio = zeros(nTrials, nSolvers);
T2_mins   = zeros(nTrials, nSolvers);
T2_PGA_info = cell(nTrials, 1);  % PGA endpoint diagnostics

ptr = 0;

fprintf('\n=== Test 2: Fast-region timing ===\n');

for iCh = 1:NumChannels
    h = h_matrix(iCh,:);

    % Reference solution via SCP-QCLP
    s0_ref  = sqrt(P_T/N)*ones(1,N);
    [s_star, ~] = solver_scpqclp(h, s0_ref, P_T, c_exp, cos_term, Q, scpOpts);
    logf_star   = logmeanexp_obj(h, s_star, c_exp, cos_term);

    for ei = 1:numel(eps_list)
        epsp = eps_list(ei);

        for pp = 1:NumPerturb
            ptr = ptr + 1;

            % Perturb around s*
            s0 = s_star .* (1 + epsp * randn(1,N));
            s0 = project_nonneg_l2ball(s0, P_T);

            T2_eps(ptr)    = epsp;
            T2_cos0(ptr)   = cosine_sim(s0, s_star);
            T2_logf_s(ptr) = logf_star;

            % Run each solver and record time + metrics
            for iSol = 1:nSolvers
                tic;
                switch iSol
                    case 1
                        [se, ~] = solver_scpqclp(h, s0, P_T, c_exp, cos_term, Q, scpOpts);
                    case 2
                        [se, pga_info] = solver_pga(h, s0, P_T, c_exp, cos_term, Q, pgaOpts);
                        T2_PGA_info{ptr} = pga_info;
                    case 3
                        [se, ~] = solver_sqp(h, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, sqpOpts);
                end
                T2_time(ptr, iSol)   = toc;
                T2_logf(ptr, iSol)   = logmeanexp_obj(h, se, c_exp, cos_term);
                T2_powvio(ptr, iSol) = max(0, sum(se.^2) - P_T);
                T2_mins(ptr, iSol)   = min(se);
            end
        end
    end

    fprintf('  Ch %2d/%d done\n', iCh, NumChannels);
end

% Trim to actual size
T2_eps    = T2_eps(1:ptr);
T2_cos0   = T2_cos0(1:ptr);
T2_logf_s = T2_logf_s(1:ptr);
T2_time   = T2_time(1:ptr,:);
T2_logf   = T2_logf(1:ptr,:);
T2_powvio = T2_powvio(1:ptr,:);
T2_mins   = T2_mins(1:ptr,:);

%% =========================================================
%% 5. TEST 3 — PREDICTOR SCATTER
%% =========================================================
% Compute log-objective gap from reference
T3_logf_gap = T2_logf_s - T2_logf(:,1);   % using SCP logf as reference gap base

fprintf('\n=== Test 3: Predictor correlations ===\n');
for iSol = 1:nSolvers
    cc = corr(T2_cos0,     T2_time(:,iSol), 'Type','Spearman');
    cg = corr(T3_logf_gap, T2_time(:,iSol), 'Type','Spearman');
    fprintf('  %s: rho(time,cos0)=%.3f  rho(time,logGap)=%.3f\n', ...
        solverNames{iSol}, cc, cg);
end

%% =========================================================
%% 6. PLOTS
%% =========================================================

colors  = [0.22 0.49 0.72;   % blue  — SCP-QCLP
           0.30 0.69 0.29;   % green — PGA
           0.89 0.10 0.11];  % red   — SQP
markers = {'o','^','s'};
lw = 1.5;
fs_ax  = 11;
fs_ttl = 12;

%% ------ Figure 1: Test 1 — cos_mean per solver ---------
figure('Name','Test1_CosMean','Color','w','Position',[50 50 820 340]);
for iSol = 1:nSolvers
    subplot(1,3,iSol);
    plot(1:NumChannels, T1_cos_mean(:,iSol), ...
        [markers{iSol} '-'], 'Color', colors(iSol,:), 'LineWidth', lw);
    hold on;
    plot(1:NumChannels, T1_cos_min(:,iSol), ...
        [markers{iSol} '--'], 'Color', colors(iSol,:)*0.7, 'LineWidth', lw);
    hold off;
    grid on;
    xlabel('Channel index', 'FontSize', fs_ax);
    ylabel('Cosine similarity to mean solution', 'FontSize', fs_ax);
    title(sprintf('%s: Multi-start concentration', solverNames{iSol}), ...
        'FontSize', fs_ttl);
    legend('Mean cosine','Min cosine','Location','SouthEast','FontSize',9);
    ylim([0.98 1.001]);
    xlim([1 NumChannels]);
end

%% ------ Figure 2: Test 1 — std(logf) per solver ----------
figure('Name','Test1_StdLogf','Color','w','Position',[50 420 820 320]);
hold on;
for iSol = 1:nSolvers
    plot(1:NumChannels, T1_logf_std(:,iSol), ...
        [markers{iSol} '-'], 'Color', colors(iSol,:), 'LineWidth', lw);
end
hold off; grid on;
xlabel('Channel index', 'FontSize', fs_ax);
ylabel('std( log f ) across restarts', 'FontSize', fs_ax);
title('Multi-start objective spread (log-domain)', 'FontSize', fs_ttl);
legend(solverNames, 'Location','Best','FontSize',10);
xlim([1 NumChannels]);

%% ------ Figure 3: Test 2 — median wall-clock time vs epsilon ---------
eps_unique = unique(T2_eps);
nEps = numel(eps_unique);
T_med = zeros(nEps, nSolvers);
T_p95 = zeros(nEps, nSolvers);

for ei = 1:nEps
    idx = (T2_eps == eps_unique(ei));
    for iSol = 1:nSolvers
        vals = T2_time(idx, iSol);
        T_med(ei, iSol) = median(vals);
        T_p95(ei, iSol) = prctile(vals, 95);
    end
end

figure('Name','Test2_TimeVsEps','Color','w','Position',[50 50 760 340]);
subplot(1,2,1);
hold on;
for iSol = 1:nSolvers
    semilogy(eps_unique, T_med(:,iSol), ...
        [markers{iSol} '-'], 'Color', colors(iSol,:), 'LineWidth', lw);
end
hold off; grid on;
xlabel('Perturbation level \epsilon', 'FontSize', fs_ax);
ylabel('Median wall-clock time [s]', 'FontSize', fs_ax);
title('Median solver time vs \epsilon', 'FontSize', fs_ttl);
legend(solverNames, 'Location','Best','FontSize',10);

subplot(1,2,2);
hold on;
for iSol = 1:nSolvers
    semilogy(eps_unique, T_p95(:,iSol), ...
        [markers{iSol} '--'], 'Color', colors(iSol,:), 'LineWidth', lw);
end
hold off; grid on;
xlabel('Perturbation level \epsilon', 'FontSize', fs_ax);
ylabel('95th-pct wall-clock time [s]', 'FontSize', fs_ax);
title('95th-pct solver time vs \epsilon', 'FontSize', fs_ttl);
legend(solverNames, 'Location','Best','FontSize',10);

%% ------ Figure 4: Test 2 — heatmap T_95 over (eps, cos0) --------
NumCosBins  = 16;
cos_lo = 0.990;
cos_edges   = linspace(cos_lo, 1.0, NumCosBins+1);
cos_centers = 0.5*(cos_edges(1:end-1)+cos_edges(2:end));

% Build bin indices
eps_binidx = zeros(size(T2_eps));
for ei = 1:nEps
    eps_binidx(T2_eps == eps_unique(ei)) = ei;
end
cos_binidx = zeros(size(T2_cos0));
for ic = 1:NumCosBins
    cos_binidx(T2_cos0 >= cos_edges(ic) & T2_cos0 < cos_edges(ic+1)) = ic;
end
valid = (eps_binidx > 0) & (cos_binidx > 0);

figure('Name','Test2_Heatmaps','Color','w','Position',[50 50 1100 320]);
for iSol = 1:nSolvers
    T_p95_map = nan(nEps, NumCosBins);
    N_map     = zeros(nEps, NumCosBins);
    for ei = 1:nEps
        for ic = 1:NumCosBins
            idx = valid & (eps_binidx==ei) & (cos_binidx==ic);
            vals = T2_time(idx, iSol);
            N_map(ei,ic) = numel(vals);
            if numel(vals) >= 3
                T_p95_map(ei,ic) = prctile(vals*1e3, 95);   % ms
            end
        end
    end

    subplot(1,3,iSol);
    hI = imagesc(cos_centers, eps_unique, T_p95_map);
    set(gca,'YDir','normal');
    set(hI,'AlphaData', double(~isnan(T_p95_map)));
    colormap(parula); cb = colorbar;
    ylabel(cb, 'T_{95} [ms]', 'FontSize', fs_ax);
    xlabel('cos(s_0, s^*)', 'FontSize', fs_ax);
    ylabel('\epsilon', 'FontSize', fs_ax);
    title(sprintf('%s: T_{95}(\\epsilon, cos_0)', solverNames{iSol}), ...
        'FontSize', fs_ttl);
end

%% ------ Figure 5: Test 3 — scatter time vs cos0 ----------------
figure('Name','Test3_ScatterCos','Color','w','Position',[50 50 1100 320]);
for iSol = 1:nSolvers
    subplot(1,3,iSol);
    scatter(T2_cos0, T2_time(:,iSol)*1e3, 6, colors(iSol,:), 'filled', ...
        'MarkerFaceAlpha', 0.3);
    grid on;
    xlabel('cos(s_0, s^*)', 'FontSize', fs_ax);
    ylabel('Wall-clock time [ms]', 'FontSize', fs_ax);
    rho = corr(T2_cos0, T2_time(:,iSol), 'Type','Spearman');
    title(sprintf('%s  (\\rho=%.3f)', solverNames{iSol}, rho), ...
        'FontSize', fs_ttl);
end

%% ------ Figure 6: Test 3 — scatter time vs logf gap ----------------
figure('Name','Test3_ScatterGap','Color','w','Position',[50 420 1100 320]);
for iSol = 1:nSolvers
    subplot(1,3,iSol);
    scatter(T3_logf_gap, T2_time(:,iSol)*1e3, 6, colors(iSol,:), 'filled', ...
        'MarkerFaceAlpha', 0.3);
    grid on;
    xlabel('\Delta logf = logf(s^*) - logf(s_0)', 'FontSize', fs_ax);
    ylabel('Wall-clock time [ms]', 'FontSize', fs_ax);
    rho = corr(T3_logf_gap, T2_time(:,iSol), 'Type','Spearman');
    title(sprintf('%s  (\\rho=%.3f)', solverNames{iSol}, rho), ...
        'FontSize', fs_ttl);
end

% Keep every returned endpoint in the existing plots; report PGA status separately.
for pga_test = 1:2
    if pga_test == 1
        pga_runs = T1_PGA_info(:);
    else
        pga_runs = T2_PGA_info(1:ptr);
    end
    pga_flags = cellfun(@(run) run.exitflag, pga_runs);
    fprintf('\nPGA Test %d: %d stationary, %d iteration limits, %d line-search failures.\n', ...
        pga_test, sum(pga_flags == 1), sum(pga_flags == 0), sum(pga_flags == -1));
end

fprintf('\nAll tests and plots complete.\n');

%% =========================================================================
%% LOCAL FUNCTIONS
%% =========================================================================

% -------------------------------------------------------------------------
% Stable log-mean-exp objective
%   logf(s) = m + log(mean(exp(x-m))),  x_q = c*((s.*h)*cos_term(:,q))
% -------------------------------------------------------------------------
function logf = logmeanexp_obj(h, s, c, cos_term)
    x    = c * ((s(:).' .* h(:).') * cos_term);   % 1xQ
    m    = max(x);
    logf = m + log(mean(exp(x - m)));
end

% -------------------------------------------------------------------------
% Stable logf + gradient
%   grad_n = c * h_n * mean_q( w_q * cos_term(n,q) )
%   w_q = softmax weights = exp(x_q-m)/sum(exp(x_j-m))
% -------------------------------------------------------------------------
function [logf, grad] = logmeanexp_grad(h, s, c, cos_term)
    h = h(:).';  s = s(:).';
    [~, Q] = size(cos_term);
    x    = c * ((s .* h) * cos_term);      % 1xQ
    m    = max(x);
    z    = exp(x - m);
    Z    = sum(z);
    logf = m + log(Z) - log(Q);
    w    = z / Z;                           % softmax weights 1xQ
    grad = c * (h .* ((cos_term * w(:)).')); % 1xN
end

% -------------------------------------------------------------------------
% Project onto {s >= 0, ||s||^2 <= P}
% -------------------------------------------------------------------------
function s_proj = project_nonneg_l2ball(s, P)
    u   = max(s, 0);
    pwr = sum(u.^2);
    if pwr > P && pwr > 0
        s_proj = sqrt(P/pwr) * u;
    else
        s_proj = u;
    end
end

% -------------------------------------------------------------------------
% Random feasible initialisation
% -------------------------------------------------------------------------
function s = random_feasible_s(N, P_T)
    v   = abs(randn(1,N));
    nv2 = sum(v.^2);
    if nv2 < 1e-30
        s = sqrt(P_T/N)*ones(1,N);
    else
        s = sqrt(P_T/nv2)*v;
    end
end

% -------------------------------------------------------------------------
% Cosine similarity (safe)
% -------------------------------------------------------------------------
function cs = cosine_sim(a, b)
    na = norm(a);  nb = norm(b);
    if na < 1e-30 || nb < 1e-30
        cs = 0;
    else
        cs = dot(a,b)/(na*nb);
    end
end

% =========================================================================
% SOLVER 1: SCP-QCLP
%   Dual stopping: fp_residual <= eps_fp  AND  rel logf <= eps_log
%   Returns: s_opt, info struct
%   info fields: iters, fp_res, logf, pow_vio, min_s
% =========================================================================
function [s_opt, info] = solver_scpqclp(h, s0, P_T, c, cos_term, Q, opts)
    s = project_nonneg_l2ball(s0, P_T);

    x         = c * ((s .* h) * cos_term);
    m         = max(x);
    logf_prev = m + log(mean(exp(x - m)));

    iter         = 0;
    fp_res_final = Inf;

    while iter < opts.maxIter
        % Shifted-exp weights (exp(m) cancels in normalization)
        w    = exp(x - max(x));                              % 1xQ
        beta = c * (h .* ((cos_term * w(:))' / Q));         % 1xN

        bn2 = sum(beta.^2);
        if bn2 < 1e-30
            s_new = s;
        else
            s_new = sqrt(P_T / bn2) * beta;
        end

        % Update x and logf
        x_new    = c * ((s_new .* h) * cos_term);
        m_new    = max(x_new);
        logf_new = m_new + log(mean(exp(x_new - m_new)));

        rel_logf = abs(logf_new - logf_prev) / max(abs(logf_prev), 1e-12);
        fp_res   = norm(s_new - s) / max(norm(s), 1e-12);

        s         = s_new;
        x         = x_new;
        logf_prev = logf_new;
        iter      = iter + 1;

        % Dual stopping criterion
        if rel_logf <= opts.eps_log && fp_res <= opts.eps_fp
            break;
        end
    end

    fp_res_final = norm(project_nonneg_l2ball( ...
        s + 0, P_T) - s) / max(norm(s), 1e-12);   % final fp_res

    s_opt       = s;
    info.iters  = iter;
    info.fp_res = fp_res_final;
    info.logf   = logf_prev;
    info.pow_vio= max(0, sum(s.^2) - P_T);
    info.min_s  = min(s);
end

% =========================================================================
% SOLVER 2: PGA/PGD (Projected Gradient Ascent, Armijo line search)
%   Stopping: projected gradient mapping norm ||g_C(s)|| <= eps_pg
%     g_C(s) = (s - Proj(s + alpha*grad)) / alpha
%   Returns: s_opt, info struct
%   info fields: iters, pg_norm, logf, pow_vio, min_s,
%                converged, stop_reason, exitflag
%   Stationarity uses a fixed reference step opts.alpha0.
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
% SOLVER 3: SQP (practical SQP with PD-BFGS, KKT stopping)
%   Stopping: full KKT residual <= tol_kkt
%   KKT components reported:
%     (a) stationarity:   ||gradF + lambda*gradg - nu||_inf
%     (b) primal ineq:    max(0, g)  where g = ||s||^2 - P_T
%     (c) primal bound:   max(0, -min(s))
%     (d) complementarity power:  |lambda * g|
%     (e) complementarity bound:  ||min(s, nu)||_inf
%     (f) dual feasibility: max(0,-lambda), max(0,-min(nu))
%   Returns: s_opt, info struct
%   info fields: iters, kkt_res, exitflag, logf, pow_vio, min_s
% =========================================================================
function [s_opt, info] = solver_sqp(h, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, opts)

    N  = numel(s0);
    c  = sqrt(2*R_s)/(eta*V_0);
    s  = project_nonneg_l2ball(s0(:), P_T);

    merit_fn = @(Fv, gv, sv) ...
        Fv + opts.merit_rho*max(0,gv) + opts.merit_rho*sum(max(0,-sv));

    B       = opts.B0_scale * eye(N);
    [flog, gflog] = logmeanexp_grad(h, s.', c, cos_term);
    F       = -flog;
    gradF   = -gflog(:);
    g       = sum(s.^2) - P_T;
    gradg   = 2*s;
    lambda_pow = 0;
    nu_lb      = zeros(N,1);
    phi_prev   = merit_fn(F, g, s);

    info.exitflag = 0;
    info.iters    = 0;
    info.kkt_res  = Inf;
    info.final_g  = g;

    for it = 1:opts.maxIter
        info.iters = it;
        gradL_cur  = gradF + lambda_pow*gradg - nu_lb;

        B_qp  = 0.5*(B + B.') + opts.hess_reg*eye(N);
        Aineq = [gradg.'; -eye(N)];
        bineq = [-g; s];

        [d, ~, exitflag_qp, ~, lambdaQP] = ...
            quadprog(B_qp, gradF, Aineq, bineq, [], [], [], [], [], qpOpt);

        if exitflag_qp <= 0 || isempty(d)
            info.exitflag = -1;  break;
        end

        lam_new = lambdaQP.ineqlin(1);
        nu_new  = lambdaQP.ineqlin(2:end);

        model_dec = gradF.'*d + 0.5*d.'*B_qp*d;
        alpha     = opts.alpha0;
        accepted  = false;

        for ls = 1:opts.lsMax
            s_raw   = s + alpha*d;
            s_trial = project_nonneg_l2ball(s_raw, P_T);

            [flt, gflt] = logmeanexp_grad(h, s_trial.', c, cos_term);
            F_trial = -flt;
            g_trial = sum(s_trial.^2) - P_T;
            phi_t   = merit_fn(F_trial, g_trial, s_trial);

            if phi_t <= phi_prev - opts.armijo*alpha*max(abs(model_dec),1e-16)
                accepted = true;  break;
            end
            alpha = alpha * opts.lsShrink;
        end

        if ~accepted
            info.exitflag = -2;  break;
        end

        s_old   = s;
        s       = s_trial;
        F       = F_trial;
        gradF   = -gflt(:);
        g       = g_trial;
        gradg   = 2*s;
        phi_prev= phi_t;
        lambda_pow = max(0, lam_new);
        nu_lb      = max(0, nu_new);

        gradL_new = gradF + lambda_pow*gradg - nu_lb;
        p = s - s_old;
        y = gradL_new - gradL_cur;
        pnorm = norm(p);

        if pnorm > 1e-15
            Bp  = B*p;  pBp = p.'*Bp;
            if opts.bfgs_damp && pBp > 0
                yp = y.'*p;
                if yp < 0.2*pBp
                    theta = (0.8*pBp)/(pBp-yp);
                    y  = theta*y + (1-theta)*Bp;
                    yp = y.'*p;
                end
                if yp > 1e-12
                    B = B - (Bp*Bp.')/pBp + (y*y.')/yp;
                end
            elseif ~opts.bfgs_damp
                yp = y.'*p;
                if yp > 1e-12 && pBp > 1e-12
                    B = B - (Bp*Bp.')/pBp + (y*y.')/yp;
                end
            end
        end

        % Full KKT residual (6 components, see header)
        kkt_res = max([ norm(gradL_new,Inf), ...
                        max(0,g), ...
                        max(0,-min(s)), ...
                        abs(lambda_pow*g), ...
                        norm(min(s,nu_lb),Inf), ...
                        max(0,-lambda_pow), ...
                        max(0,-min(nu_lb)) ]);
        info.kkt_res = kkt_res;

        if kkt_res <= opts.tolKKT
            info.exitflag = 2;  break;
        end
        if pnorm <= opts.tolStep*max(1, norm(s))
            info.exitflag = 1;  break;
        end
    end

    if info.exitflag == 0
        info.exitflag = 3;
    end

    s_opt       = s;
    info.logf   = -F;
    info.final_g= g;
    info.pow_vio= max(0, sum(s.^2) - P_T);
    info.min_s  = min(s);
end