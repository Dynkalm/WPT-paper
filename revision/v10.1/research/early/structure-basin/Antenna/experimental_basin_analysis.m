% =========================================================================
% experimental_basin_analysis.m
%
% Experimental validation of the dominant-basin structure using
% measured DMPT channel data from a 4x4 patch antenna array at 915 MHz.
%
% Directly extends structural_analysis_multisolver.m — uses identical
% system parameters, solver options, and function signatures.
% The only change: h_matrix is loaded from measured data instead of LHS.
%
% DMPT-to-multisine bridge:
%   Each of the N=16 spatial transmit antennas occupies a distinct
%   sub-carrier fi = fc + (i-(N+1)/2)*df, df = B/N = 625 kHz.
%   The measured per-antenna channel magnitude h_i = |S21(fi, p)| plays
%   the role of the tone-channel coefficient in standard multisine WPT.
%   The amplitude-only optimization problem is structurally identical.
%
% Experiments
%   Exp 1 — Multi-solver MRT convergence on 36 measured channels
%   Exp 2 — NLOS wall scenario (partial-array obstruction)
%   Exp 3 — Iteration reduction: MRT vs generic init (experimental Table IV)
%   Exp 4 — Near-flat channel (h_data_0 subsampled to N=16)
%   Exp 5 — Dynamic range vs basin strength
%
% NOTE: All solver functions and helpers are defined at the bottom of this
%       file with signatures identical to structural_analysis_multisolver.m,
%       so this script runs standalone without any dependencies.
%
% Authors: Hyunjune Yoo, Hyunmin Cho
% =========================================================================

clear; clc; close all;
rng(42);

%% =========================================================
%% 0. SYSTEM PARAMETERS  (identical to structural_analysis_multisolver.m)
%% =========================================================
N       = 16;
B       = [910e6, 920e6];
Delta_f = (B(2)-B(1)) / N;
T       = 1 / Delta_f;
f       = B(1)+Delta_f : Delta_f : B(2);
omega   = 2*pi*f;

P_T     = 1;
R_s     = 50;
V_0     = 25.86e-3;
eta     = 1.05;
c_exp   = sqrt(2*R_s)/(eta*V_0);

psi = zeros(1,N);  phi = -psi;

Q        = 1000;    % 1000 samples sufficient for basin analysis (vs 100000 in structural_analysis)
                    % Cross-solver test uses Q=2000; Q=1000 gives identical basin endpoints
time_vec = (1:Q)*(T/Q);
cos_term = cos(omega'*time_vec + (psi+phi)');   % N x Q  (precomputed once)

%% =========================================================
%% 1. SOLVER OPTIONS  (identical to structural_analysis_multisolver.m)
%% =========================================================
scpOpts.eps_fp   = 1e-7;
scpOpts.eps_log  = 1e-7;
scpOpts.maxIter  = 500;

pgaOpts.eps_pg       = 1e-6;    % projected gradient norm threshold (primary)
pgaOpts.eps_rel_logf = 1e-7;    % relative objective change threshold (secondary)
pgaOpts.patience     = 5;       % consecutive iters below eps_rel_logf before stopping
pgaOpts.maxIter      = 2000;    % increased from 1000 for cold generic starts
pgaOpts.alpha0       = 1e-3;
pgaOpts.betaLS       = 0.5;
pgaOpts.c1           = 1e-4;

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

solverNames = {'SCP-QCLP','PGA','SQP'};
nSolvers    = 3;
colors      = [0.22 0.49 0.72;   % blue  — SCP-QCLP
               0.30 0.69 0.29;   % green — PGA
               0.89 0.10 0.11];  % red   — SQP
markers     = {'o','^','s'};
lw = 1.5;  fs_ax = 11;  fs_ttl = 12;
COS_MRT_THRESH = 0.99;

%% =========================================================
%% 2. LOAD EXPERIMENTAL DATA
%% =========================================================
fprintf('Loading experimental channel data...\n');

% --- Primary: 36 measured Rx positions, free-space room ---
H_raw  = readmatrix('H_fulldata_expt.xlsx');   % 36 x 16
H_expt = abs(H_raw(:, 1:N));
% Normalise each row to unit maximum (scale-invariant under amplitude opt.)
for ch = 1:size(H_expt,1)
    mx = max(H_expt(ch,:));
    if mx > 0;  H_expt(ch,:) = H_expt(ch,:) / mx;  end
end
n_ch = size(H_expt, 1);   % 36

% --- Wall-obstructed: partial array (8 active antennas, zero-padded to N=16) ---
H_wall_raw = abs(readmatrix('H_fulldata_wall.xlsx'));
H_wall_raw(isnan(H_wall_raw)) = 0;
n_wall_cols = size(H_wall_raw, 2);   % 8 — only half the array is active
% Zero-pad to N so the same solvers and cos_term can be used directly.
% Padded zeros represent antennas blocked by the wall (h_i = 0).
if n_wall_cols < N
    H_wall_raw = [H_wall_raw, zeros(size(H_wall_raw,1), N - n_wall_cols)];
else
    H_wall_raw = H_wall_raw(:, 1:N);
end
valid_wall = sum(H_wall_raw > 0, 2) >= 4;
H_wall     = H_wall_raw(valid_wall, :);
for ch = 1:size(H_wall,1)
    mx = max(H_wall(ch,:));
    if mx > 0;  H_wall(ch,:) = H_wall(ch,:) / mx;  end
end
n_wall = size(H_wall, 1);

% --- Near-flat frequency sweep: h_data_0 subsampled to N=16 ---
h0_full = load('h_data_0.txt');                    % 64 x 1
idx16   = round(linspace(1, length(h0_full), N));
h_flat  = h0_full(idx16)';                         % 1 x N row vector
h_flat  = h_flat / max(h_flat);

fprintf('  Loaded: %d measured channels | %d wall channels | 1 flat channel\n\n', ...
    n_ch, n_wall);

%% =========================================================
%% HELPER: MRT initialiser  s_MRT = sqrt(PT) * h / ||h||
%% =========================================================
mrt_init = @(h) sqrt(P_T) * abs(h(:).') / norm(h);   % returns row vector

%% =========================================================
%% PARALLEL POOL SETUP
%% =========================================================
if isempty(gcp('nocreate'))
    parpool('local');   % start pool with default workers if not already open
end

%% =========================================================
%% EXP 1 — Multi-solver MRT convergence on 36 measured channels
%% =========================================================
fprintf('=== Exp 1: Multi-solver convergence (36 measured channels) ===\n');

NumRestarts = 20;
n_inits     = NumRestarts + 3;   % generic + MRT + anti-MRT + random

% Pre-allocate outputs — parfor slices on first index (iCh)
E1_cos  = zeros(n_ch, n_inits, nSolvers);
E1_logf = zeros(n_ch, n_inits, nSolvers);
E1_dyn  = zeros(n_ch, 1);

fprintf('  Total solver calls: %d  (%d ch x %d inits x %d solvers)\n', ...
    n_ch*n_inits*nSolvers, n_ch, n_inits, nSolvers);
fprintf('  Running on %d workers...\n', gcp('nocreate').NumWorkers);

dq1  = parallel.pool.DataQueue;
t_E1 = tic;
cnt1 = {0};   % cell acts as a handle — mutation visible inside closure
afterEach(dq1, @(~) pbar(cnt1, n_ch, t_E1, 'Exp 1'));
fprintf('\n');   % blank line so first \r lands on a clean row

parfor iCh = 1:n_ch
    h     = H_expt(iCh, :);                       %#ok<PFBNS>
    h_pos = h(h > 0);
    dyn   = max(h) / min(h_pos);
    s_mrt = sqrt(P_T) * abs(h) / norm(h);         % local copy of mrt_init

    % Build init set — pre-allocated, no end+1
    h_inv    = max(max(h) - h, 1e-8);
    s_anti   = sqrt(P_T) * h_inv / norm(h_inv);
    s_gen    = sqrt(P_T/N) * ones(1,N);
    init_set = zeros(n_inits, N);
    init_set(1,:) = s_gen;
    init_set(2,:) = s_mrt;
    init_set(3,:) = s_anti;
    for r = 1:NumRestarts
        v = abs(randn(1,N));
        init_set(3+r, :) = sqrt(P_T) * v / norm(v);
    end

    cos_ch  = zeros(n_inits, nSolvers);
    logf_ch = zeros(n_inits, nSolvers);

    for iSol = 1:nSolvers
        for ii = 1:n_inits
            s0 = init_set(ii, :);
            sr = zeros(1,N);   % initialise before switch to satisfy parfor analyser
            switch iSol
                case 1; [sr,~] = solver_scpqclp(h, s0, P_T, c_exp, cos_term, Q, scpOpts);
                case 2; [sr,~] = solver_pga(h, s0, P_T, c_exp, cos_term, Q, pgaOpts);
                case 3; [sr,~] = solver_sqp(h, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, sqpOpts);
            end
            na = norm(sr); nb = norm(s_mrt);
            cos_ch(ii,iSol)  = dot(sr,s_mrt) / (na*nb + 1e-300);
            x    = c_exp * ((sr(:).' .* h(:).') * cos_term);
            m    = max(x);
            logf_ch(ii,iSol) = m + log(mean(exp(x - m)));
        end
    end

    % Write sliced outputs
    E1_cos(iCh,:,:)  = cos_ch;
    E1_logf(iCh,:,:) = logf_ch;
    E1_dyn(iCh)      = dyn;

    send(dq1, iCh);
end
fprintf('\n  Exp 1 done in %s\n', format_eta(toc(t_E1)));

% --- Summary ---
fprintf('\nExp 1 Summary:\n');
fprintf('  %-10s  %10s  %12s\n', 'Solver', 'MRT rate', 'Mean cos');
for iSol = 1:nSolvers
    rate = mean(E1_cos(:,:,iSol) >= COS_MRT_THRESH, 'all') * 100;
    mc   = mean(E1_cos(:,:,iSol), 'all');
    fprintf('  %-10s  %9.1f%%  %12.5f\n', solverNames{iSol}, rate, mc);
end

fprintf('\n  Non-MRT feasible alternatives (cos<%.2f AND obj within 1%% of MRT):\n', ...
    COS_MRT_THRESH);
for iSol = 1:nSolvers
    n_alt = 0;
    for iCh = 1:n_ch
        h     = H_expt(iCh,:);
        s_mrt = sqrt(P_T) * abs(h) / norm(h);
        f_mrt = logmeanexp_obj(h, s_mrt, c_exp, cos_term);
        for ii = 1:n_inits
            if E1_cos(iCh,ii,iSol) < COS_MRT_THRESH && ...
               (f_mrt - E1_logf(iCh,ii,iSol)) / abs(f_mrt) < 0.01
                n_alt = n_alt + 1;
            end
        end
    end
    fprintf('  %-10s  %d found\n', solverNames{iSol}, n_alt);
end

%% =========================================================
%% EXP 2 — NLOS Wall Scenario (partial-array obstruction)
%% =========================================================
fprintf('\n=== Exp 2: NLOS Wall Scenario (%d channels) ===\n', n_wall);

E2_cos  = zeros(n_wall, nSolvers, 'double');   % explicit double — prevents uint8 cast bug
E2_logf = zeros(n_wall, nSolvers);

dq2  = parallel.pool.DataQueue;
t_E2 = tic;
cnt2 = {0};
afterEach(dq2, @(~) pbar(cnt2, n_wall, t_E2, 'Exp 2'));
fprintf('\n');

parfor iCh = 1:n_wall
    h     = H_wall(iCh, :);                       %#ok<PFBNS>
    s_mrt = sqrt(P_T) * abs(h) / norm(h);
    s0    = sqrt(P_T/N) * ones(1,N);

    cos_row  = zeros(1, nSolvers);
    logf_row = zeros(1, nSolvers);

    for iSol = 1:nSolvers
        sr = zeros(1,N);   % initialise before switch
        switch iSol
            case 1; [sr,~] = solver_scpqclp(h, s0, P_T, c_exp, cos_term, Q, scpOpts);
            case 2; [sr,~] = solver_pga(h, s0, P_T, c_exp, cos_term, Q, pgaOpts);
            case 3; [sr,~] = solver_sqp(h, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, sqpOpts);
        end
        na = norm(sr); nb = norm(s_mrt);
        cos_row(iSol)  = dot(sr,s_mrt) / (na*nb + 1e-300);
        x    = c_exp * ((sr(:).' .* h(:).') * cos_term);
        m    = max(x);
        logf_row(iSol) = m + log(mean(exp(x - m)));
    end
    E2_cos(iCh,:)  = cos_row;   % was missing — caused uint8 truncation to zero
    E2_logf(iCh,:) = logf_row;
    send(dq2, iCh);
end
fprintf('\n  Exp 2 done in %s\n', format_eta(toc(t_E2)));

fprintf('  %-10s  %10s  %10s\n', 'Solver', 'Mean cos', 'MRT rate');
for iSol = 1:nSolvers
    fprintf('  %-10s  %10.4f  %6d/%d\n', solverNames{iSol}, ...
        mean(E2_cos(:,iSol)), sum(E2_cos(:,iSol)>=COS_MRT_THRESH), n_wall);
end

%% =========================================================
%% EXP 3 — Iteration Reduction: MRT vs Generic Init
%%          (experimental replication of draft Table IV)
%% =========================================================
fprintf('\n=== Exp 3: Iteration reduction (MRT vs generic init) ===\n');

E3_iter = zeros(n_ch, 2, nSolvers);
E3_logf = zeros(n_ch, 2, nSolvers);

dq3  = parallel.pool.DataQueue;
t_E3 = tic;
cnt3 = {0};
afterEach(dq3, @(~) pbar(cnt3, n_ch, t_E3, 'Exp 3'));
fprintf('\n');

parfor iCh = 1:n_ch
    h     = H_expt(iCh, :);                       %#ok<PFBNS>
    s_mrt = sqrt(P_T) * abs(h) / norm(h);
    s_gen = sqrt(P_T/N) * ones(1,N);
    inits = {s_gen, s_mrt};   % cell ok in parfor body

    iter_ch = zeros(2, nSolvers);
    logf_ch = zeros(2, nSolvers);

    for iInit = 1:2
        s0 = inits{iInit};
        for iSol = 1:nSolvers
            sr   = zeros(1,N);              % initialise before switch
            info = struct('iters', 0);      % initialise before switch
            switch iSol
                case 1; [sr, info] = solver_scpqclp(h, s0, P_T, c_exp, cos_term, Q, scpOpts);
                case 2; [sr, info] = solver_pga(h, s0, P_T, c_exp, cos_term, Q, pgaOpts);
                case 3; [sr, info] = solver_sqp(h, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, sqpOpts);
            end
            iter_ch(iInit, iSol) = info.iters;
            x    = c_exp * ((sr(:).' .* h(:).') * cos_term);
            m    = max(x);
            logf_ch(iInit, iSol) = m + log(mean(exp(x - m)));
        end
    end

    E3_iter(iCh,:,:) = iter_ch;
    E3_logf(iCh,:,:) = logf_ch;
    send(dq3, iCh);
end
fprintf('\n  Exp 3 done in %s\n', format_eta(toc(t_E3)));

fprintf('\n  Experimental replication of Table IV:\n');
fprintf('  %-12s  %-10s  %12s  %16s\n', 'Solver', 'Init', 'Mean Iter', 'Mean log f(s*)');
initNames = {'Generic','MRT'};
for iSol = 1:nSolvers
    for iInit = 1:2
        fprintf('  %-12s  %-10s  %12.1f  %16.2f\n', ...
            solverNames{iSol}, initNames{iInit}, ...
            mean(E3_iter(:,iInit,iSol)), ...
            mean(E3_logf(:,iInit,iSol)));
    end
end

%% =========================================================
%% EXP 4 — Near-Flat Channel  (hardest case for MRT dominance)
%% =========================================================
fprintf('\n=== Exp 4: Near-flat channel (h_data_0, dyn range=%.3f) ===\n', ...
    max(h_flat)/min(h_flat));

s_mrt_f  = sqrt(P_T) * abs(h_flat) / norm(h_flat);
h_inv_f  = max(max(h_flat)-h_flat, 1e-8);
s_anti_f = sqrt(P_T) * h_inv_f / norm(h_inv_f);

% Pre-allocate inits_f — no end+1 in parfor
n_f      = 23;   % 3 fixed + 20 random
inits_f  = zeros(n_f, N);
inits_f(1,:) = sqrt(P_T/N) * ones(1,N);
inits_f(2,:) = s_mrt_f;
inits_f(3,:) = s_anti_f;
for r = 1:20
    v = abs(randn(1,N));
    inits_f(3+r,:) = sqrt(P_T) * v / norm(v);
end

E4_cos  = zeros(n_f, nSolvers);
E4_logf = zeros(n_f, nSolvers);

dq4  = parallel.pool.DataQueue;
t_E4 = tic;
cnt4 = {0};
afterEach(dq4, @(~) pbar(cnt4, n_f, t_E4, 'Exp 4'));
fprintf('\n');

parfor ii = 1:n_f
    s0       = inits_f(ii,:);                      %#ok<PFBNS>
    h_loc    = h_flat;                             %#ok<PFBNS>
    s_mrt_loc = s_mrt_f;                           %#ok<PFBNS>

    cos_row  = zeros(1, nSolvers);
    logf_row = zeros(1, nSolvers);

    for iSol = 1:nSolvers
        sr = zeros(1,N);   % initialise before switch
        switch iSol
            case 1; [sr,~] = solver_scpqclp(h_loc, s0, P_T, c_exp, cos_term, Q, scpOpts);
            case 2; [sr,~] = solver_pga(h_loc, s0, P_T, c_exp, cos_term, Q, pgaOpts);
            case 3; [sr,~] = solver_sqp(h_loc, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, sqpOpts);
        end
        na = norm(sr); nb = norm(s_mrt_loc);
        cos_row(iSol)  = dot(sr, s_mrt_loc) / (na*nb + 1e-300);
        x    = c_exp * ((sr(:).' .* h_loc(:).') * cos_term);
        m    = max(x);
        logf_row(iSol) = m + log(mean(exp(x - m)));
    end

    E4_cos(ii,:)  = cos_row;
    E4_logf(ii,:) = logf_row;
    send(dq4, ii);
end
fprintf('\n  Exp 4 done in %s\n', format_eta(toc(t_E4)));

fprintf('  %-10s  %8s  %12s\n', 'Solver', 'MRT rate', 'Mean cos');
for iSol = 1:nSolvers
    fprintf('  %-10s  %4d/%d  %12.5f\n', solverNames{iSol}, ...
        sum(E4_cos(:,iSol)>=COS_MRT_THRESH), n_f, mean(E4_cos(:,iSol)));
end

%% =========================================================
%% EXP 5 — Dynamic Range vs Basin Strength
%% =========================================================
fprintf('\n=== Exp 5: Dynamic range vs basin strength ===\n');

mean_cos  = squeeze(mean(E1_cos, 2));   % n_ch x nSolvers
dyn_range = E1_dyn;

fprintf('  Spearman rho( log(dyn_range), mean cos ):\n');
for iSol = 1:nSolvers
    rho = corr(log(dyn_range), mean_cos(:,iSol), 'Type','Spearman');
    fprintf('  %-10s  rho = %.4f\n', solverNames{iSol}, rho);
end

%% =========================================================
%% FIGURES
%% =========================================================
fprintf('\nGenerating figures...\n');

%% --- Fig 1: Cosine histograms  (all inits, Exp 1) ---
figure('Name','Exp1_Cosine_Hist','Color','w','Position',[50 50 1000 340]);
for iSol = 1:nSolvers
    subplot(1,3,iSol);
    vals = E1_cos(:,:,iSol);
    histogram(vals(:), 25, 'FaceColor',colors(iSol,:), ...
        'EdgeColor','none','FaceAlpha',0.85);
    hold on;
    xline(COS_MRT_THRESH,'k--','LineWidth',1.8);
    hold off;
    xlabel('Cosine similarity to s_{MRT}','FontSize',fs_ax);
    ylabel('Count','FontSize',fs_ax);
    rate = mean(vals(:) >= COS_MRT_THRESH)*100;
    title(sprintf('%s  (MRT rate: %.1f%%)', solverNames{iSol}, rate),'FontSize',fs_ttl);
    xlim([0 1]);  grid on;
end
sgtitle('Exp 1: MRT Basin Convergence — 36 Measured Channels', ...
    'FontSize',13,'FontWeight','bold');
saveas(gcf,'Exp1_cosine_histograms.png');

%% --- Fig 2: Per-channel concentration  (style matches draft Fig 2) ---
figure('Name','Exp1_PerChannel','Color','w','Position',[50 50 1000 340]);
for iSol = 1:nSolvers
    subplot(1,3,iSol);
    mc = squeeze(mean(E1_cos(:,:,iSol), 2));
    mn = squeeze(min(E1_cos(:,:,iSol), [], 2));
    plot(1:n_ch, mc, [markers{iSol} '-'], 'Color',colors(iSol,:),'LineWidth',lw);
    hold on;
    plot(1:n_ch, mn, [markers{iSol} '--'], 'Color',colors(iSol,:)*0.7,'LineWidth',lw);
    yline(COS_MRT_THRESH,'k:','LineWidth',1.2);
    hold off;  grid on;
    xlabel('Channel index (Rx position)','FontSize',fs_ax);
    ylabel('Cosine similarity to s_{MRT}','FontSize',fs_ax);
    title(sprintf('%s: per-channel concentration',solverNames{iSol}),'FontSize',fs_ttl);
    legend('Mean','Min','Threshold','Location','SouthEast','FontSize',9);
    ylim([0.95 1.001]);  xlim([1 n_ch]);
end
sgtitle('Exp 1: Multi-start Concentration — Experimental Channels', ...
    'FontSize',13,'FontWeight','bold');
saveas(gcf,'Exp1_per_channel.png');

%% --- Fig 3: Wall scenario  (Exp 2) ---
figure('Name','Exp2_Wall','Color','w','Position',[50 50 650 380]);
hold on;
for iSol = 1:nSolvers
    plot(1:n_wall, E2_cos(:,iSol), [markers{iSol} '-'], ...
        'Color',colors(iSol,:),'LineWidth',lw,'MarkerSize',7,'MarkerFaceColor',colors(iSol,:));
end
yline(COS_MRT_THRESH,'k--','LineWidth',1.8);
hold off;  grid on;
xlabel('Wall channel index','FontSize',fs_ax);
ylabel('Cosine similarity to s_{MRT}','FontSize',fs_ax);
legend([solverNames,{'Threshold 0.99'}],'Location','SouthEast','FontSize',10);
title('Exp 2: NLOS Wall Scenario — Dominant Basin Persists','FontSize',fs_ttl);
ylim([0 1.05]);
saveas(gcf,'Exp2_wall_cosine.png');

%% --- Fig 4: Iteration reduction boxplots  (Exp 3) ---
figure('Name','Exp3_Iterations','Color','w','Position',[50 50 1000 400]);
for iSol = 1:nSolvers
    subplot(1,3,iSol);
    data = [E3_iter(:,1,iSol), E3_iter(:,2,iSol)];
    bp   = boxplot(data, {'Generic','MRT'}, 'Colors',colors(iSol,:));
    set(bp,'LineWidth',1.3);
    ylabel('Iterations to convergence','FontSize',fs_ax);
    title(sprintf('%s\nGeneric: %.1f  \x2192  MRT: %.1f iters', ...
        solverNames{iSol}, mean(E3_iter(:,1,iSol)), mean(E3_iter(:,2,iSol))), ...
        'FontSize',fs_ttl);
    grid on;
end
sgtitle('Exp 3: Iteration Reduction with MRT Init — Experimental Channels', ...
    'FontSize',13,'FontWeight','bold');
saveas(gcf,'Exp3_iteration_reduction.png');

%% --- Fig 5: Dynamic range vs cosine  (Exp 5) ---
figure('Name','Exp5_DynRange','Color','w','Position',[50 50 620 480]);
hold on;
for iSol = 1:nSolvers
    semilogx(dyn_range, mean_cos(:,iSol), markers{iSol}, ...
        'Color',colors(iSol,:),'MarkerFaceColor',colors(iSol,:), ...
        'MarkerSize',7,'LineStyle','none');
end
yline(COS_MRT_THRESH,'k--','LineWidth',1.8);
hold off;  grid on;
xlabel('Channel dynamic range  (max h_i / min h_i)','FontSize',fs_ax);
ylabel('Mean cosine similarity to s_{MRT}','FontSize',fs_ax);
legend([solverNames,{'Threshold 0.99'}],'Location','SouthEast','FontSize',10);
title('Exp 5: Basin Strength vs Channel Dynamic Range','FontSize',fs_ttl);
ylim([0.9 1.02]);
saveas(gcf,'Exp5_dynrange_cosine.png');

%% =========================================================
%% SAVE
%% =========================================================
save('expt_basin_results.mat', ...
    'E1_cos','E1_logf','E1_dyn', ...
    'E2_cos','E2_logf', ...
    'E3_iter','E3_logf', ...
    'E4_cos','E4_logf', ...
    'mean_cos','dyn_range');

fprintf('\n=== All experiments complete. Results saved to expt_basin_results.mat ===\n');

%% =========================================================================
%% LOCAL FUNCTIONS
%% Signatures identical to structural_analysis_multisolver.m
%% =========================================================================

% -------------------------------------------------------------------------
function logf = logmeanexp_obj(h, s, c, cos_term)
    x    = c * ((s(:).' .* h(:).') * cos_term);   % 1xQ
    m    = max(x);
    logf = m + log(mean(exp(x - m)));
end

% -------------------------------------------------------------------------
function [logf, grad] = logmeanexp_grad(h, s, c, cos_term)
    h = h(:).';  s = s(:).';
    [~, Q_] = size(cos_term);
    x    = c * ((s .* h) * cos_term);              % 1xQ
    m    = max(x);
    z    = exp(x - m);
    Z    = sum(z);
    logf = m + log(Z) - log(Q_);
    w    = z / Z;                                   % softmax weights 1xQ
    grad = c * (h .* ((cos_term * w(:)).'));        % 1xN
end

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
function s = random_feasible_s(N, P_T)
    v   = abs(randn(1,N));
    nv2 = sum(v.^2);
    if nv2 < 1e-30; s = sqrt(P_T/N)*ones(1,N);
    else;           s = sqrt(P_T/nv2)*v;
    end
end

% -------------------------------------------------------------------------
function cs = cosine_sim(a, b)
    na = norm(a);  nb = norm(b);
    if na < 1e-30 || nb < 1e-30; cs = 0;
    else;                         cs = dot(a(:),b(:))/(na*nb);
    end
end

% =========================================================================
% SOLVER 1: SCP-QCLP  (dual stopping: fp_res + rel_logf)
% =========================================================================
function [s_opt, info] = solver_scpqclp(h, s0, P_T, c, cos_term, Q, opts)
    s         = project_nonneg_l2ball(s0, P_T);
    x         = c * ((s .* h) * cos_term);
    m         = max(x);
    logf_prev = m + log(mean(exp(x - m)));
    iter      = 0;

    while iter < opts.maxIter
        w    = exp(x - max(x));
        beta = c * (h .* ((cos_term * w(:))' / Q));
        bn2  = sum(beta.^2);
        if bn2 < 1e-30;  s_new = s;
        else;             s_new = sqrt(P_T / bn2) * beta;
        end
        x_new    = c * ((s_new .* h) * cos_term);
        m_new    = max(x_new);
        logf_new = m_new + log(mean(exp(x_new - m_new)));
        rel_logf = abs(logf_new - logf_prev) / max(abs(logf_prev), 1e-12);
        fp_res   = norm(s_new - s) / max(norm(s), 1e-12);
        s = s_new;  x = x_new;  logf_prev = logf_new;
        iter = iter + 1;
        if rel_logf <= opts.eps_log && fp_res <= opts.eps_fp;  break;  end
    end

    s_opt        = s;
    info.iters   = iter;
    info.fp_res  = norm(project_nonneg_l2ball(s,P_T)-s)/max(norm(s),1e-12);
    info.logf    = logf_prev;
    info.pow_vio = max(0, sum(s.^2)-P_T);
    info.min_s   = min(s);
end

% =========================================================================
% SOLVER 2: PGA  (stopping: projected gradient mapping norm)
% =========================================================================
function [s_opt, info] = solver_pga(h, s0, P_T, c, cos_term, Q, opts)
    s = project_nonneg_l2ball(s0, P_T);
    [logf_prev, grad] = logmeanexp_grad(h, s, c, cos_term);
    iter        = 0;
    pg_norm     = Inf;
    stall_count = 0;      % counts consecutive iters with tiny objective change
    patience    = 5;
    eps_rel     = 1e-7;
    if isfield(opts, 'patience');     patience = opts.patience;     end
    if isfield(opts, 'eps_rel_logf'); eps_rel  = opts.eps_rel_logf; end

    while iter < opts.maxIter
        iter       = iter + 1;
        grad_norm2 = sum(grad.^2);
        alpha      = opts.alpha0;
        while true
            s_trial           = project_nonneg_l2ball(s + alpha*grad, P_T);
            [f_trial,g_trial] = logmeanexp_grad(h, s_trial, c, cos_term);
            if f_trial >= logf_prev + opts.c1*alpha*grad_norm2;  break;  end
            alpha = alpha * opts.betaLS;
            if alpha < 1e-16;  break;  end
        end
        pg_norm = norm(s - s_trial) / max(alpha, 1e-30);

        % Secondary stopping: relative objective change
        rel_logf = abs(f_trial - logf_prev) / max(abs(logf_prev), 1e-12);
        if rel_logf < eps_rel
            stall_count = stall_count + 1;
        else
            stall_count = 0;
        end

        s         = s_trial;  grad = g_trial;  logf_prev = f_trial;

        % Primary stop: pg_norm converged
        if pg_norm <= opts.eps_pg;  break;  end
        % Secondary stop: objective stalled for 'patience' consecutive iters
        if stall_count >= patience;  break;  end
    end

    s_opt        = s;
    info.iters   = iter;
    info.pg_norm = pg_norm;
    info.logf    = logf_prev;
    info.pow_vio = max(0, sum(s.^2)-P_T);
    info.min_s   = min(s);
end

% =========================================================================
% SOLVER 3: SQP  (PD-BFGS, merit function, KKT stopping)
% =========================================================================
function [s_opt, info] = solver_sqp(h, s0, P_T, R_s, eta, V_0, cos_term, qpOpt, opts)
    N_  = numel(s0);
    c   = sqrt(2*R_s)/(eta*V_0);
    s   = project_nonneg_l2ball(s0(:), P_T);

    merit_fn = @(Fv,gv,sv) ...
        Fv + opts.merit_rho*max(0,gv) + opts.merit_rho*sum(max(0,-sv));

    B  = opts.B0_scale * eye(N_);
    [flog, gflog] = logmeanexp_grad(h, s.', c, cos_term);
    F     = -flog;   gradF = -gflog(:);
    g     = sum(s.^2) - P_T;   gradg = 2*s;
    lambda_pow = 0;   nu_lb = zeros(N_,1);
    phi_prev   = merit_fn(F, g, s);

    info.exitflag = 0;  info.iters = 0;
    info.kkt_res  = Inf;  info.final_g = g;

    for it = 1:opts.maxIter
        info.iters = it;
        gradL_cur  = gradF + lambda_pow*gradg - nu_lb;
        B_qp  = 0.5*(B+B.') + opts.hess_reg*eye(N_);
        Aineq = [gradg.'; -eye(N_)];
        bineq = [-g; s];

        [d, ~, exitflag_qp, ~, lambdaQP] = ...
            quadprog(B_qp, gradF, Aineq, bineq, [], [], [], [], [], qpOpt);
        if exitflag_qp <= 0 || isempty(d);  info.exitflag = -1;  break;  end

        lam_new = lambdaQP.ineqlin(1);
        nu_new  = lambdaQP.ineqlin(2:end);
        model_dec = gradF.'*d + 0.5*d.'*B_qp*d;
        alpha     = opts.alpha0;  accepted = false;

        for ls = 1:opts.lsMax
            s_raw   = s + alpha*d;
            s_trial = project_nonneg_l2ball(s_raw, P_T);
            [flt, gflt] = logmeanexp_grad(h, s_trial.', c, cos_term);
            F_trial = -flt;   g_trial = sum(s_trial.^2) - P_T;
            phi_t   = merit_fn(F_trial, g_trial, s_trial);
            if phi_t <= phi_prev - opts.armijo*alpha*max(abs(model_dec),1e-16)
                accepted = true;  break;
            end
            alpha = alpha * opts.lsShrink;
        end
        if ~accepted;  info.exitflag = -2;  break;  end

        s_old = s;  s = s_trial;  F = F_trial;  gradF = -gflt(:);
        g = g_trial;  gradg = 2*s;  phi_prev = phi_t;
        lambda_pow = max(0, lam_new);  nu_lb = max(0, nu_new);

        gradL_new = gradF + lambda_pow*gradg - nu_lb;
        p = s - s_old;  y = gradL_new - gradL_cur;  pnorm = norm(p);

        if pnorm > 1e-15
            Bp = B*p;  pBp = p.'*Bp;
            if opts.bfgs_damp && pBp > 0
                yp = y.'*p;
                if yp < 0.2*pBp
                    theta = (0.8*pBp)/(pBp-yp);
                    y = theta*y + (1-theta)*Bp;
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

        kkt_res = max([ norm(gradL_new,Inf), max(0,g), max(0,-min(s)), ...
                        abs(lambda_pow*g),   norm(min(s,nu_lb),Inf), ...
                        max(0,-lambda_pow),  max(0,-min(nu_lb)) ]);
        info.kkt_res = kkt_res;
        if kkt_res <= opts.tolKKT;  info.exitflag = 2;  break;  end
        if pnorm <= opts.tolStep*max(1,norm(s));  info.exitflag = 1;  break;  end
    end

    if info.exitflag == 0;  info.exitflag = 3;  end
    s_opt        = s;
    info.logf    = -F;
    info.final_g = g;
    info.pow_vio = max(0, sum(s.^2)-P_T);
    info.min_s   = min(s);
end

% -------------------------------------------------------------------------
% pbar: redrawn progress bar for parfor DataQueue callbacks.
% cnt is a {0} cell — increment and read inside the closure.
% Usage:  cnt = {0};  afterEach(dq, @(~) pbar(cnt, total, t, 'label'));
% -------------------------------------------------------------------------
function pbar(cnt, total, t_start, label)
    cnt{1}  = cnt{1} + 1;
    done    = cnt{1};
    elapsed = toc(t_start);
    pct     = done / total * 100;
    filled  = round(pct / 5);           % 20-char bar
    bar     = [repmat('=', 1, filled), repmat('.', 1, 20-filled)];
    if done < total
        eta_s = elapsed / done * (total - done);
        eta   = format_eta(eta_s);
    else
        eta   = 'done    ';
    end
    fprintf('\r  %s  [%s] %5.1f%%  %d/%d  elapsed %s  ETA %s   ', ...
        label, bar, pct, done, total, format_eta(elapsed), eta);
end


function s = format_eta(secs)
    if secs < 0 || ~isfinite(secs)
        s = '  --:--  ';
    elseif secs < 60
        s = sprintf('%4.0fs', secs);
    elseif secs < 3600
        s = sprintf('%2.0fm%02.0fs', floor(secs/60), mod(secs,60));
    else
        s = sprintf('%2.0fh%02.0fm', floor(secs/3600), floor(mod(secs,3600)/60));
    end
end