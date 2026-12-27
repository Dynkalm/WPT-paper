% =========================================================================
% generate_HS_data_SQP_logobj.m   (v3.3 — fixed feasible-projected SQP)
%
% Dataset generation for DNN:
%   For each randomly sampled channel magnitude vector h (N tones),
%   solve an amplitude-only multisine optimization:
%
%     maximize   f_log(s) = log( mean_t exp( c * sum_n s_n h_n cos(omega_n t) ) )
%     subject to s_n >= 0,   sum_n s_n^2 <= P_T
%
% IMPORTANT:
%   Since log(.) is strictly increasing,
%
%     argmax_s mean_t exp(.)   =   argmax_s log(mean_t exp(.))
%
%   so the optimizer is unchanged, but numerical stability is much better.
%
% Solver: Practical SQP (FIXED)
%   - QP subproblem with linearized power constraint
%   - Lagrangian Hessian via PD-BFGS (Powell damping)
%   - Multiplier estimates from QP
%   - l1 exact penalty merit-function line search
%   - Log-sum-exp objective and gradient (stable)
%   - CRITICAL FIX: every accepted/trial iterate is projected onto
%       {s >= 0, ||s||^2 <= P_T} BEFORE objective evaluation
%
% Outputs:
%   HS_data_linear.csv   : [h(1..N), s_opt(1..N)]
%   HS_data_dB.csv       : [20log10(h(1..N)), s_opt(1..N)]
%   SQP_diagnostics.csv  : [iters, exitflag, final_g, kkt_res, final_Flog]
% =========================================================================

clear; clc;
rng(1);

%%%%% Multisine / system setup %%%%%
f_c = 915e6; %#ok<NASGU>
N   = 16;
B   = [910e6, 920e6];

Delta_f = (B(2) - B(1)) / N;
T       = 1 / Delta_f;

f     = B(1)+Delta_f : Delta_f : B(2);
omega = 2*pi*f;

P_T = 10;                    % total power constraint [W]

%%%%% Rectenna surrogate parameters %%%%%
R_s = 50;                    % source resistance [ohm]
V_0 = 25.86e-3;              % thermal voltage [V]
eta = 1.05;                  % diode ideality factor [-]

%%%%% Dataset sampling %%%%%
Num = 50000;
lb  = 0.001;
ub  = 0.5;

if exist('lhsdesign','file') == 2
    h_samples = lb + (ub - lb) * lhsdesign(Num, N);
else
    warning('lhsdesign not found. Falling back to uniform random sampling.');
    h_samples = lb + (ub - lb) * rand(Num, N);
end

%%%%% Time discretization %%%%%
Q = 5000;
Delta_t  = T / Q;
time_vec = (1:Q) * Delta_t;

cos_term = cos(omega' * time_vec);   % N x Q

%%%%% Allocate outputs %%%%%
H_fulldata   = zeros(Num, N);
S_optdata    = zeros(Num, N);
diagnostics  = zeros(Num, 5);  % [iters, exitflag, final_g, kkt_res, final_Flog]

%%%%% SQP options %%%%%
opts = struct();
opts.maxIter    = 50;
opts.tolStep    = 1e-7;
opts.tolKKT     = 1e-6;
opts.tolFeas    = 1e-8;
opts.alpha0     = 1.0;
opts.lsMax      = 20;
opts.lsShrink   = 0.5;
opts.armijo     = 1e-4;
opts.merit_rho  = 50;
opts.B0_scale   = 1.0;
opts.bfgs_damp  = true;
opts.hess_reg   = 1e-10;

qpOpt = optimoptions('quadprog', ...
    'Display','off', ...
    'OptimalityTolerance', 1e-12, ...
    'ConstraintTolerance', 1e-12);

%%%%% Main loop %%%%%
for sample_idx = 1:Num

    h = h_samples(sample_idx, :);
    H_fulldata(sample_idx, :) = h;

    % MRT initialization: s0 ∝ h, projected to ensure feasibility
    s0 = project_nonneg_l2ball(sqrt(P_T) * (h(:) / norm(h)), P_T);

    [s_opt, info] = sqp_amplitude_solver_logobj(s0, h, P_T, R_s, eta, V_0, ...
                                                cos_term, qpOpt, opts);

    S_optdata(sample_idx, :)   = s_opt(:).';
    diagnostics(sample_idx, :) = [info.iters, info.exitflag, ...
                                  info.final_g, info.kkt_res, info.final_Flog];

    if mod(sample_idx, max(1, round(Num/10))) == 0
        fprintf(['Progress=%d%% | exit=%d | iters=%d | g=%.2e | ', ...
                 'kkt=%.2e | flog=%.4e\n'], ...
            round((sample_idx/Num)*100), info.exitflag, info.iters, ...
            info.final_g, info.kkt_res, info.final_Flog);
    end
end

%%%%% Save %%%%%
HS_data = [H_fulldata, S_optdata];

floor_val = 1e-12;
H_dB = 20 * log10(max(H_fulldata, floor_val));
HS_data_dB = [H_dB, S_optdata];

writematrix(HS_data,      'HS_data_linear.csv');
writematrix(HS_data_dB,   'HS_data_dB.csv');
writematrix(diagnostics,  'SQP_diagnostics.csv');

%%%%% Summary %%%%%
n_converged = sum(diagnostics(:,2) > 0);
n_infeas    = sum(diagnostics(:,3) > opts.tolFeas);

fprintf('\n=== Summary ===\n');
fprintf('Converged: %d / %d (%.1f%%)\n', n_converged, Num, 100*n_converged/Num);
fprintf('Infeasible at exit: %d\n', n_infeas);
fprintf('Median iters: %.0f | Max iters: %d\n', ...
    median(diagnostics(:,1)), max(diagnostics(:,1)));
fprintf('Median KKT res: %.2e\n', median(diagnostics(:,4)));
fprintf('Median final log-objective: %.4e\n', median(diagnostics(:,5)));
fprintf('Files saved.\n');

% =========================================================================
% Local functions
% =========================================================================

function [s, info] = sqp_amplitude_solver_logobj(s0, h, P_T, R_s, eta, V_0, ...
                                                 cos_term, qpOpt, opts)
% Fixed practical SQP for:
%
%   minimize   F(s) = -f_log(s)
%
% subject to
%   g(s) = ||s||^2 - P_T <= 0
%   s >= 0
%
% Main fix:
%   Every trial step is projected onto {s >= 0, ||s||^2 <= P_T}
%   BEFORE objective / merit evaluation.

N = numel(s0);

% Start feasible
s = project_nonneg_l2ball(s0(:), P_T);

% l1 exact penalty merit
merit = @(Fval, gval, sval) ...
    Fval + opts.merit_rho * max(0, gval) + opts.merit_rho * sum(max(0, -sval));

% Initial Hessian approximation
B = opts.B0_scale * eye(N);

% Evaluate initial point
[flog, gradflog] = f_grad_logexp(s.', h, R_s, eta, V_0, cos_term);
F     = -flog;
gradF = -gradflog(:);

g     = sum(s.^2) - P_T;
gradg = 2*s;

% Initial multipliers
lambda_pow = 0;
nu_lb      = zeros(N,1);

phi_prev = merit(F, g, s);

info.exitflag    = 0;
info.iters       = 0;
info.kkt_res     = Inf;
info.final_g     = g;
info.final_Flog  = -F;
info.final_power = sum(s.^2);

for it = 1:opts.maxIter
    info.iters = it;

    % 1) Current Lagrangian gradient
    gradL_cur = gradF + lambda_pow * gradg - nu_lb;

    % 2) Symmetrize + regularize Hessian for QP
    B_qp = 0.5 * (B + B.') + opts.hess_reg * eye(N);

    % 3) SQP QP subproblem
    %   min_d  0.5 d' B_qp d + gradF' d
    %   s.t.   g + gradg' d <= 0
    %          s + d >= 0
    Aineq = [gradg.'; -eye(N)];
    bineq = [-g; s];

    [d, ~, exitflag_qp, ~, lambdaQP] = ...
        quadprog(B_qp, gradF, Aineq, bineq, [], [], [], [], [], qpOpt);

    if exitflag_qp <= 0 || isempty(d)
        info.exitflag = -1;   % QP failed
        break;
    end

    % 4) Extract QP multipliers
    lam_pow_new = lambdaQP.ineqlin(1);
    nu_lb_new   = lambdaQP.ineqlin(2:end);

    % 5) Merit line search
    model_decrease = gradF.' * d + 0.5 * d.' * B_qp * d;

    alpha    = opts.alpha0;
    accepted = false;

    for ls = 1:opts.lsMax
        s_raw = s + alpha * d;

        % CRITICAL FIX: project before evaluation
        s_trial = project_nonneg_l2ball(s_raw, P_T);

        [flog_trial, gradflog_trial] = ...
            f_grad_logexp(s_trial.', h, R_s, eta, V_0, cos_term);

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
        info.exitflag = -2;   % line search failed
        break;
    end

    % 6) Accept step
    s_old = s;

    s     = s_trial;
    F     = F_trial;
    gradF = -gradflog_trial(:);
    g     = g_trial;
    gradg = 2*s;

    phi_prev = phi_trial;

    lambda_pow = max(0, lam_pow_new);
    nu_lb      = max(0, nu_lb_new);

    % 7) PD-BFGS update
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

                % Powell damping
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

    % 8) Full KKT residual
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
        info.exitflag = 2;   % KKT satisfied
        break;
    end

    if pnorm <= opts.tolStep * max(1, norm(s, 2))
        info.exitflag = 1;   % tiny step
        break;
    end
end

if info.exitflag == 0
    info.exitflag = 3;   % maxIter reached
end

info.final_Flog  = -F;   % report maximized log-objective
info.final_g     = g;
info.final_power = sum(s.^2);
info.lambda_pow  = lambda_pow;

if g > opts.tolFeas
    warning('SQP sample: final constraint violation g = %.3e', g);
end
end

function [flog, gradflog] = f_grad_logexp(s, h, R_s, eta, V_0, cos_term)
% Computes
%
%   flog(s) = log( (1/Q) sum_q exp(c * y_q) )
%
% and its gradient
%
%   gradflog_i = c * h_i * sum_q w_q cos_iq
%
% where
%
%   w_q = exp(c*y_q - m) / sum_j exp(c*y_j - m)
%
% This is the gradient of the LOG objective, not the raw exponential mean.
% It is numerically stable and avoids reconstructing very large exp(.) values.

s = s(:).';
h = h(:).';
[~, Q] = size(cos_term);

c = sqrt(2*R_s) / (eta * V_0);

% y_q = sum_n s_n h_n cos(omega_n t_q)
y  = (s .* h) * cos_term;    % 1 x Q
cy = c * y;                  % 1 x Q

% Stable log-sum-exp
m   = max(cy);
z_s = exp(cy - m);           % shifted exponentials
Z   = sum(z_s);

% log mean exp
flog = m + log(Z) - log(Q);

% softmax-like weights
w = z_s / Z;                 % 1 x Q

% grad flog = c * h .* sum_q w_q cos(:,q)
gradflog = c * (h(:) .* (cos_term * w(:)));   % N x 1
end

function s_proj = project_nonneg_l2ball(s, P)
u = max(s, 0);
pwr = sum(u.^2);

if pwr > P && pwr > 0
    s_proj = sqrt(P / pwr) * u;
else
    s_proj = u;
end
end