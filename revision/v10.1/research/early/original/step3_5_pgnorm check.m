% =========================================================================
% sqp_antmrt_pgnorm_check.m
%
% PURPOSE:
%   For the 14 SQP feasible basins that PGA failed to resolve to MRT
%   (all anti_mrt / anti_mrt_perturbed family), compute the projected
%   gradient mapping norm at each SQP endpoint directly.
%
%   This is a single-evaluation stationarity certificate — no additional
%   optimization is run. If pg_norm < eps_pg = 1e-6 at an endpoint, the
%   point is a genuine first-order stationary point for PGA. If pg_norm
%   is large, PGA was stalled by step-size collapse rather than genuinely
%   trapped.
%
% APPROACH:
%   Projected gradient mapping norm:
%     pg_norm = || s - P[s + alpha * grad f(s)] || / alpha
%   evaluated at alpha = alpha0 = 1e-3 (matching PGA settings).
%   This is the same quantity PGA uses as its stopping criterion.
%
% INPUTS (must be in working directory):
%   sqp_basin_crosssolver_test.csv
%
% OUTPUT:
%   sqp_antmrt_pgnorm_check.csv
% =========================================================================

clear; clc;

fprintf('==========================================================\n');
fprintf('Projected gradient norm check at PGA-stuck endpoints\n');
fprintf('==========================================================\n\n');

%% ========================= LOAD CSV =========================
xsolver = readtable('sqp_basin_crosssolver_test.csv');
xsolver.family = string(xsolver.family);

% The 14 PGA-stuck cases
stuck = xsolver(xsolver.pga_converged_to_mrt == 0, :);
fprintf('%d PGA-stuck endpoints to check.\n\n', height(stuck));

assert(height(stuck) == 14, 'Expected 14 stuck cases — check CSV.');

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

% PGA alpha0 — must match solver settings exactly
alpha0  = 1e-3;
eps_pg  = 1e-6;   % PGA convergence threshold

% SQP settings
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
    error('quadprog not found.');
end
cfg.qpOpt = optimoptions('quadprog', 'Display', 'off', ...
    'OptimalityTolerance', 1e-12, 'ConstraintTolerance', 1e-12);

%% ========================= RNG REPLAY =========================
fprintf('Replaying rng(42) sequence...\n');
rng(42);
h_samples = cfg.lb + (cfg.ub - cfg.lb) * lhsdesign(cfg.NumChannels, cfg.N);

all_S0 = cell(cfg.NumChannels, 1);
for ch = 1:cfg.NumChannels
    [all_S0{ch}, ~] = gen_adversarial(h_samples(ch,:), cfg);
end
fprintf('Done.\n\n');

%% ========================= PG-NORM EVALUATION =========================
out_ch       = zeros(height(stuck), 1);
out_init_id  = zeros(height(stuck), 1);
out_family   = strings(height(stuck), 1);
out_rel_gap  = zeros(height(stuck), 1);
out_sqp_obj  = zeros(height(stuck), 1);
out_pg_norm  = zeros(height(stuck), 1);   % main result
out_grad_norm = zeros(height(stuck), 1);  % unconstrained gradient norm
out_is_stationary = false(height(stuck), 1);

fprintf('%-4s  %-8s  %-22s  %-10s  %-12s  %-12s  %-12s\n', ...
    'Ch', 'init_id', 'family', 'sqp_obj', 'grad_norm', 'pg_norm', 'stationary?');
fprintf('%s\n', repmat('-', 1, 85));

for ti = 1:height(stuck)
    row = stuck(ti, :);
    ch      = row.channel;
    init_id = row.init_id;
    h       = h_samples(ch, :);

    % Recover SQP endpoint
    s0     = all_S0{ch}(init_id, :);
    s0_col = project_nonneg_l2ball(s0(:), cfg.P_T);
    [s_sqp, ~] = sqp_amplitude_solver_logobj(s0_col, h, cfg.P_T, ...
        cfg.R_s, cfg.eta, cfg.V_0, cfg.cos_term, cfg.qpOpt, cfg.sqp);
    s_sqp = s_sqp(:).';

    % Gradient at SQP endpoint
    [~, grad] = logmeanexp_grad(h, s_sqp, cfg.c, cfg.cos_term);

    % Projected gradient mapping norm (PGA stopping criterion)
    s_pg   = project_nonneg_l2ball(s_sqp + alpha0 * grad, cfg.P_T);
    pg_norm = norm(s_sqp - s_pg) / alpha0;

    % Unconstrained gradient norm (for reference)
    grad_norm = norm(grad);

    is_stat = pg_norm < eps_pg;

    out_ch(ti)            = ch;
    out_init_id(ti)       = init_id;
    out_family(ti)        = string(row.family);
    out_rel_gap(ti)       = row.rel_gap_from_best;
    out_sqp_obj(ti)       = row.sqp_endpoint_obj;
    out_pg_norm(ti)       = pg_norm;
    out_grad_norm(ti)     = grad_norm;
    out_is_stationary(ti) = is_stat;

    fprintf('%4d  %8d  %-22s  %10.3f  %12.4e  %12.4e  %s\n', ...
        ch, init_id, row.family, row.sqp_endpoint_obj, ...
        grad_norm, pg_norm, ternary(is_stat, 'YES', 'NO'));
end

%% ========================= SUMMARY =========================
fprintf('\n%s\n', repmat('=', 1, 60));
fprintf('SUMMARY\n');
fprintf('%s\n', repmat('=', 1, 60));
fprintf('Endpoints tested              : %d\n', height(stuck));
fprintf('Genuine PGA stationary points : %d / %d  (pg_norm < %.0e)\n', ...
    sum(out_is_stationary), height(stuck), eps_pg);
fprintf('Not stationary (stalled)      : %d / %d\n', ...
    sum(~out_is_stationary), height(stuck));
fprintf('\npg_norm statistics:\n');
fprintf('  min  : %.4e\n', min(out_pg_norm));
fprintf('  max  : %.4e\n', max(out_pg_norm));
fprintf('  mean : %.4e\n', mean(out_pg_norm));
fprintf('\ngrad_norm statistics:\n');
fprintf('  min  : %.4e\n', min(out_grad_norm));
fprintf('  max  : %.4e\n', max(out_grad_norm));
fprintf('  mean : %.4e\n', mean(out_grad_norm));

if sum(out_is_stationary) == height(stuck)
    fprintf(['\nConclusion: All 14 PGA-stuck endpoints are genuine first-order\n' ...
             'stationary points (pg_norm < %.0e). PGA is genuinely trapped,\n' ...
             'not merely stalled by step-size collapse.\n'], eps_pg);
elseif sum(out_is_stationary) == 0
    fprintf(['\nConclusion: No endpoint meets the stationarity criterion.\n' ...
             'PGA stalling is a step-size artifact, not genuine trapping.\n']);
else
    fprintf('\nConclusion: Mixed — %d genuine stationary, %d step-size artifacts.\n', ...
        sum(out_is_stationary), sum(~out_is_stationary));
    fprintf('Non-stationary cases:\n');
    for ti = 1:height(stuck)
        if ~out_is_stationary(ti)
            fprintf('  Ch%2d init_id=%3d  pg_norm=%.4e\n', ...
                out_ch(ti), out_init_id(ti), out_pg_norm(ti));
        end
    end
end

%% ========================= SAVE =========================
T = table(out_ch, out_init_id, out_family, out_rel_gap, ...
    out_sqp_obj, out_grad_norm, out_pg_norm, out_is_stationary, ...
    'VariableNames', {'channel', 'init_id', 'family', 'rel_gap_from_best', ...
    'sqp_endpoint_obj', 'grad_norm', 'pg_norm', 'is_pga_stationary'});

writetable(T, 'sqp_antmrt_pgnorm_check.csv');
fprintf('\nSaved: sqp_antmrt_pgnorm_check.csv\n');


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function out = ternary(cond, a, b)
    if cond; out = a; else; out = b; end
end

function [S0, fam_names] = gen_adversarial(h, cfg)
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

function s = normalize_nn(raw, P_T)
    raw = max(raw, 0); nr = norm(raw);
    if nr <= 1e-15; s = sqrt(P_T/numel(raw)) * ones(1,numel(raw));
    else; s = sqrt(P_T) * raw / nr; end
end

function s_proj = project_nonneg_l2ball(s, P)
    u = max(s, 0); pwr = sum(u.^2);
    if pwr > P && pwr > 0; s_proj = sqrt(P/pwr) * u;
    else; s_proj = u; end
end

function [logf, grad] = logmeanexp_grad(h, s, c, cos_term)
    h = h(:).'; s = s(:).'; [~, Q] = size(cos_term);
    x = c * ((s .* h) * cos_term); m = max(x); z = exp(x - m); Z = sum(z);
    logf = m + log(Z) - log(Q); w = z / Z;
    grad = c * (h .* ((cos_term * w(:)).'));
end

function [s, info] = sqp_amplitude_solver_logobj(s0,h,P_T,R_s,eta,V_0,cos_term,qpOpt,opts)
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

function [flog, gradflog] = f_grad_logexp(s,h,R_s,eta,V_0,cos_term)
    s = s(:).'; h = h(:).'; [~,Q] = size(cos_term);
    c = sqrt(2*R_s)/(eta*V_0); cy = c*((s.*h)*cos_term); m = max(cy);
    zs = exp(cy-m); Z = sum(zs); flog = m+log(Z)-log(Q);
    gradflog = c*(h(:).*(cos_term*(zs/Z)'));
end