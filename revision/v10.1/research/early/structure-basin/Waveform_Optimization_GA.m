% ============================================================
% Waveform Optimization (Amplitude-only) using Projected Gradient Ascent (PGA)
% For each sampled channel magnitude vector h (1xN), solve:
%
%   maximize   f_log(s) = log( mean_t exp( sqrt(R_s)*y(t)/(eta*V_0) ) )
%   subject to s_n >= 0,   sum_n s_n^2 <= P_T
%
% where
%   y(t) = sqrt(2) * sum_n s_n h_n cos(omega_n t + psi_n + phi_n)
%
% Notes:
% - log(.) is strictly increasing, so this has the same maximizer as
%       mean_t exp(...)
% - We use a numerically stable log-sum-exp / log-mean-exp formulation.
% - PGA step:
%       s <- Proj_{s>=0, ||s||^2<=P_T}( s + alpha * grad_flog(s) )
%   with Armijo backtracking line search for alpha.
% ============================================================

clear; clc;

%%%%% Initial Setting %%%%%
f_c = 915e6;                 % [Hz] center frequency
N   = 16;                    % number of tones
B   = [910e6, 920e6];        % [Hz] bandwidth endpoints
Delta_f = (B(2)-B(1))/N;     % [Hz] tone spacing
f = (B(1)+Delta_f):Delta_f:B(2); % [Hz] tone frequencies (N tones)
omega = 2*pi*f;              % [rad/s] angular frequencies
T = 1/Delta_f;               % [s] period of multisine

P_T = 10;                    % total power constraint: sum(s.^2) <= P_T

% Rectenna / diode model parameters
R_s = 50;                    % [ohm]
V_0 = 25.86e-3;              % [V]
eta = 1.05;                  % diode ideality factor

%%%%% LHS Data Generation %%%%%
Num = 50000;                 % number of channel samples
lb  = 0.001;                 % lower bound for h_n
ub  = 0.5;                   % upper bound for h_n

Q = 100000;                  % number of time samples per period
Delta_t  = T/Q;              % [s] time step
time_vec = (1:Q)*Delta_t;    % [s] time samples over one period (1xQ)

% Channel samples: h_samples is (Num x N)
h_samples = lb + (ub-lb)*lhsdesign(Num, N);

% Pre-allocation
H_fulldata                = zeros(Num, N);
DNN_waveform_optimization = zeros(Num, N);

% Fixed phases used in y(t)
psi = zeros(1, N);
phi = -psi;                  % so psi+phi = 0 here

% ---- Precompute cosine terms ONCE ----
args = omega' * time_vec + (psi + phi)';   % (N x Q)
cos_term = cos(args);                      % (N x Q)

% Constant in exponent:
% exponent = c * sum_n s_n h_n cos(...)
c = sqrt(2*R_s)/(eta*V_0);

% ---------------- Main loop over channel samples ----------------
for sample_idx = 1:Num
    h = h_samples(sample_idx, :);              % (1xN)
    H_fulldata(sample_idx, :) = h;

    % ===== Projected Gradient Ascent settings =====
    epsilon  = 1e-7;          % relative objective improvement tolerance
    maxIter  = 300;           % max PGA iterations

    alpha0   = 1e-3;          % initial step size
    betaLS   = 0.5;           % backtracking factor
    c1       = 1e-4;          % Armijo parameter

    % ===== Initialization (feasible) =====
    s = sqrt(P_T/N) * ones(1, N);   % start on power sphere, nonnegative

    % Evaluate stable log-mean-exp objective and gradient at initial s
    [f_prev, grad] = flog_and_grad_from_s(c, h, s, cos_term);

    rel_change = Inf;
    iter = 0;

    while (rel_change > epsilon) && (iter < maxIter)
        iter = iter + 1;

        % Gradient of f_log(s)
        grad_norm2 = sum(grad.^2);

        % ---- Armijo backtracking line search (ascent) ----
        alpha = alpha0;

        while true
            % trial step (ascent)
            s_trial = s + alpha * grad;

            % project to feasible set: s>=0, sum(s.^2)<=P_T
            s_trial = project_nonneg_l2ball(s_trial, P_T);

            % stable objective and gradient at trial
            [f_trial, grad_trial] = flog_and_grad_from_s(c, h, s_trial, cos_term);

            % Armijo condition for ascent
            if f_trial >= f_prev + c1 * alpha * grad_norm2
                break;
            end

            alpha = alpha * betaLS;
            if alpha < 1e-16
                break;
            end
        end

        % accept
        s = s_trial;
        grad = grad_trial;

        % convergence check
        rel_change = abs(f_trial - f_prev) / max(abs(f_prev), 1e-12);
        f_prev = f_trial;
    end

    % store optimized waveform amplitudes
    DNN_waveform_optimization(sample_idx, :) = s;

    % Progress display
    if mod(sample_idx, round(Num/10)) == 0
        fprintf('Progress = %d%%\n', round((sample_idx/Num)*100));
    end
end

% SAVE SECTION
HS_data = [H_fulldata, DNN_waveform_optimization];
floor_val = 1e-12;
DNN_dB = 20 * log10(max(H_fulldata, floor_val));
HS_data_dB = [DNN_dB, DNN_waveform_optimization];

writematrix(HS_data, 'HS_data_linear.csv');
writematrix(HS_data_dB, 'HS_data_dB.csv');
fprintf('Process Complete. Files saved.\n');

% ============================================================
% Helper: stable log-mean-exp objective and gradient
%
%   f_log(s) = log( (1/Q) * sum_q exp(x_q) )
%   x_q      = c * sum_n s_n h_n cos_nq
%
% Stable computation:
%   m = max(x)
%   f_log = m + log(sum(exp(x-m))) - log(Q)
%
% Gradient:
%   w_q = exp(x_q - m) / sum_j exp(x_j - m)
%   df/ds_n = c * h_n * sum_q w_q cos_nq
%
% Inputs:
%   c        scalar
%   h, s     (1xN)
%   cos_term (N x Q)
%
% Outputs:
%   f_log    scalar
%   grad     (1xN)
% ============================================================
function [f_log, grad] = flog_and_grad_from_s(c, h, s, cos_term)
    h = h(:).';
    s = s(:).';

    [~, Q] = size(cos_term);

    % x_q = c * sum_n s_n h_n cos_nq
    x = c * ((s .* h) * cos_term);    % (1xQ)

    % Stable log-sum-exp / log-mean-exp
    m = max(x);
    z = exp(x - m);                   % shifted exponentials
    Z = sum(z);

    f_log = m + log(Z) - log(Q);

    % Softmax-like weights
    w = z / Z;                        % (1xQ)

    % Gradient of log-mean-exp
    grad = c * ( h .* ((cos_term * w(:))') );   % (1xN)
end

% ============================================================
% Helper: projection onto {s >= 0, sum(s.^2) <= P}
% ============================================================
function s_proj = project_nonneg_l2ball(s, P)
    u = max(s, 0);            % enforce nonnegativity
    pwr = sum(u.^2);
    if pwr > P && pwr > 0
        s_proj = sqrt(P/pwr) * u;  % scale to satisfy power
    else
        s_proj = u;
    end
end