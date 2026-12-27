% Optimized Waveform Generator Using Latin Hypercube Sampling method. (LHS 기반 샘플링)
%
% Outputs a Num x 32 matrix (.csv) dataset where each row represents each training data;
% (1) The first 16 columns: input channel response (h) [linear and dB saved separately]
% (2) The second 16 columns: optimized waveform amplitudes (s) from SCP-QCLP
%
% NOTE: Numerical stability added via shifted-exp (log-sum-exp trick).
%       The SCP-QCLP update is invariant to global scaling of exp-weights due to normalization,
%       so the iterate s_{k+1} is unchanged in exact arithmetic.

clear; clc; rng(1);

%%%%% Initial Setting %%%%%
f_c = 915*10^6;            % Central frequency
N = 16;                    % Number of frequency tones
B = [910*10^6, 920*10^6];  % Bandwidth
Delta_f = (B(2) - B(1)) / N;
P_T = 1;                   % Maximum Power Constraint

f = B(1)+Delta_f : Delta_f : B(2);
omega = 2 * pi * f;
T = 1 / Delta_f;

% Rectenna / diode params
R_s = 50;
I_0 = 5e-3;          %(not used in this exponential objective)
V_0 = 25.86e-3;      % thermal voltage (now physically small)
eta = 1.05;

% Phases (kept for completeness; here psi+phi = 0)
psi = zeros(1, N);
phi = -psi;

%%%%% LHS Data Generation %%%%%
Num = 50000;
lb = 0.001; ub = 0.5;

Q = 100000;
Delta_t = T/Q;
time_vec = (1:Q) * Delta_t;  % 1xQ

% Generate LHS matrix
h_samples = lb + (ub - lb) * lhsdesign(Num, N);

% Precompute cosine terms ONCE (IMPORTANT)
args = omega' * time_vec + (psi + phi)';   % NxQ
cos_term = cos(args);                      % NxQ

% Constant in exponent
c = sqrt(2*R_s)/(eta*V_0);

% PRE-ALLOCATION
H_fulldata = zeros(Num, N);
DNN_waveform_optimization = zeros(Num, N);

% Solver settings
epsilon = 1e-7;

% ===================== Main Loop =====================
for sample_idx = 1:Num
    h = h_samples(sample_idx, :);
    H_fulldata(sample_idx, :) = h;

    % ----- SCP-QCLP init -----
    s = sqrt(P_T/N) * ones(1, N);

    % ----- initial objective proxy (use log-mean-exp for stability) -----
    x = c * ((s .* h) * cos_term);     % 1xQ
    m = max(x);
    logf_prev = m + log(mean(exp(x - m)));  % log(mean(exp(x))) stable

    relchg = Inf;
    iter = 0;

    % ================= SCP-QCLP Iterations =================
    while relchg > epsilon
        % ---- shifted exp weights w_q = exp(x_q - max x) to avoid overflow ----
        % NOTE: scaling exp(max x) cancels in the QCLP normalization, so update is unchanged.
        x = c * ((s .* h) * cos_term);   % 1xQ
        m = max(x);
        w = exp(x - m);                  % 1xQ, <= 1

        % ---- beta computation using shifted weights ----
        beta = c * ( h .* ( (cos_term * w(:))' / Q ) );  % 1xN

        % ---- closed-form QCLP amplitude update ----
        s = sqrt(P_T / sum(beta.^2)) * beta;

        % ---- convergence check using log objective (stable) ----
        x_new = c * ((s .* h) * cos_term);
        m2 = max(x_new);
        logf_new = m2 + log(mean(exp(x_new - m2)));

        relchg = abs(logf_new - logf_prev) / max(abs(logf_prev), 1e-12);
        logf_prev = logf_new;

        iter = iter + 1;
    end

    DNN_waveform_optimization(sample_idx, :) = s;

    % Progress Display
    if mod(sample_idx, round(Num/10)) == 0
        fprintf('Progress = %d%%\n', round((sample_idx/Num)*100));
    end
end

% ===================== SAVE SECTION =====================
HS_data = [H_fulldata, DNN_waveform_optimization];

floor_val = 1e-12;
DNN_dB = 20 * log10(max(H_fulldata, floor_val));
HS_data_dB = [DNN_dB, DNN_waveform_optimization];

writematrix(HS_data, 'HS_data_linear.csv');
writematrix(HS_data_dB, 'HS_data_dB.csv');

fprintf('Process Complete. Files saved.\n');