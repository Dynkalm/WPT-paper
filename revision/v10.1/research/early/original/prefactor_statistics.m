% =========================================================================
% Prefactor Statistics at SCP-QCLP Endpoints
%
% PURPOSE:
%   Generate 500 channel samples using Latin hypercube sampling (LHS),
%   optimize the multisine waveform amplitudes using SCP-QCLP, and compute
%
%       prefactor = 1 / [2 * alpha * A(s*)]
%
%   where
%
%       alpha  = sqrt(2*R_s) / (eta*V_0)
%       A(s*)  = sum_n h_n s_n*
%
%   The script reports the minimum, median, mean, and maximum prefactor.
%
% OUTPUT FILES:
%   1) HS_data_linear_500.csv
%   2) HS_data_dB_500.csv
%   3) prefactor_statistics_500channels.csv
%   4) prefactor_summary_500channels.csv
%
% NOTE:
%   Numerical stability is improved using shifted exponentials and a
%   log-mean-exp objective evaluation.
% =========================================================================

clear;
clc;
rng(1);

%% ===================== Initial Settings =====================

f_c = 915e6;                    %#ok<NASGU> % Central frequency
N = 16;                                  % Number of tones
B = [910e6, 920e6];                      % Frequency range
Delta_f = (B(2) - B(1)) / N;
P_T = 10;                                % Transmit-power constraint

f = B(1) + Delta_f : Delta_f : B(2);
omega = 2 * pi * f;
T = 1 / Delta_f;

% Rectenna / diode parameters
R_s = 50;
I_0 = 5e-3;                     %#ok<NASGU> % Not used here
V_0 = 25.86e-3;
eta = 1.05;

% Phase-aligned formulation
psi = zeros(1, N);
phi = -psi;

%% ===================== LHS Settings =====================

Num = 500;                              % Number of LHS channels
lb = 0.001;
ub = 1;

Q = 100000;                             % Number of time samples
Delta_t = T / Q;
time_vec = (1:Q) * Delta_t;

% Generate LHS channel samples
h_samples = lb + (ub - lb) * lhsdesign(Num, N);

%% ===================== Precomputation =====================

% Precompute cosine matrix
args = omega' * time_vec + (psi + phi)';
cos_term = cos(args);                   % N x Q

% alpha in the theoretical derivation
alpha = sqrt(2 * R_s) / (eta * V_0);

%% ===================== Pre-allocation =====================

H_fulldata = zeros(Num, N);
DNN_waveform_optimization = zeros(Num, N);

A_values = zeros(Num, 1);
prefactor_values = zeros(Num, 1);
iteration_counts = zeros(Num, 1);
final_log_objectives = zeros(Num, 1);

%% ===================== Solver Settings =====================

epsilon = 1e-7;
max_iter = 10000;

%% ===================== Main Loop =====================

for sample_idx = 1:Num

    h = h_samples(sample_idx, :);
    H_fulldata(sample_idx, :) = h;

    % Uniform initialization
    s = sqrt(P_T / N) * ones(1, N);

    % Initial stable log-objective
    x = alpha * ((s .* h) * cos_term);
    x_max = max(x);

    logf_prev = x_max + log(mean(exp(x - x_max)));

    relchg = Inf;
    iter = 0;

    while relchg > epsilon && iter < max_iter

        % -------------------------------------------------------------
        % Shifted exponential weights
        % -------------------------------------------------------------
        x = alpha * ((s .* h) * cos_term);
        x_max = max(x);
        w = exp(x - x_max);

        % -------------------------------------------------------------
        % SCP-QCLP linear coefficient
        % -------------------------------------------------------------
        weighted_cosine_average = (cos_term * w(:))' / Q;

        beta = alpha * (h .* weighted_cosine_average);

        beta_norm_sq = sum(beta.^2);

        if ~isfinite(beta_norm_sq) || beta_norm_sq <= 0
            error(['Invalid beta norm at channel %d, iteration %d. ' ...
                   'beta_norm_sq = %.6e'], ...
                   sample_idx, iter, beta_norm_sq);
        end

        % -------------------------------------------------------------
        % Closed-form QCLP update
        % -------------------------------------------------------------
        s_new = sqrt(P_T / beta_norm_sq) * beta;

        if any(~isfinite(s_new))
            error('Non-finite waveform amplitude at channel %d.', ...
                  sample_idx);
        end

        % -------------------------------------------------------------
        % Stable log-objective evaluation
        % -------------------------------------------------------------
        x_new = alpha * ((s_new .* h) * cos_term);
        x_new_max = max(x_new);

        logf_new = x_new_max + log(mean(exp(x_new - x_new_max)));

        relchg = abs(logf_new - logf_prev) / ...
                 max(abs(logf_prev), 1e-12);

        s = s_new;
        logf_prev = logf_new;
        iter = iter + 1;
    end

    if iter >= max_iter
        warning(['Maximum iteration count reached at channel %d. ' ...
                 'Final relative change = %.6e'], ...
                 sample_idx, relchg);
    end

    % Save optimized amplitude vector
    DNN_waveform_optimization(sample_idx, :) = s;

    % -------------------------------------------------------------
    % Compute A(s*) and prefactor
    % -------------------------------------------------------------
    A_star = sum(h .* s);

    if ~isfinite(A_star) || A_star <= 0
        error('Invalid A(s*) at channel %d: %.6e', ...
              sample_idx, A_star);
    end

    prefactor = 1 / (2 * alpha * A_star);

    A_values(sample_idx) = A_star;
    prefactor_values(sample_idx) = prefactor;
    iteration_counts(sample_idx) = iter;
    final_log_objectives(sample_idx) = logf_prev;

    % Progress display
    if mod(sample_idx, max(1, round(Num / 10))) == 0
        fprintf('Progress = %3.0f%% (%d/%d channels)\n', ...
            100 * sample_idx / Num, sample_idx, Num);
    end
end

%% ===================== Prefactor Statistics =====================

prefactor_min = min(prefactor_values);
prefactor_median = median(prefactor_values);
prefactor_mean = mean(prefactor_values);
prefactor_max = max(prefactor_values);

prefactor_q05 = prctile(prefactor_values, 5);
prefactor_q25 = prctile(prefactor_values, 25);
prefactor_q75 = prctile(prefactor_values, 75);
prefactor_q95 = prctile(prefactor_values, 95);

fprintf('\n');
fprintf('============================================================\n');
fprintf('Prefactor statistics at SCP-QCLP endpoints\n');
fprintf('Definition: 1 / [2 alpha A(s*)]\n');
fprintf('Number of channels : %d\n', Num);
fprintf('alpha              : %.10e\n', alpha);
fprintf('Minimum            : %.10e\n', prefactor_min);
fprintf('5th percentile     : %.10e\n', prefactor_q05);
fprintf('25th percentile    : %.10e\n', prefactor_q25);
fprintf('Median             : %.10e\n', prefactor_median);
fprintf('Mean               : %.10e\n', prefactor_mean);
fprintf('75th percentile    : %.10e\n', prefactor_q75);
fprintf('95th percentile    : %.10e\n', prefactor_q95);
fprintf('Maximum            : %.10e\n', prefactor_max);
fprintf('============================================================\n');

fprintf('\nA(s*) statistics\n');
fprintf('Minimum            : %.10e\n', min(A_values));
fprintf('Median             : %.10e\n', median(A_values));
fprintf('Mean               : %.10e\n', mean(A_values));
fprintf('Maximum            : %.10e\n', max(A_values));

fprintf('\nIteration statistics\n');
fprintf('Minimum            : %d\n', min(iteration_counts));
fprintf('Median             : %.1f\n', median(iteration_counts));
fprintf('Mean               : %.2f\n', mean(iteration_counts));
fprintf('Maximum            : %d\n', max(iteration_counts));

%% ===================== Save Full Channel/Waveform Data =====================

HS_data = [H_fulldata, DNN_waveform_optimization];

floor_val = 1e-12;
H_data_dB = 20 * log10(max(H_fulldata, floor_val));
HS_data_dB = [H_data_dB, DNN_waveform_optimization];

writematrix(HS_data, 'HS_data_linear_500.csv');
writematrix(HS_data_dB, 'HS_data_dB_500.csv');

%% ===================== Save Channel-wise Prefactor Data =====================

prefactor_table = table( ...
    (1:Num)', ...
    A_values, ...
    prefactor_values, ...
    iteration_counts, ...
    final_log_objectives, ...
    'VariableNames', { ...
        'ChannelIndex', ...
        'A_star', ...
        'Prefactor', ...
        'IterationCount', ...
        'FinalLogObjective'});

writetable(prefactor_table, ...
    'prefactor_statistics_500channels.csv');

%% ===================== Save Summary Statistics =====================

summary_statistic = { ...
    'Minimum'; ...
    '5th percentile'; ...
    '25th percentile'; ...
    'Median'; ...
    'Mean'; ...
    '75th percentile'; ...
    '95th percentile'; ...
    'Maximum'};

summary_value = [ ...
    prefactor_min; ...
    prefactor_q05; ...
    prefactor_q25; ...
    prefactor_median; ...
    prefactor_mean; ...
    prefactor_q75; ...
    prefactor_q95; ...
    prefactor_max];

summary_table = table( ...
    summary_statistic, ...
    summary_value, ...
    'VariableNames', {'Statistic', 'PrefactorValue'});

writetable(summary_table, ...
    'prefactor_summary_500channels.csv');

fprintf('\nProcess complete.\n');
fprintf('Saved files:\n');
fprintf('  HS_data_linear_500.csv\n');
fprintf('  HS_data_dB_500.csv\n');
fprintf('  prefactor_statistics_500channels.csv\n');
fprintf('  prefactor_summary_500channels.csv\n');