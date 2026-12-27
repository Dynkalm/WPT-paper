% =========================================================================
% phi_correction_factor_analysis.m
%
% PURPOSE
%   Quantify the tone-wise variation of the correction factor
%
%       phi_n(s*) = sum_q w_q(s*) cos(2*pi*f_n*t_q),
%
%   where
%
%       w_q(s*) = exp(x_q(s*) - max_q x_q(s*))
%                 -----------------------------------
%                 sum_r exp(x_r(s*) - max_q x_q(s*)).
%
%   The script:
%     1) generates LHS channel-magnitude vectors h,
%     2) solves each channel with log-stable SCP-QCLP,
%     3) evaluates phi_n(s*) exactly using normalized softmax weights,
%     4) computes active-tone correction-factor statistics,
%     5) generates a two-panel publication figure:
%           (a) normalized-phi heatmap,
%           (b) empirical CDF of directional cosine gamma_phi,
%     6) exports a 4-metric summary table and detailed results.
%
% TIME/PHASOR CONVENTION
%   Real waveform uses cos(omega_n t + psi_n + varphi_n), corresponding
%   to the e^{+j omega t} convention. Here varphi_n = -psi_n, so the
%   propagation/channel phase is canceled.
%
% IMPORTANT
%   NumChannels is the number of LHS channel realizations.
%   N = 16 is the number of tones/transmitters.
%
% OUTPUT FILES
%   phi_channel_detail.csv
%   phi_summary_table.csv
%   phi_analysis_results.mat
%   phi_correction_factor_figure.png
%   phi_correction_factor_figure.pdf
%   phi_correction_factor_figure.fig
%
% =========================================================================

clear;
clc;
close all;
rng(1, 'twister');

%% ========================================================================
%  1. USER SETTINGS
% =========================================================================

cfg = struct();

% ----------------------- System parameters -------------------------------
cfg.f_c = 915e6;                       % nominal center frequency [Hz]
cfg.N   = 16;                          % number of tones
cfg.B   = [910e6, 920e6];              % frequency band [Hz]

cfg.Delta_f = (cfg.B(2) - cfg.B(1)) / cfg.N;
cfg.f       = cfg.B(1) + cfg.Delta_f : ...
              cfg.Delta_f : cfg.B(2);  % 1 x N [Hz]
cfg.omega   = 2*pi*cfg.f;              % 1 x N [rad/s]
cfg.T       = 1/cfg.Delta_f;           % common period [s]

% ----------------------- Transmit-power constraint -----------------------
cfg.P_T = 10;                          % sum_n s_n^2 <= P_T

% ----------------------- Rectenna parameters -----------------------------
cfg.R_s = 50;                          % source resistance [ohm]
cfg.V_0 = 25.86e-3;                    % thermal voltage [V]
cfg.eta = 1.05;                        % diode ideality factor [-]

% alpha/c in exponent:
% sqrt(2 R_s)/(eta V_0)
%
% Units:
%   sqrt(ohm)/V multiplied by amplitude representation used in the model.
%   Under the manuscript's signal normalization, x_q is dimensionless.
cfg.c = sqrt(2*cfg.R_s)/(cfg.eta*cfg.V_0);

% ----------------------- Phase alignment --------------------------------
cfg.psi       = zeros(1, cfg.N);
cfg.tx_phase  = -cfg.psi;

% ----------------------- LHS channel ensemble ----------------------------
% 500 is sufficient for the revision statistics.
% Increase to 1000 after first checking runtime and convergence.
cfg.NumChannels = 500;

cfg.h_lb = 0.001;
cfg.h_ub = 1.0;

% ----------------------- Time discretization -----------------------------
cfg.Q = 100000;

cfg.Delta_t  = cfg.T/cfg.Q;
cfg.time_vec = (1:cfg.Q)*cfg.Delta_t;  % q = 1,...,Q

% ----------------------- SCP-QCLP stopping -------------------------------
cfg.rel_log_tol = 1e-7;
cfg.max_iter    = 500;

% Tiny negative beta values caused only by roundoff are clipped to zero.
% A materially negative beta component triggers a warning.
cfg.beta_roundoff_tol = 1e-12;

% ----------------------- Active-tone definition --------------------------
% Tone n is active if
%
%      s_n* >= active_rel_tol * max_m s_m*.
%
% Since the expected dominant solution is dense, almost all tones should
% normally be active. This rule protects the statistics from numerical
% near-zero amplitudes.
cfg.active_rel_tol = 1e-6;

% phi_n must also be positive for the positive-tone max/min ratio.
cfg.phi_positive_tol = 1e-12;

% ----------------------- Heatmap settings --------------------------------
% The summary statistics use all NumChannels.
% The heatmap displays a representative stratified subset.
cfg.NumHeatmapChannels = cfg.NumChannels;

% Heatmap color limits are based on these pooled percentiles.
cfg.heatmap_percentiles = [1, 99];

% ----------------------- Figure/export settings --------------------------
cfg.figure_width_px  = 1500;
cfg.figure_height_px = 570;
cfg.export_dpi       = 400;

cfg.output_prefix = 'phi_correction_factor';

%% ========================================================================
%  2. INPUT VALIDATION
% =========================================================================

assert(numel(cfg.f) == cfg.N, ...
    'Frequency-vector length does not equal N.');

assert(cfg.P_T > 0, ...
    'P_T must be positive.');

assert(cfg.h_lb > 0 && cfg.h_ub > cfg.h_lb, ...
    'Invalid channel-magnitude bounds.');

assert(cfg.Q >= 100, ...
    'Q is unexpectedly small.');

assert(cfg.NumChannels >= 2, ...
    'At least two channel samples are required.');

if exist('lhsdesign', 'file') ~= 2
    error(['lhsdesign is unavailable. The Statistics and Machine ', ...
           'Learning Toolbox is required for this script.']);
end

%% ========================================================================
%  3. PRECOMPUTE TIME-BASIS MATRIX
% =========================================================================

fprintf('Precomputing cosine basis: N = %d, Q = %d...\n', ...
    cfg.N, cfg.Q);

args = cfg.omega.'*cfg.time_vec + ...
       (cfg.psi + cfg.tx_phase).';      % N x Q

cos_term = cos(args);                   % N x Q

% Dimensional sanity check:
% omega [rad/s] * t [s] gives radians, hence cosine is dimensionless.
assert(all(size(cos_term) == [cfg.N, cfg.Q]), ...
    'Unexpected cosine-matrix dimensions.');

%% ========================================================================
%  4. GENERATE LHS CHANNELS
% =========================================================================

fprintf('Generating %d LHS channel vectors in [%g, %g]...\n', ...
    cfg.NumChannels, cfg.h_lb, cfg.h_ub);

unit_lhs = lhsdesign(cfg.NumChannels, cfg.N, ...
    'criterion', 'maximin', ...
    'iterations', 20);

H = cfg.h_lb + (cfg.h_ub - cfg.h_lb)*unit_lhs;  % K x N

%% ========================================================================
%  5. PREALLOCATE RESULTS
% =========================================================================

K = cfg.NumChannels;
N = cfg.N;

S_star          = NaN(K, N);
Phi_star        = NaN(K, N);
Phi_normalized  = NaN(K, N);
Active_mask     = false(K, N);

iterations      = zeros(K, 1);
converged       = false(K, 1);
final_logf      = NaN(K, 1);
power_error     = NaN(K, 1);
min_beta        = NaN(K, 1);

% Per-channel statistics
active_count       = zeros(K, 1);
phi_active_min     = NaN(K, 1);
phi_active_max     = NaN(K, 1);
phi_active_mean    = NaN(K, 1);
phi_active_range   = NaN(K, 1);
phi_active_var     = NaN(K, 1);
phi_active_std     = NaN(K, 1);
phi_active_cv      = NaN(K, 1);
phi_positive_ratio = NaN(K, 1);
gamma_phi          = NaN(K, 1);
directional_dev    = NaN(K, 1);

% Optional channel descriptors useful for later reality checks
h_mean          = mean(H, 2);
h_std           = std(H, 0, 2);
h_cv            = h_std ./ max(abs(h_mean), eps);
h_dynamic_ratio = max(H, [], 2) ./ min(H, [], 2);

%% ========================================================================
%  6. MAIN CHANNEL LOOP
% =========================================================================

fprintf('\nRunning SCP-QCLP and phi analysis...\n');

progress_step = max(1, floor(K/20));

for k = 1:K

    h = H(k, :);

    % ---------------------------------------------------------------------
    % Uniform feasible initialization
    % ---------------------------------------------------------------------
    s = sqrt(cfg.P_T/cfg.N)*ones(1, cfg.N);

    % Stable initial log-mean-exp objective
    x = cfg.c*((s.*h)*cos_term);        % 1 x Q
    logf_prev = stable_logmeanexp(x);

    relchg = Inf;
    iter   = 0;
    local_min_beta = Inf;

    % ---------------------------------------------------------------------
    % Log-stable SCP-QCLP iterations
    % ---------------------------------------------------------------------
    while relchg > cfg.rel_log_tol && iter < cfg.max_iter

        x = cfg.c*((s.*h)*cos_term);    % dimensionless, 1 x Q
        m = max(x);

        % Shifted but not normalized exponential weights.
        % Global scaling cancels in the normalized QCLP update.
        shifted_exp = exp(x - m);       % 1 x Q, each in (0,1]

        beta = cfg.c * ...
            (h .* ((cos_term*shifted_exp(:)).'/cfg.Q));  % 1 x N

        local_min_beta = min(local_min_beta, min(beta));

        % Handle tiny roundoff-scale negative entries only.
        beta_scale = max(max(abs(beta)), 1);
        tiny_negative = beta < 0 & ...
            beta >= -cfg.beta_roundoff_tol*beta_scale;

        beta(tiny_negative) = 0;

        if any(beta < 0)
            warning(['Channel %d: beta contains materially negative ', ...
                     'components. min(beta) = %.3e.'], ...
                     k, min(beta));
        end

        beta_norm = norm(beta, 2);

        if ~isfinite(beta_norm) || beta_norm <= realmin
            warning('Channel %d: invalid beta norm; terminating.', k);
            break;
        end

        % Closed-form power-boundary update
        s_new = sqrt(cfg.P_T)*beta/beta_norm;

        % The amplitude problem imposes s >= 0.
        if any(s_new < -1e-10)
            warning(['Channel %d produced a materially negative ', ...
                     'amplitude. Results for this channel are flagged.'], k);
        end

        % Clip only tiny negative numerical noise.
        s_new(s_new < 0 & s_new >= -1e-10) = 0;

        % Re-normalize after possible roundoff clipping.
        s_new_norm = norm(s_new, 2);

        if s_new_norm <= realmin
            warning('Channel %d: zero-amplitude update.', k);
            break;
        end

        s_new = sqrt(cfg.P_T)*s_new/s_new_norm;

        % Stable objective at new iterate
        x_new = cfg.c*((s_new.*h)*cos_term);
        logf_new = stable_logmeanexp(x_new);

        relchg = abs(logf_new - logf_prev) / ...
                 max(abs(logf_prev), 1e-12);

        s         = s_new;
        logf_prev = logf_new;
        iter      = iter + 1;
    end

    % ---------------------------------------------------------------------
    % Store endpoint diagnostics
    % ---------------------------------------------------------------------
    S_star(k, :)      = s;
    iterations(k)     = iter;
    final_logf(k)     = logf_prev;
    converged(k)      = relchg <= cfg.rel_log_tol;
    power_error(k)    = abs(sum(s.^2) - cfg.P_T);
    min_beta(k)       = local_min_beta;

    % ---------------------------------------------------------------------
    % Exact normalized softmax weights at s*
    %
    % Manuscript definition:
    %
    %   w_q = exp(x_q - m) / sum_r exp(x_r - m)
    %   phi = sum_q w_q c_q
    %
    % In matrix form:
    %
    %   phi = (cos_term * w(:))'
    % ---------------------------------------------------------------------
    x_star = cfg.c*((s.*h)*cos_term);
    m_star = max(x_star);

    shifted_star = exp(x_star - m_star);
    shifted_sum  = sum(shifted_star);

    if ~isfinite(shifted_sum) || shifted_sum <= realmin
        warning('Channel %d: invalid softmax normalization.', k);
        continue;
    end

    softmax_w = shifted_star/shifted_sum;       % 1 x Q, sum = 1

    phi_star = (cos_term*softmax_w(:)).';       % 1 x N

    Phi_star(k, :) = phi_star;

    % ---------------------------------------------------------------------
    % Define active tones from optimized amplitudes
    % ---------------------------------------------------------------------
    amp_threshold = cfg.active_rel_tol*max(abs(s));
    active = s >= amp_threshold;

    Active_mask(k, :) = active;
    active_count(k)   = nnz(active);

    if active_count(k) < 2
        warning('Channel %d has fewer than two active tones.', k);
        continue;
    end

    phi_A = phi_star(active);
    h_A   = h(active);

    % ---------------------------------------------------------------------
    % Channel-wise mean normalization for heatmap
    % ---------------------------------------------------------------------
    phi_scale = mean(phi_A);

    if abs(phi_scale) <= cfg.phi_positive_tol
        % Fallback scale if active-tone mean is numerically near zero.
        phi_scale = mean(abs(phi_A));
    end

    if abs(phi_scale) <= realmin
        warning('Channel %d: phi normalization scale is zero.', k);
        continue;
    end

    Phi_normalized(k, active) = phi_A/phi_scale;

    % ---------------------------------------------------------------------
    % Per-channel active-tone statistics
    % ---------------------------------------------------------------------
    phi_active_min(k)   = min(phi_A);
    phi_active_max(k)   = max(phi_A);
    phi_active_mean(k)  = mean(phi_A);
    phi_active_range(k) = max(phi_A) - min(phi_A);

    % Population variance over the 16-tone structure, not estimator
    % uncertainty. Therefore normalize by N rather than N-1.
    phi_active_var(k) = var(phi_A, 1);
    phi_active_std(k) = sqrt(phi_active_var(k));

    phi_active_cv(k) = phi_active_std(k) / ...
        max(abs(phi_active_mean(k)), cfg.phi_positive_tol);

    % Positive-tone max/min ratio
    positive_active_phi = phi_A(phi_A > cfg.phi_positive_tol);

    if numel(positive_active_phi) == numel(phi_A)
        phi_positive_ratio(k) = ...
            max(positive_active_phi)/min(positive_active_phi);
    else
        % Keep NaN and flag this channel in the detailed output.
        phi_positive_ratio(k) = NaN;
    end

    % ---------------------------------------------------------------------
    % Directional cosine:
    %
    % gamma_phi = cos(h_A, h_A .* phi_A)
    %
    % A value near one means the correction factor barely rotates the
    % channel-proportional direction.
    % ---------------------------------------------------------------------
    corrected_direction = h_A.*phi_A;

    denom = norm(h_A, 2)*norm(corrected_direction, 2);

    if denom > realmin
        gamma_val = dot(h_A, corrected_direction)/denom;

        % Protect against floating-point values such as 1 + 1e-16.
        gamma_val = min(max(gamma_val, -1), 1);

        gamma_phi(k)       = gamma_val;
        directional_dev(k) = 1 - gamma_val;
    end

    % ---------------------------------------------------------------------
    % Progress
    % ---------------------------------------------------------------------
    if mod(k, progress_step) == 0 || k == K
        fprintf(['  %5d / %5d channels complete ', ...
                 '(%.1f%%), convergence rate = %.2f%%\n'], ...
                 k, K, 100*k/K, 100*mean(converged(1:k)));
    end
end

%% ========================================================================
%  7. QUALITY CHECKS
% =========================================================================

valid_metric_mask = ...
    converged & ...
    active_count >= 2 & ...
    isfinite(phi_active_range) & ...
    isfinite(phi_active_cv) & ...
    isfinite(gamma_phi);

num_valid = nnz(valid_metric_mask);

fprintf('\n============================================================\n');
fprintf('Run summary\n');
fprintf('============================================================\n');
fprintf('Requested channels       : %d\n', K);
fprintf('Converged channels       : %d\n', nnz(converged));
fprintf('Valid statistical rows   : %d\n', num_valid);
fprintf('Median iterations        : %.1f\n', ...
    median(iterations(converged)));
fprintf('Maximum power error      : %.3e\n', ...
    max(power_error, [], 'omitnan'));
fprintf('Minimum observed beta    : %.3e\n', ...
    min(min_beta, [], 'omitnan'));

if num_valid < 0.95*K
    warning(['Fewer than 95%% of channels produced complete valid ', ...
             'statistics. Inspect phi_channel_detail.csv.']);
end

% Positive-ratio availability
valid_ratio_mask = valid_metric_mask & isfinite(phi_positive_ratio);

fprintf('Valid positive ratios    : %d / %d\n', ...
    nnz(valid_ratio_mask), num_valid);

%% ========================================================================
%  8. BUILD DETAILED CHANNEL TABLE
% =========================================================================

channel_index = (1:K).';

detail_table = table( ...
    channel_index, ...
    converged, ...
    iterations, ...
    final_logf, ...
    active_count, ...
    power_error, ...
    min_beta, ...
    h_mean, ...
    h_std, ...
    h_cv, ...
    h_dynamic_ratio, ...
    phi_active_min, ...
    phi_active_max, ...
    phi_active_mean, ...
    phi_active_range, ...
    phi_active_var, ...
    phi_active_std, ...
    phi_active_cv, ...
    phi_positive_ratio, ...
    gamma_phi, ...
    directional_dev, ...
    'VariableNames', { ...
    'ChannelIndex', ...
    'Converged', ...
    'Iterations', ...
    'FinalLogObjective', ...
    'ActiveToneCount', ...
    'PowerConstraintError', ...
    'MinimumBetaObserved', ...
    'ChannelMean', ...
    'ChannelStd', ...
    'ChannelCV', ...
    'ChannelMaxMinRatio', ...
    'PhiActiveMin', ...
    'PhiActiveMax', ...
    'PhiActiveMean', ...
    'PhiActiveRange', ...
    'PhiActiveVariance', ...
    'PhiActiveStd', ...
    'PhiActiveCV', ...
    'PhiPositiveMaxMinRatio', ...
    'DirectionalCosineGammaPhi', ...
    'DirectionalDeviationOneMinusGamma'});

writetable(detail_table, 'phi_channel_detail.csv');

%% ========================================================================
%  9. BUILD 4-METRIC x 4-SUMMARY TABLE
%
%  Columns:
%    Mean
%    Median
%    TailPercentile
%    WorstCase
%
%  For spread/error metrics:
%    TailPercentile = 95th percentile
%    WorstCase      = maximum
%
%  For directional cosine:
%    TailPercentile = 5th percentile
%    WorstCase      = minimum
% =========================================================================

range_values = phi_active_range(valid_metric_mask);
cv_values    = phi_active_cv(valid_metric_mask);
ratio_values = phi_positive_ratio(valid_ratio_mask);
gamma_values = gamma_phi(valid_metric_mask);

metric_names = { ...
    'Active-tone range of phi_n(s*)'; ...
    'Active-tone coefficient of variation'; ...
    'Positive-tone max/min ratio'; ...
    'Directional cosine gamma_phi'};

summary_mean = [ ...
    mean(range_values, 'omitnan'); ...
    mean(cv_values, 'omitnan'); ...
    mean(ratio_values, 'omitnan'); ...
    mean(gamma_values, 'omitnan')];

summary_median = [ ...
    median(range_values, 'omitnan'); ...
    median(cv_values, 'omitnan'); ...
    median(ratio_values, 'omitnan'); ...
    median(gamma_values, 'omitnan')];

summary_tail = [ ...
    empirical_percentile(range_values, 95); ...
    empirical_percentile(cv_values, 95); ...
    empirical_percentile(ratio_values, 95); ...
    empirical_percentile(gamma_values, 5)];

summary_worst = [ ...
    max(range_values, [], 'omitnan'); ...
    max(cv_values, [], 'omitnan'); ...
    max(ratio_values, [], 'omitnan'); ...
    min(gamma_values, [], 'omitnan')];

tail_definition = { ...
    '95th percentile'; ...
    '95th percentile'; ...
    '95th percentile'; ...
    '5th percentile'};

worst_definition = { ...
    'Maximum'; ...
    'Maximum'; ...
    'Maximum'; ...
    'Minimum'};

summary_table = table( ...
    metric_names, ...
    summary_mean, ...
    summary_median, ...
    summary_tail, ...
    summary_worst, ...
    tail_definition, ...
    worst_definition, ...
    'VariableNames', { ...
    'Metric', ...
    'Mean', ...
    'Median', ...
    'TailPercentile', ...
    'WorstCase', ...
    'TailDefinition', ...
    'WorstDefinition'});

writetable(summary_table, 'phi_summary_table.csv');

fprintf('\n4-metric summary table:\n');
disp(summary_table(:, 1:5));

%% ========================================================================
%  10. SELECT REPRESENTATIVE CHANNELS FOR HEATMAP
%
%  Sort all valid channels by active-tone CV, then choose evenly spaced
%  order statistics. This displays the full best-to-worst variation range
%  without plotting all K rows.
% =========================================================================

valid_indices = find(valid_metric_mask);

[~, cv_sort_order] = sort(phi_active_cv(valid_indices), 'ascend');
sorted_indices = valid_indices(cv_sort_order);

num_heat = min(cfg.NumHeatmapChannels, numel(sorted_indices));

selection_positions = round(linspace(1, numel(sorted_indices), num_heat));
selection_positions = unique(selection_positions, 'stable');

heat_indices = sorted_indices(selection_positions);
heat_phi      = Phi_normalized(heat_indices, :);

% Sort displayed rows from low to high CV.
[~, local_order] = sort(phi_active_cv(heat_indices), 'ascend');
heat_indices = heat_indices(local_order);
heat_phi     = heat_phi(local_order, :);

%% ========================================================================
%  11. ROBUST HEATMAP COLOR LIMITS
% =========================================================================

pooled_heat_values = heat_phi(isfinite(heat_phi));

if isempty(pooled_heat_values)
    error('No finite normalized-phi values are available for the heatmap.');
end

low_lim  = empirical_percentile( ...
    pooled_heat_values, cfg.heatmap_percentiles(1));

high_lim = empirical_percentile( ...
    pooled_heat_values, cfg.heatmap_percentiles(2));

% Make limits symmetric about one for honest visual comparison.
half_span = max([1-low_lim, high_lim-1, 1e-6]);

color_limits = [1-half_span, 1+half_span];

%% ========================================================================
%  12. EMPIRICAL CDF OF DIRECTIONAL COSINE
% =========================================================================

gamma_plot = sort(gamma_values(:));
gamma_plot = gamma_plot(isfinite(gamma_plot));

cdf_y = (1:numel(gamma_plot)).'/numel(gamma_plot);

%% ========================================================================
%  13. TWO-PANEL PUBLICATION FIGURE
% =========================================================================

fig = figure( ...
    'Color', 'w', ...
    'Position', [100, 100, cfg.figure_width_px, cfg.figure_height_px]);

layout = tiledlayout(fig, 1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

% -------------------------------------------------------------------------
% Panel (a): normalized correction-factor heatmap
% -------------------------------------------------------------------------
ax1 = nexttile(layout, 1);

heat_handle = imagesc(ax1, 1:N, 1:size(heat_phi, 1), heat_phi);

set(heat_handle, ...
    'AlphaData', isfinite(heat_phi));

set(ax1, ...
    'YDir', 'normal', ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'TickDir', 'out');

colormap(ax1, parula(256));
clim(ax1, color_limits);

cb = colorbar(ax1);
cb.Label.String = ...
    '\phi_n(s^\ast) / active-tone mean';
cb.Label.Interpreter = 'tex';
cb.FontName = 'Times New Roman';
cb.FontSize = 14;

xlabel(ax1, 'Tone index, n', ...
    'Interpreter', 'tex');

ylabel(ax1, 'Representative LHS channels', ...
    'Interpreter', 'tex');

title(ax1, ...
    '(a) Normalized active-tone correction factors', ...
    'FontWeight', 'normal');

xticks(ax1, 1:N);

% Do not overcrowd y-axis.
num_y_ticks = min(6, size(heat_phi, 1));
yticks(ax1, round(linspace(1, size(heat_phi, 1), num_y_ticks)));

% Add a visual line indicating the ideal normalized value in colorbar only.
% The heatmap itself should remain uncluttered.

% -------------------------------------------------------------------------
% Panel (b): empirical CDF of directional cosine
% -------------------------------------------------------------------------
ax2 = nexttile(layout, 2);

stairs(ax2, gamma_plot, cdf_y, ...
    'LineWidth', 2.0);

hold(ax2, 'on');

gamma_median = median(gamma_plot, 'omitnan');
gamma_worst  = min(gamma_plot, [], 'omitnan');

xline(ax2, gamma_median, '--', ...
    sprintf('Median = %.6f', gamma_median), ...
    'LabelVerticalAlignment', 'top', ...
    'LabelHorizontalAlignment', 'left', ...
    'LineWidth', 1.2, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14);

xline(ax2, gamma_worst, ':', ...
    sprintf('Minimum = %.6f', gamma_worst), ...
    'LabelVerticalAlignment', 'bottom', ...
    'LabelHorizontalAlignment', 'left', ...
    'LineWidth', 1.2, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14);

hold(ax2, 'off');

set(ax2, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14, ...
    'LineWidth', 1.0, ...
    'Box', 'on', ...
    'TickDir', 'out');

grid(ax2, 'on');

xlabel(ax2, ...
    'Directional cosine, \gamma_\phi', ...
    'Interpreter', 'tex');

ylabel(ax2, ...
    'Empirical cumulative probability', ...
    'Interpreter', 'tex');

title(ax2, ...
    '(b) Directional preservation across channels', ...
    'FontWeight', 'normal');

ylim(ax2, [0, 1]);

% Tight but honest x-axis around the observed range.
gamma_span = max(1 - gamma_worst, 1e-6);
x_lower = max(-1, gamma_worst - 0.05*gamma_span);
xlim(ax2, [x_lower, 1]);

% Overall title is optional. Comment out for journal insertion if preferred.
%{
title(layout, ...
    sprintf(['Correction-factor structure over %d LHS channels ', ...
             '(N = %d tones)'], ...
             num_valid, cfg.N), ...
    'FontName', 'Times New Roman', ...
    'FontSize', 14, ...
    'FontWeight', 'normal');
%}

%% ========================================================================
%  14. EXPORT FIGURE
% =========================================================================

png_name = [cfg.output_prefix, '_figure.png'];
pdf_name = [cfg.output_prefix, '_figure.pdf'];
fig_name = [cfg.output_prefix, '_figure.fig'];

exportgraphics(fig, png_name, ...
    'Resolution', cfg.export_dpi);

exportgraphics(fig, pdf_name, ...
    'ContentType', 'vector');

savefig(fig, fig_name);

%% ========================================================================
%  15. SAVE COMPLETE NUMERICAL RESULTS
% =========================================================================

save('phi_analysis_results.mat', ...
    'cfg', ...
    'H', ...
    'S_star', ...
    'Phi_star', ...
    'Phi_normalized', ...
    'Active_mask', ...
    'iterations', ...
    'converged', ...
    'final_logf', ...
    'power_error', ...
    'min_beta', ...
    'active_count', ...
    'phi_active_min', ...
    'phi_active_max', ...
    'phi_active_mean', ...
    'phi_active_range', ...
    'phi_active_var', ...
    'phi_active_std', ...
    'phi_active_cv', ...
    'phi_positive_ratio', ...
    'gamma_phi', ...
    'directional_dev', ...
    'h_mean', ...
    'h_std', ...
    'h_cv', ...
    'h_dynamic_ratio', ...
    'heat_indices', ...
    'summary_table', ...
    '-v7.3');

% Optional separate matrices for easy external plotting
writematrix(H, 'phi_H_channels.csv');
writematrix(S_star, 'phi_S_star.csv');
writematrix(Phi_star, 'phi_raw_values.csv');
writematrix(Phi_normalized, 'phi_normalized_values.csv');

fprintf('\n============================================================\n');
fprintf('Analysis complete.\n');
fprintf('============================================================\n');
fprintf('Detailed results : phi_channel_detail.csv\n');
fprintf('Summary table    : phi_summary_table.csv\n');
fprintf('MAT results      : phi_analysis_results.mat\n');
fprintf('PNG figure       : %s\n', png_name);
fprintf('PDF figure       : %s\n', pdf_name);
fprintf('MATLAB figure    : %s\n', fig_name);

%% ========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function value = stable_logmeanexp(x)
%STABLE_LOGMEANEXP Numerically stable log(mean(exp(x))).
%
% Input:
%   x : real vector
%
% Output:
%   value = log(mean(exp(x)))

    x = x(:);
    m = max(x);

    shifted = exp(x - m);
    mean_shifted = mean(shifted);

    if ~isfinite(mean_shifted) || mean_shifted <= 0
        value = NaN;
        return;
    end

    value = m + log(mean_shifted);
end

function p = empirical_percentile(x, percentile)
%EMPIRICAL_PERCENTILE Linearly interpolated percentile without requiring
%prctile. NaN and Inf values are removed.
%
% percentile must be in [0,100].

    x = x(:);
    x = x(isfinite(x));
    x = sort(x);

    if isempty(x)
        p = NaN;
        return;
    end

    if percentile <= 0
        p = x(1);
        return;
    elseif percentile >= 100
        p = x(end);
        return;
    end

    n = numel(x);

    if n == 1
        p = x;
        return;
    end

    position = 1 + (n-1)*(percentile/100);

    lower_index = floor(position);
    upper_index = ceil(position);

    if lower_index == upper_index
        p = x(lower_index);
    else
        fraction = position - lower_index;
        p = x(lower_index) + ...
            fraction*(x(upper_index) - x(lower_index));
    end
end