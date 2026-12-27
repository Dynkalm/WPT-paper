function out = phi_peak_approximation(h, s, alpha, omega, time_vec, T)
% Quadratic correction approximation retaining neighboring carrier cycles.
% Inputs match the existing phi correction analysis.m convention:
%   r = phi_peak_approximation(H(k,:), S_star(k,:), cfg.c, ...
%                              cfg.omega, cfg.time_vec, cfg.T);
% All predictions use h, s, and the time grid; no fit to exact phi is made.
% The exact sampled correction is evaluated for comparison, not prediction.
% This helper implements the formulas validated in the accompanying Python
% study. MATLAB execution has not been performed in this environment.

h = h(:).'; s = s(:).'; omega = omega(:).'; time_vec = time_vec(:).';
assert(numel(h) == numel(s) && numel(h) == numel(omega));
assert(all(h >= 0) && all(s >= 0) && alpha > 0 && T > 0);
a = h .* s;
A = sum(a);
assert(A > 0);
omega_bar = sum(a .* omega) / A;
delta = omega - omega_bar;
sigma2 = sum(a .* delta.^2) / A;
tau = mod(time_vec + T/2, T) - T/2;
theta = mod(omega_bar * tau + pi, 2*pi) - pi;

logw = -alpha * A/2 * (theta.^2 + sigma2 * tau.^2);
w = exp(logw - max(logw)); w = w/sum(w);
out.U = sum(w .* theta.^2);
out.V = sum(w .* theta .* tau);
out.Z = sum(w .* tau.^2);
out.phi = 1 - (out.U + 2*delta*out.V + delta.^2*out.Z)/2;
out.single_peak = exp(-omega.^2/(2*alpha*sum(a.*omega.^2)));

basis = cos(omega.' * time_vec);
x = alpha * a * basis;
we = exp(x-max(x)); we = we/sum(we);
out.exact_phi = (basis * we.').';
out.max_abs_error = max(abs(out.phi-out.exact_phi));
actual_range = max(out.exact_phi)-min(out.exact_phi);
out.relative_range_error = abs(max(out.phi)-min(out.phi)-actual_range) ...
                           / max(actual_range, realmin);
end
