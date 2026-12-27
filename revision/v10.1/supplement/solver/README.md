# Solver data dictionary

## Revised physical-scale pilot

- pilot_pairs.csv contains 76 cases for each of SCP, PGA and SQP. Columns prefixed MRT and uniform refer to the two initializations. The level is the received ceiling in dBm for controlled cases and the transmit power in mW for fixed cases. The objective L is the natural log of the exponential average. DC is in watts. nf and ng count objective and gradient calls. Paired differences subtract uniform from MRT. both_kkt_le_1e_6 selects runs whose two final KKT residuals pass this common threshold. The recorded times cover the entire solve. They do not measure the first threshold crossing.
- failed_runs.csv gives every primary return that failed the feasibility and projected-gradient screen. gap_L subtracts the final log objective from the best validated reference. An infeasible result is ineligible regardless of its score.
- pilot_corrections.csv reports the selected best endpoint in each case. phiCV divides the population standard deviation by the mean over positive amplitudes at least one millionth of the maximum amplitude. cosMRT compares the endpoint to the MRT direction. S is the maximum dimensionless peak and peak_V is the returned waveform's aligned input peak in volts.

Each solver maximizes L scaled by the reciprocal of log I0(x). Let g be this scaled gradient and P the projection onto the nonnegative unit ball. The normalized projected residual pg is the Euclidean norm of P(u+g)−u. The feasibility residual feas is the maximum of zero, the largest violation of nonnegativity, and the amount by which the amplitude norm exceeds one. A pass requires feas ≤ 1e−8 and pg ≤ 1e−6. For the independent residual kkt, set λ=max(0,uᵀg/max(uᵀu,eps)) and ν=max(0,λu−g) componentwise, where eps is binary64 machine epsilon. The residual is the maximum of feas, the Euclidean norms of g−λu+ν and the elementwise product uν, and the absolute value of λ(1−‖u‖₂).

## Historical data

These tables document the earlier sampled objective and original voltage scaling. They are excluded from the revised physical-scale statistics.

- legacy_counts.csv gives counts for all starts, the independent projected-gradient screen, and solver-specific exit flags. These subsets overlap. Legacy SCP always returned flag 1. PGA flags 1, 0 and −1 indicate stationarity, the iteration limit and line-search failure. SQP flags 1, 2, 3 and −1 indicate a small step, KKT acceptance, the iteration limit and QP subproblem failure. No SQP run returned flag 2.
- legacy_transfers.csv records the 28 retained historical SQP alternatives. The reference is the SCP output from MRT. Distance means Euclidean amplitude distance to that reference at unit power. The relative objective gap divides the absolute log-score difference by the absolute reference log score. Objective matching does not establish stationarity.
- legacy_certificates.csv summarizes the former sampled test at 0.95. The minimum Phi bound and maximum chi are extrema over the indicated cohort. The normalized and stored rows use the same 36 profiles with and without division by each row maximum. The step1 and step1_fine rows use the same 36 simulated channels. The prefactor and phi cohorts implement the two historical Latin hypercube scripts. No inference of independence between cohorts is intended.
