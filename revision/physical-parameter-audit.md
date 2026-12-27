# Physical parameter audit

Baseline `cc8203ae73dcf3268e40cb80ff0ec99d6f1f9e2f`. The audit uses archived endpoints where available and identifies MATLAB R2025b Update 4 replays separately. The power and voltage figures below are calculations under the paper's matched-input model.

## From solver amplitudes to rectenna input

The archived simulations use 16 tones from 910.625 to 920 MHz with spacing 625 kHz and common period 1.6 µs. The solver constrains `sum(s.^2) <= P_T` and uses linear channel magnitudes `h`. The simulation exponent is `x_q = c * ((s .* h) * cos_term)`, where `c = sqrt(2*50)/(1.05*0.02586) = 368.28343`. The effective diode voltage scale is `eta*V_T = 27.153 mV`. The bundled v2 manuscript uses the same formulation in `main.tex`, lines 173–244. [Step 1 implementation](../baseline/step1_multistart_solver_armijomodified.m) · [v2 manuscript source](../baseline/WPT_hyunmin_dev%20ver2.zip)

Let `a = h .* s`. The model input voltage is `v_in(t) = sqrt(2*R_s) * sum(a_n*cos(2*pi*f_n*t))`. Averaging `v_in(t)^2/R_s` over one common period gives `P_RF,in = sum(a.^2)` watts. Distinct tones are orthogonal, and the cosine mean square of one-half cancels the factor of two in the voltage conversion. For feasible nonnegative amplitudes, the cosines coincide at the peak, so `V_in,pk = sqrt(2*R_s) * sum(a) = 10*sum(a)` volts. The original grids include the aligned sample at `t = T`. Archived objective values recomputed from sampled waveforms agreed within `4e-13` in the checked Step 2, Step 3 PGA, and measured-channel cases.

At 50 Ω the phase-aligned 16-tone model has `V_in,pk <= sqrt(2*R_s*N*P_RF,in)`. For reference, that gives upper bounds of 0.126 V at −20 dBm and 1.265 V at 0 dBm. At a given received power, the actual peak depends on the tone allocation.

## Synthetic-channel simulations

Each cell reports minimum / median / maximum. Power and voltage extrema can occur on different waveforms.

| Study and evidence | Nominal budget | Evaluated waveforms | Received RF power (dBm) | Peak input voltage (V) |
| --- | ---: | ---: | ---: | ---: |
| Step 1 MRT on regenerated seed-1 LHS channels | 1 W | 36 | +20.75 / +21.64 / +22.89 | 9.11 / 11.49 / 14.62 |
| Step 1 uniform on the same regenerated channels | 1 W | 36 | +17.15 / +19.16 / +21.26 | 7.49 / 10.09 / 13.41 |
| Step 2 feasible saved endpoints, all solver families | 1 W | 9,910 | −18.83 / +21.57 / +23.95 | 0.0362 / 11.50 / 15.13 |
| Step 2 saved endpoints marked in the MRT basin | 1 W | 9,137 | +19.20 / +21.57 / +22.58 | 8.04 / 11.60 / 15.13 |
| Step 3 corrected replay, archived SCP-QCLP, PGA, and SQP endpoints | 1 W | 84 | +14.80 / +21.88 / +23.95 | 3.93 / 11.46 / 13.98 |
| Prefactor study, SCP-QCLP endpoints from replay | 10 W | 500 | +34.63 / +37.73 / +39.00 | 46.28 / 72.73 / 92.80 |
| Phi correction study, SCP-QCLP endpoints from numerical replay | 10 W | 500 | +34.63 / +37.73 / +39.00 | 46.28 / 72.73 / 92.80 |

- The archive includes Step 1 summary statistics and a plot-only script. The individual historical endpoint allocations are unavailable there, so the two Step 1 rows report reproducible reference allocations. MATLAB R2025b Update 4 reproduced all 320 entries of the archived Step 2 LHS matrix with the same generator and seed 42. Step 1 uses seed 1 and `Q = 10000`. [Step 1 script](../baseline/step1_multistart_solver_armijomodified.m) · [Step 1 archived summary](../baseline/step1%20armijomodified%20results%20for%20TEST%201.txt)
- Step 2 and corrected Step 3 used the same saved 20-channel matrix and `Q = 2000`. Of the 9,910 feasible Step 2 returns, 62 were at or below 0 dBm, all from `unit_basis` or `worst_1` starts. The minimum was 13.08 µW from a weak singleton tone on channel 6. The Step 2 MRT-basin median was approximately 144 mW. [Step 2 saved channels and endpoints](../baseline/adversarial_endpoints_corrected.mat) · [Step 2 run labels](../baseline/adversarial_raw_runs_multisolver_corrected.csv) · [Step 3 saved endpoints](../baseline/crosssolver_endpoints_corrected.mat)
- A further 110 of the 10,020 Step 2 returns had an amplitude below `-1e-8`, all from SCP-QCLP. The minimum component was −0.5903. These returns were excluded from the feasible ranges. The SCP-QCLP update normalizes `beta` directly, so the entry projection alone does not enforce nonnegativity on later iterates. [Step 2 SCP-QCLP update](../baseline/step2_adversarial_basin_search.m)
- The two correction studies used `Q = 100000`, seed 1, and 500 LHS channels over [0.001, 1]. Their endpoint ranges agreed to the displayed precision, equivalent to 2.90–7.94 W received and peak diode exponents of approximately 1,705–3,418. The prefactor replay reproduced the draft's reported numerical prefactor range and median. The phi replay used the original channel generation and numerical loop through convergence, with analysis stopped before figure export. [Prefactor script](../baseline/prefactor_statistics.m) · [Phi script](../baseline/phi%20correction%20analysis.m)

The independent Q-grid ablation is consistent with these ranges. Its saved 1 W fixed-MRT example implies +22.00 dBm and 12.97 V, and its saved 10 W SCP example implies approximately +38.03 dBm and 77.87 V. [Ablation channels](../baseline/Other%20ablations/Q%20variation%20ablation/results/channels.csv) · [Ablation allocations](../baseline/Other%20ablations/Q%20variation%20ablation/results/allocations.csv)

## Measured-channel normalization

The workbook contains one headerless sheet with 36 rows by 16 tones. All 576 entries are positive real numbers, spanning 0.000128 to 0.067893309. The MATLAB script reads the workbook, takes the absolute values, and divides each row by its own maximum `m`. The resulting matrix exactly matches `H_expt` in the corrected MAT file. The normalization preserves relative tone magnitudes within each row and rescales the row's absolute gain. [Workbook](../baseline/H_fulldata_expt.xlsx) · [Normalization and measured simulation](../baseline/antenna_basin_analysis.m) · [Saved arrays](../baseline/expt_basin_results_corrected.mat)

The row maxima were 0.04035–0.06789. At a fixed allocation, normalization multiplies voltage by `1/m` (14.73–24.78×, median 20.58×) and RF power by `1/m^2` (+23.36 to +27.88 dB, median +26.27 dB). The comparison below uses the same saved allocations and their original 1 W budget.

| Channel magnitudes used in evaluation | Waveforms | Received RF power (dBm) | Peak input voltage (V) |
| --- | ---: | ---: | ---: |
| Normalized magnitudes used by the solvers | 2,484 | +26.34 / +27.87 / +28.50 | 17.80 / 24.84 / 28.01 |
| Workbook values as stored, interpreted as linear amplitude gains | 2,484 | +0.31 / +1.52 / +4.49 | 0.768 / 1.186 / 1.357 |

The second row evaluates the original saved allocations under the workbook amplitudes. The archived manuscript describes the input as VNA-derived `|S21|`. The workbook itself supplies no units, calibration or reference-plane metadata, phase values, or actual per-tone transmit powers. The script sets the residual phases to zero in the model. The workbook-based row is therefore a conditional link-budget calculation. Absolute input levels and physical phase alignment at the testbed remain unverified. [v2 manuscript source, `main.tex` lines 958–995](../baseline/WPT_hyunmin_dev%20ver2.zip)
