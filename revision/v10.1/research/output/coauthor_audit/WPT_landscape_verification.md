# How much of the landscape result has been checked?

**Companion to The Optimization Landscape of Rectenna-Aware Multisine WPT**

The central distinction is between finding a waveform that delivers more power and proving that no better waveform exists. The first can settle an engineering failure. The second needs an upper bound or a global argument. Throughout, DC means the predicted load power of the aligned, matched-input diode model. All paths below start at the root of the extracted package.

## Reading the evidence

A **replay** repeats an archived procedure, including any assumptions built into it. An **independent check** reconstructs a quantity by another calculation. A **proof replay** verifies the numerical inequalities in a mathematical argument on the stated inputs. A proof replay can still inherit a modeling error, a mistake in the analytic reduction, or an arithmetic assumption. None of these checks establishes agreement with a rectifier in the laboratory.

For any feasible competitor delivering more power than the candidate, the fraction lost relative to that competitor is a **lower bound** on loss relative to the true optimum. A small deficit against the best waveform found leaves the global gap open. A valid upper bound on globally attainable power can instead limit how much the candidate could be losing. This distinction explains the different numbers on pages 11–14.

## 1. Reconstructing the original motivation

| Check | Finding | What survives |
|---|---|---|
| Re-evaluate the same 2,484 archived allocations with two channel scalings | Median coherent peak was 1.186 V with the stored gains and 24.837 V after normalization. | The scaling changes the nonlinear optimization problem. Normalized results cannot establish performance at the original absolute link gains. |
| Recompute the sampled log objectives of 10,020 adversarial endpoints | Maximum discrepancy was 4.27 × 10⁻¹¹. Of these endpoints, 110 SCP-QCLP returns were infeasible. | Agreement of objective calculations does not validate the feasibility of every stored result. |
| Inspect the historical custom SQP and transfer records | Only 2 of 3,340 SQP records passed the archive's own stationarity flag. The transfer tested 28 of 86 nonsparse alternatives. Both methods reported agreement on the selected 28, with 19 projected-gradient stationarity passes for PGA. | The original work found a striking practical concentration of good solutions. The selected transfers do not exclude other maxima. |
| Replay the original sufficient test | 1,128 passes among 1,164 historical rows. All 36 as-stored workbook rows failed. None of the 498 physical diagnostics passed. | The theorem remains conditional. Rows include repeated grids and overlapping designs. Failure of the test says nothing by itself about multiplicity. |

See `coauthor_audit/origin/independent.txt`, `origin/scratch/matlab_checks.log` under the same audit folder and the historical table in `origin/scratch/rematlab/`. The archived experiments were audited by scoring their outputs and inspecting their records. The old custom optimizer was not rerun on every historical start.

## 2. What the MATLAB pilot establishes

The replay in MATLAB R2025b covered 76 cases × 3 solvers × 8 starts, followed by 174 endpoint classes × 3 solvers. All 2,346 returns agreed with the archived values for the reported physical quantities, objective, residuals, class, match status, iteration count and exit flag. Wall times vary. The clustering sensitivity check counted 177, 174 and 174 classes at tight, default and loose thresholds.

- Independent direct RF evaluation on a different grid of 300,011 points covered those 2,346 returns and nine W13 checks. The maximum absolute difference in the log objective was 8.89 × 10⁻¹⁴ or less. A second check used 300,007 samples and a three-eighths-sample shift.
- Among 1,824 primary returns, 1,818 met the feasibility and projected-gradient tests. Only 1,531 were also classified as matches to the reference. Two SQP returns with zero reported DC passed the first-order screen. One is exactly zero and one is numerically negligible. The additional KKT diagnostic at 10⁻⁶ passed on 1,192 returns, including 149 of the 228 MRT starts.
- MRT, uniform and both random starts matched in all 912 trials combined. Exact strongest-tone starts stayed at 198 inferior stationary returns. These are 66 cases across three solvers. The local curvature test exhibits improvement for every one. The other 30 returns were strict local maxima and matched. All 996 perturbation sign checks agreed with the local test.
- A12 and W13 in Figure 1 illustrate why curvature matters. On W13 at −15 dBm, 29.5834 nW at a locally stable strongest tone is inferior to a feasible 38.2088 nW distribution. This implies at least 22.57% loss against the optimum. A measured dip along a path alone could never certify a local maximum in all directions.

See `coauthor_audit/origin/pilot_comparison.txt`, `rf_check.json`, the data and independent checks in `scratch/rematlab/` and `coauthor_audit/independent/rf.log`. Figures 1 and 6 use four normalized line segments, each evaluated directly at 101 points on a shifted 400,000-sample passband grid. The paths are feasible sections of a higher-dimensional landscape.

## 3. What makes a change of regime credible?

| Claim | Evidence and limits | Where to look under `coauthor_audit/` |
|---|---|---|
| A separated strongest gain can win globally at low drive | Sufficient bounds and direct RF curvature checks. A tie in the gains needs separate treatment. | `theory/REVIEW.md`, `theory/phase_map/onset/` |
| A better competitor can appear while the old optimum remains stable | The Triplet example separates birth, global equality and loss of stability. Its 93 continuation cells and the three events were checked. The 0.644 dB interval is specific to that example. | `theory/phase_map/PROOF.md`, `theory/crosscheck.txt` |
| Distributed solutions can compete | Integer calculations for the six failure examples and examples A–E, the three-maximum construction and the seven-path example were replayed. The distributed winner can reverse as drive changes. | `numerical/REVIEW.md`, `independent/three.log`, `independent/seven/`, `independent/rf.log` |
| A high-scoring solution can be unique on a specified band | All 599 MRT cells and 608 joint cells passed degree-196 checks. Largest joint ratio 0.9993599954201315, strictly below 1. Exact normalized-gradient ascent from either specified start is covered under the hypotheses. Other lower local solutions can exist. | `theory/high.txt`, `joint.txt`, `theory/phase_map/peak/THEORY.md` |
| A universal count of basins or a universal dBm cutoff follows | Neither follows. The earlier restricted limiting calculations were checked for signs and constants. Their full asymptotic continuation and general counting arguments were not independently reproved. | `independent/limiting.py`, `independent/limiting.log` |

The high-band guarantee covers 48 simulated shapes from −6 dBm, 14 archived shapes from −5 dBm and six constructed shapes from −3 dBm, each through 0 dBm. These are sufficient bands on fixed inputs. The ceiling is the greatest attainable average RF input, so different allocations typically give different actual inputs. At −3 dBm every feasible allocation on these shapes passes the 1 V screen. At 0 dBm ten shapes fail the all-allocation screen. This does not say that every waveform on those ten exceeds 1 V.

## 4. How much power was at stake?

The fine study used 96 simulated links and 101 ceilings per link from −20 to −10 dBm. It is distinct from the pilot and the 68-profile proof population. The direct comparison re-created the channel magnitudes and evaluated six options per operating point independently. Separately, a complete replay of all 130 supplementary starts per point recovered exactly the same best observed DC everywhere. Of 1,260,480 supplementary runs, 3,011 reached the iteration limit. We retain their feasible power values without inferring stationarity.

| Cumulative set of candidates | Points losing more than 1% against the best found | Worst observed gap |
|---|---:|---:|
| One solve from MRT | 39 | 5.642% |
| Also keep the strongest tone | 8 | 3.067% |
| Also keep the best split on the two strongest gains | 2 | 1.635% |
| Also allow eight further updates | 0 | 0.352% |

The same 39 points were missed by uniform and MRT starts, on 22 links. A 5 dB subsample missed every one of those exceptions. Neither ratio estimates an outage probability. Powers on the same link are correlated and simulated links are conditional on the channel generator.

A separate targeted replay returned the same DC values on 30,860 trials, including 279 capped runs. Of those, 27 had a last normalized update above 10⁻⁶. The seven-path example defeats a complete restart based on the leading pair. Its certified deficit is at least 1.3736%. The 100 targeted comparisons help explain how alternative supports can help. They cannot verify a universal restart rule.

See `coauthor_audit/independent/compare.txt`, `coauthor_audit/numerical/REVIEW.md`, `coauthor_audit/independent/distributed/` and `coauthor_audit/independent/seven/`.

## 5. Which finite waveforms are actually certified?

Two fixed-power cases fell below the lower endpoint, leaving 74 nominal pilot inputs. The reconstructed global bounds confirmed 32 raw MRT waveforms within 1%, disproved that accuracy for 38 and left four open. For the finite waveform returned after optimization from MRT, 44 earlier confirmations plus 21 further confirmations give 65 of 74. The other nine remain unresolved. The tightened proof did not change the waveforms. It changed what could be guaranteed about them.

The exact iteration test established global convergence on 38 of those 74 inputs. This concerns the limiting point. The two types of guarantee cannot be substituted for one another. Separately, 237 of 384 simulated finite solutions passed the outward upper-bound test. Exact convergence was confirmed for 144 of 384. Population counts here and in the 68-profile continuous-interval test should never be added.

See `coauthor_audit/origin/scratch/old/`, `coauthor_audit/origin/scratch/update/status.csv`, `coauthor_audit/independent/pointwise/` and `coauthor_audit/independent/compare.txt`.

## What remains open for the coauthors

The proof replays use nominal gains and specified arithmetic. They do not cover channel estimation errors, component tolerance or a different diode law. Confirm the workbook reference planes, absolute calibration, frequency mapping and load model before assigning the results to a measured link. A screen on voltage alone cannot validate the circuit. The research leaves open how to recognize costly mistakes cheaply on an unfamiliar channel and how much effort is needed to certify a prescribed DC tolerance there.
