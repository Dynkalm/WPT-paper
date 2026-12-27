# Evidence and decisions for coauthors

## What the claims mean

All power differences concern the phase-aligned matched-input diode model unless identified as an RF quantity. The original 4 × 4 array and 6 × 6 receiver grid supply propagation inputs. No DC measurements were taken. The manuscript uses the original submitted author order. The source studies for this draft are the submitted paper, its physical audit and Reports 3–9, including 8.5.

The key test is the denominator. A feasible rival gives a lower bound on loss to the true global optimum. A global upper bound gives an upper bound on that loss. A ceiling on the outcome of a particular search supports a failure claim about that search. The latter ceiling is generally unusable as a global upper bound.

## Where to check each result

| Manuscript | Prior work and local data | Scope of the evidence |
| --- | --- | --- |
| I, IV and Fig. 1 | Report 9, Fig. 1, §§II–III, Table II. See sweep.csv, reversal.csv and proof_sweep.csv. | The curve joins converged numerical comparisons. The six-step bound at −11 dBm uses a separately selected radius of 0.06. The eight- and sixteen-step records use the automatic test. At −10.5 dBm the first update is a feasible witness. |
| II and Fig. 2 | Submitted §II, Report 3 and Report 8.5, Fig. 2. See A12.csv and A12_envelope.csv. | Common channel and budget. The curves are envelopes. The model averages the exponential of the instantaneous RF waveform. |
| III, Proposition 1 | Report 9, Result 1 and Appendix A. The extended proof is in the earlier risk_addendum/bounds/PROOF.md. See weak_fine.csv. | The direct 513 and refined 711 counts refer to sufficient tests on the same fine grid. The refined condition uses the 32-bin comparison. |
| III and Fig. 3 | Reports 6–7 and Report 8.5, Figs. 4–6. See triplet.csv, dynamics.csv, B_power_fractions.csv and power_reversal.csv. | Panels a–b show the fixed Triplet example. Convert the stored score difference Fdiff by adding it to I₀(x) and applying the load equation before forming the signed DC difference. The two strict maxima on B exchange their relative ranking. Their globality remains open. |
| III, Fig. 4 and Appendix B | Reports 6–7 and Report 8.5, §V and Appendix A. See bands.csv and inputs_68.csv. | Black bands show a sufficient value test for a globally optimal tone. Gray bands use simultaneous entry from MRT and equal power. The sets can overlap. The 68 fixed profiles include selected measured profiles. |
| IV, Propositions 3–4 and Fig. 5 | Report 9, §§II–IV. See leader_points.csv, proof_sweep.csv and sweep.csv. | Restrict tone warnings to S profiles within −20 through −10 dBm and floor_pct above 1. Restrict distributed proofs to prefix 16. Two eight-step records refer to points also proved at step 16. Do not add the rows twice. |
| V, Algorithm 1 | Reports 4–5, Report 8.5, §VII. See seven_path.csv and seven_waveforms.csv. | The certified floor of 1.3736% uses the alternative pair restart. The fixed three-tone rival alone gives the smaller floor of 1.3618%. Eight updates are a computational choice. |
| VI, Table II and Fig. 6b | Report 8.5, Table V. See pilot.csv, pilot_runs.csv and convergence.csv. | The pilot has 76 cases, 1,824 primary returns and 522 separate replays. The 74 in-range cases support Table II. For the third row use keys beginning with old. The two plotted upper bounds use raw_max_loss_pct and updated_max_loss_pct. |
| VI, Table III and Fig. 6a | Reports 4, 8.5 and 9. See sweep.csv and stress_links.csv. | The MRT field is the optimized output from an MRT start. Columns loss_one, loss_two, loss_three and loss_short are percentage shortfalls against best_nW, with alternatives retained cumulatively. Zero misses at 1% under this reference does not prove global recovery. |
| VI, complexity | Report 9, Table III and Report 4. See fresh384.csv and timings.csv. | The 0.32% number is the scalar split alone in the 9,696-point study. Full policy timing uses a distinct 384-case population. The 48 channel shapes overlap other work. No combined probability is reported. |
| VII and Fig. 7 | Submitted §V, original antenna analysis, Report 8.5 and the physical pilot. See vna_local.csv and W13_witness.csv. | The figure uses 36 positions × 6 ceilings. It counts strict local maxima at pure tones. The multitone solution in W13 is a feasible rival. These 216 tests cover all measured profiles. Only four profiles entered the original 76-case pilot. |
| VII and Fig. 8 | Published reference circuit in Ref. [9]. | Proposed study only. First verify the reconstruction against published curves. If a waveform ranking reverses, report where and qualify the recommendation. |

Unless otherwise indicated, file names in this table refer to the data subfolder. These snapshots support the figures and counts. They do not replace the original proof code, full precision enclosures or laboratory exports. The manuscript reuses existing analytic and computer-assisted results. No independent reproof of every certificate is implied by this editorial review.

## Why the supporting material is separate

- Appendix A preserves the gain and remainder bounds. The main text states the test and its effect on the choice of waveform.
- Appendix B gives the moment and curvature proof. Its engineering conclusion is the distinction between an accessible optimum and a waveform already accurate enough to transmit.
- Appendix C explains fixed-channel verification, local attraction, the global fallback and numerical accuracy. The counterexamples remain in the main text because they limit what a transmitter can assume.
- General stationary-point counts, extra attractor constructions, the complete restart catalog and historical timing tables remain in the earlier reports. They would lengthen this draft without resolving the size of a loss or the cost of avoiding it. The submitted high-drive theorem retains its original hypotheses.

## What needs review before a submission claim

1. Verify the VNA acquisition axis, amplitude conversion, calibration, reference planes, terminations and plausible rounding. Preserve a sensitivity label for the fixed-transmit-power results until these checks support absolute comparisons.
2. Lock the policy and evaluation protocol ahead of a separate comparison with truncated MRT, scaled matched filtering and a matched-cost restart. Check representative successes and failures with PGA and SQP and include final scoring overhead.
3. Reproduce the proposed circuit, compare candidate rankings and perform the specified perturbation tests. Report uncertainty and opposing results. No simulated sensitivity check can substitute for a direct DC measurement.
4. Review the computer-assisted proof dependencies, supply the reproducibility materials, verify authorship and disclosures, and adapt the article to the final publisher template.
