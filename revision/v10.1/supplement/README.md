# TCOM-TPS-26-3198 · Numerical supplement

**Warm-Start Reliability and Multi-Basin Structure in Rectenna-Aware Multisine Wireless Power Transfer**

This archive contains the numerical records used in the revision, selected verification programs and historical results requested by the reviewers. All DC values are calculated. The indoor measurements provide 36 rows of 16 transmission magnitudes. One transmit antenna was moved successively between positions. Assigning spatial columns to tone offsets is a numerical modeling choice.

## Recomputing the main tables

Run `python summary.py` from the extracted directory with Python 3.10 or later. This reads the saved CSV files and prints the grid comparison, cumulative losses, direct-transmission comparison, paired timing summaries, selected global bounds, endpoint counts and maximum curvature ratio. The script uses the standard library. The other Python programs require NumPy, and the interval replay also requires a C++17 compiler. Leave assertions enabled. The calculation scripts can replace their corresponding output tables, so use a working copy for reruns.

- **Table II and Appendix B.** Run `python high_drive/replay.py` with g++ on the executable search path. The script builds the source with strict floating-point settings and tests 608 contiguous cells across 68 channel shapes. The inputs are shapes.csv and uniform_cells.csv. The saved joint_witness.csv gives the bounds, weights and ratios. The calculation can take several minutes. See high_drive/THEORY.md for the interval argument.
- **Tables III and V and Fig. 7(a).** stress_links.csv stores 96 simulated profiles. sweep.csv lists 101 ceilings per link. The five loss columns report cumulative percentage shortfall after the MRT-started solve, strongest tone, optimized split, short update and full restart. The individual powers are in nW. The denominator best_nW is the largest feasible value found. The table does not contain a global optimum for each point. Run `python baselines.py` to recalculate direct.csv from the channel shapes and saved references.
- **Fig. 7(b).** Run `python seven/compare.py` to test the leading-pair restart against a feasible allocation obtained from offsets 0 and 6. Its lower bound on the percentage loss is 1.37364127. The independent test in seven/CHECKER.md uses the simpler integer challenger in link.json and gives a weaker bound. The extended archived certificate records the stronger comparison in extra_loss_percent_floor_e8, in units of 10⁻⁸ percent.
- **Tables IV and X.** pilot_runs.csv includes 1,824 primary runs and 522 transfers. Select phase = primary for the table. The solver directory contains all 228 matched-start pairs, the six failed returns, correction factors, a data dictionary and three historical tables. The historical tables answer questions about the submitted paper and are excluded from revised counts. Elapsed seconds in the pilot and microseconds in timings.csv come from different implementations.
- **Table VI and Fig. 8.** pilot.csv lists 74 points inside the specified ceiling range. The updated upper bound is in updated_max_loss_pct. fresh384.csv gives the 48 simulated profiles at eight levels. The global bound and the observed sweep reference answer different questions.
- **Section V-C.** magnitudes.csv contains 36 rows of linear magnitudes, without a header. Row 1 corresponds to W01. Run `python check_positions.py` to reproduce position_checks.csv. It includes the per-position range, cosine, quadrature differences and iteration counts for the two grids.
- **Tables VII and VIII.** See hardware/README.md for the eight-case fixed-waveform phase comparison, clipped starts and series resistance. The first four power-retention rows of Table VII use 100 minus the median loss in phase.csv. The additional Triplet, Rayleigh, 1,000-draw Profile B and phase-aware reoptimization results are reported in the paper only. Their underlying draw records are outside this archive.
- **Figs. 3–5 and Table IX.** bands.csv, power_reversal.csv, the solutions directory, confirmed_misses.csv and miss_endpoints.csv contain the regime, reversal and competing-waveform records. Frequency offsets are zero-based.

## Limits of reproduction

The supplied scripts recompute selected quantities and the two indicated certificate tests. Archived pilot, trajectory, sweep and timing records permit reanalysis. Recreating the original MATLAB solver executions, C++ timing runs and all simulation ensembles from scratch would require additional source code and the original execution environment. The voltage screen is a diagnostic threshold. No device-specific calibration or rectifier validation is implied.

## Additional warm starts and fixed-waveform checks

Run `python sweep_checks.py` from the extracted directory with Python 3.10+ and NumPy. It reads sweep.csv and stress_links.csv, imports the numerical routines in hardware/, and regenerates the following three tables. The run uses only local files and writes to the extracted directory. The measured profiles play no part in these two comparisons.

### Section VI-A · SMF as a warm start

**smf5.csv** contains one row per link and power level. For each of the 9,696 operating points the initial amplitude vector is proportional to the fifth power of the channel magnitudes. Each row records the power after eight unrestricted SCP updates and at termination, along with the number of updates and a cap flag. The full run uses 128 envelope nodes for ascent, a step-norm target of 2 × 10⁻¹¹ and a maximum of 12,000 updates. The final scoring grid has 256 nodes. A cap flag of 1 denotes a feasible return that had not met the stopping criterion.

The columns headed SMF, tone_SMF and MRT_tone_SMF compare the SMF-started return, the better of that return and the strongest tone, and the best of those two and the original MRT-started return. The loss is 100(1 − P/B), using best_nW in sweep.csv as the fixed reference B. For the leading-pair comparison use loss_short and loss_rich in sweep.csv. The pair strategy includes a separate scalar split optimization. The update counts do not measure relative wall-clock time.

| Candidates kept | Unrestricted SMF updates | Points above 1% | Worst shortfall |
|---|---:|---:|---:|
| MRT, strongest tone and SMF | 8 | 6 | 1.242% |
| MRT, strongest tone and SMF | Up to 12,000 | 0 | 0.772% |
| Strongest tone and SMF | Up to 12,000 | 52 | 19.179% |

The full SMF run used a median of 67 updates and reached the limit at 25 points. In the original sweep the caps column counts the 5,000-update limits reached among the 130 additional searches at each point. Summing this column gives 3,011 cap hits across 352 points.

### Section VI-C · The 39 shared misses

**fixed39.csv** contains the 39 points on 22 links where the original MRT-started return fell more than 1% short of B. Each row gives the 16 scaled channel coefficients and the two reconstructed, unit-norm amplitude vectors. The alternative is whichever of the strongest tone and the full perturbed leading-pair restart scored higher in the original aligned, zero-resistance model, with ties resolved in favor of the pair. We retained both waveforms throughout the sensitivity checks. The pair restart reached the 12,000-update limit on link 26 at −13 dBm. The largest absolute difference between the reconstructed alternative and the stored best feasible power was below 0.000001 nW. This comparison uses the full restart, not the eight-step allocation.

**sensitivity39.csv** gives one row per point and test level. Each gap is 100(1 − P_MRT/P_alternative) using powers evaluated under the same conditions. Here P_MRT denotes the optimized return initialized at MRT.

- For the static series-resistance calculation, the phases stay aligned. The script doubles the direct RF grid from 65,536 to 131,072 nodes to check each result.
- For the phase test, the resistance is zero. A single PCG64 generator with seed 3198 supplies 2,048 vectors of 16 independent standard normal values. Each vector is scaled to the indicated standard deviation and applied to both waveforms. The phase vectors are shared across points and levels. The first draw at each level is also checked by direct RF integration. The level_max_RF_difference_nW column records the largest absolute discrepancy across all cases at that level.
- To reproduce the manuscript medians, group by test and level, then take the median of median_gap_pct across the 39 points. Sum above_one for the number of paired comparisons with shortfall above 1%. The points were selected for a nominal miss, so the comparisons do not estimate the frequency of new misses across all links.

The original channel-cell bounds and weights are in high_drive/joint_witness.csv. The seven-path tap coefficients are in seven/taps.csv, and the two-tone upper bound is stored under any_two_upper_D in seven/certificate.json, scaled by scale_D.

