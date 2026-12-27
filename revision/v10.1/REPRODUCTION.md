# From a manuscript claim to a calculation

Use Python 3.10 or newer with assertions enabled. Run commands from `revision/v10.1`. The files in [supplement](supplement/) are the original v9.3 archive contents. The supplied README describes the smaller archive on its own. This repository also includes the earlier solvers, challenger search, timing engine, interval programs, plot data and MATLAB checks.

## 1. Read the saved results

```shell
python -B verify.py
python -B supplement/summary.py
python -B ../physical-regime/validation/check_release.py
```

These use the Python standard library. The first command checks the release hashes, exact row projections, key counts, cumulative DC losses, matched timing cases, the workbook and archived interval coverage. The second prints the tables. The third applies the original pilot tests, including its feasibility rule and stability probes. They do not solve the whole optimization problem again.

### Map of the evidence

Paths in the second column are relative to [supplement](supplement/). Frequencies are in offset order. A controlled ceiling `p_max` is the greatest possible average received RF power on that channel at that scale. Actual received power depends on the allocation. Never rescale separately for each start. Historical high-drive runs used other conventions.

| Paper location | Record | What it establishes and how to check it |
|---|---|---|
| II, III and Fig. 2 | `bands.csv`, `solutions/` and [plot data](research/figures-project/tcom_manuscript_v4/figures/data/) | The peak and energy objectives favor different amplitudes. Table I interprets sufficient tests. The gray area between them is unresolved by those tests. |
| III, Table II, Fig. 3, Appendix B | `high_drive/{shapes,uniform_cells,joint_witness}.csv` | Replay the C++ enclosure for the supplied 68 profiles. It verifies 608 intervals. The largest ratio is 0.9993599954201315. These are shape-specific convergence bands above an attainable score. Other local maxima can lie below it. |
| IV, Figs. 4–5, Table IX | `power_reversal.csv`, `solutions/`, `confirmed_misses.csv`, `miss_endpoints.csv` | Follow the competing trajectories and frequency permutations. The six exact-ascent failures have their own [proof scripts](research/output/mrt_recovery/PROOF.md). Keep them separate from counts of finite-solver misses. |
| V-A, Tables III and V, Fig. 7(a) | `stress_links.csv`, `sweep.csv`, `direct.csv` | 96 links × 101 levels, −20 to −10 dBm. `sweep.csv` is a column selection from [bank.csv](research/output/mrt_recovery/bank.csv). The reference B is a feasible lower bound on the maximum. The reported relative shortfall to B can underestimate the true shortfall. |
| V-B, Tables IV and X, Appendix D | `pilot_runs.csv`, `solver/` | [Full endpoints](../physical-regime/results/endpoints.csv) include native flags and directions. Select `phase=primary` for the 1,824 returns. There are 522 transfers, 228 paired starts, and six screen failures. The 1,192 KKT passes are a different diagnostic from 1,818 feasibility/projected-gradient passes and 1,531 reference matches. Preserve the nonconsecutive IDs. |
| V-B, lower panel of Table IV | `timings.csv` | [benchmark.csv](research/output/mrt_recovery/benchmark.csv) contains all 384 C++ records. Median cumulative costs are 95.4, 170.1 and 294.55 µs. Hardware and implementation affect wall time. MATLAB times are seconds in the saved files. No transmitter latency is measured. |
| V-C, Fig. 6 | `magnitudes.csv`, `position_checks.csv` | Values match every cell of the [36 × 16 workbook](../../baseline/H_fulldata_expt.xlsx). The 72 checks compare envelope resolutions at two levels. Spatial ordering is an offline assignment. No independent rectifier output appears in these data. |
| VI-A, Fig. 7(b) | `seven/link.json`, `taps.csv` and `certificate.json` inside `seven/` | The integer challenger proves ≥1.36186866%. A comparison using offsets 0 and 6 proves ≥1.37364127% against the specified leading-pair policy, whose strongest pair is 0 and 10. This result does not settle every possible restart policy. |
| VI-A and VI-C | `smf5.csv`, `fixed39.csv`, `sensitivity39.csv` | The SMF-5 ablation covers all 9,696 points. The seven sensitivity settings use the same 39 selected points. There are 35 pair and four tone alternatives. Count 25 full SMF caps and one pair cap in the 39-case reconstruction. The separate challenger bank recorded 3,011 caps on 352 points. |
| VI-B, Table VI, Fig. 8 | `pilot.csv`, `fresh384.csv` | The ceiling filter leaves 74 pilot cases. Of these, the raw-MRT labels are 32 within, 38 exceeding, four open. For finite optimization, 65 pass the updated bound. The separate 48 × 8 benchmark has 237 positive MRT verification flags. Do not pool these populations. |
| VI-C, Tables VII–VIII | `hardware/{inputs,phase,caps,series}.csv` | Eight fixed cases, phase draws, per-port caps and static series resistance. The later tests on 39 misses use a separate selection rule. The lower block of Table VII and some additional checks lack underlying records, as detailed below. |

## 2. Recompute selected results

Install NumPy. For the interval group also provide `g++` with C++17 on PATH. On Windows use an ASCII-only temporary directory for MinGW. The wrapper creates a temporary copy, removes only its expected output copies, reruns the calculations and compares regenerated files to the archived values. The original scripts may overwrite files if run directly.

```shell
python -B replay.py baseline
python -B replay.py hardware
python -B replay.py sensitivity
python -B replay.py interval
python -B replay.py seven
```

`python -B replay.py` runs all five. Each CSV is compared byte for byte first. If necessary, the wrapper checks header and row order, text cells and numeric agreement to absolute or relative tolerance 1e−10. This portability check does not replace the internal inequalities in the proof scripts. The seven-path tests check the exact integer fields and the alternative lower bound. See the [interval derivation](supplement/high_drive/THEORY.md) and [counterexample protocol](supplement/seven/CHECKER.md).

## 3. Recover the original workspace for deeper runs

```shell
python -B workspace.py ../../../wpt-rerun
cd ../../../wpt-rerun
python -B output/synthesis_build/check_tables.py
python -B output/revision_work/solver/extract.py
python -B output/revision_work/numerical/build_inputs.py
```

Choose a new destination outside the clone. The recreation puts `output/` beside `WPT-paper/`, restores the pilot, and provides `sensitivity-pretests/data` from the delivered supplement for the historical probes. The original pretest inputs are also in the local handoff. The only source edit in a working copy is to replace the two plot generators' machine-specific base directory with a relative lookup. Other historical scripts may require local paths, original fonts, dependencies or OS-specific build flags.

* For MATLAB R2025b and Optimization Toolbox, follow the [pilot instructions](../physical-regime/README.md) **in the copy**. Keep `results` as a reference and use a new run directory. The experimental design is 60 controlled and 16 fixed-transmit cases with shared starts.
* For the 96-link search, read the [engine guide](research/output/mrt_recovery/README.md). In `output/mrt_recovery` build `engine.cpp` and `outward.cpp` with their separate flags, then run `smoke.py`. `stress.py` generates the links and local candidates. `bank.py` evaluates the additional starts, `compare.py` and `polish.py` summarize the search. `experiment.py` and the benchmark mode cover the 48 × 8 population. The interval programs need their strict floating-point flags. Do not apply the fast search build flags to any proof.
* For [plots](artwork/README.md), use the recovered script and data tree. For a detailed study-by-study map use the [research guide](research/README.md).

## Verification record · 27 December 2026

Python 3.12.14, NumPy 2.3.5, MinGW g++ 16.1.0, MATLAB R2025b, Windows. The original pilot checker and synthesis checks passed. The C++ search library and outward checker built and passed the example replay. Rebuilding the six solver exports and `hardware/inputs.csv` reproduced the saved bytes. The nine additional outputs from the baseline, hardware, sensitivity and interval scripts matched byte for byte. The seven-path verifier matched all returned fields in the archived certificate. The alternative comparison returned 1.37364127%. All 14 inputs for the numerical plots regenerated byte for byte and all six original MATLAB PNG exports matched at the pixel level. See [build details](artwork/README.md) for the distinction between the plot set and the final PDFs.

**Remaining limits.** This handoff did not rerun every historical simulation, search, timing trial, proof or the full MATLAB campaign. The original additional Triplet and 20-link Rayleigh phase draws, the separate 1,000-draw Profile B study, and phase-aware reoptimization records were not located. The archived scripts support the labeled primary sensitivity tests. A similar reimplementation would be new evidence. The model and the VNA files alone cannot establish actual loaded DC or the missing physical dimensions.
