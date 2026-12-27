# R4.1 · What happens when the rectenna receives less power?

[Read the 17-page report](report/reconstruction.pdf) · [Edit the LaTeX](report/reconstruction.tex) · [Open the reviewer checklist](https://github.com/Dynkalm/WPT-paper/issues/2) · [See the original scale audit](../physical-parameter-audit.md)

This is the first research milestone for the TCOM revision. The submitted proof concerns a high-objective region. At the physical scales studied here, that continuous region is empty. The pilot asks what replaces the high-drive explanation and when MRT still helps. The original archive remains available for comparison.

## What to read first

| If you are… | Start here | What to look for |
|---|---|---|
| Revising claims with a coauthor | [Report, pages 1 and 13–17](report/reconstruction.pdf) and [migration guide](MIGRATION.md) | What to keep, qualify or replace in each section, equation, figure, table and experiment |
| Checking the mathematics | [Theory guide](theory/) and report pages 3–8 | Why the 0.95 threshold fails, where the strongest tone loses stability and how the two global bounds are tested |
| Working with laboratory data | [Decision log and laboratory handoff](DECISIONS.md) | What the workbook contains, what remains unknown and which link quantities must be recorded |
| Reviewing numerical evidence | [Data dictionary](results/) and [validation guide](validation/) | Join conditions, solver failures, independent RF checks, units and the meaning of a match |
| Rebuilding the paper exhibits | [Report guide](report/) and [generated evidence](report/generated/) | Recreate tables and figures from the saved returns without rerunning the optimizer |

## Findings that matter for the paper

1. **The old certificate depends on scale.** It passes on all 36 normalized workbook rows and on none of the same rows at stored scale under the 1 W interpretation. Neither the original cap nor an attainable replacement certifies any of the 498 diagnostic cases. See [historical checks](results/historical.csv) and [physical checks](results/theory.csv).
2. **Local stability and global optimality differ.** The strongest tone is a strict local maximum in 61 cases and admits an escape direction in 437. The conservative interval test certifies global strongest-tone optimality in eight. W13 at a −15 dBm ceiling has a strict local maximum that already loses to raw MRT. Its [nine follow-up solves](results/witness.csv) are outside the 76 pilot cases.
3. **An initializer and a transmitted waveform answer different questions.** All 228 starts from MRT matched the best validated pilot value. So did all 228 from uniform. At a −20 dBm ceiling the median unoptimized MRT loss in predicted DC was 44.47%. At 0 dBm it was 0.06%. These ten deliberately chosen shapes cannot establish population rates.
4. **First-order accuracy alone is insufficient.** Of 1,824 primary returns, 1,818 passed feasibility and PG, 1,531 also matched objective quality, and 201 stationary singletons were inferior. The [exception list](results/README.md#exceptions-worth-reproducing) explains a zero waveform, infeasible returns and iteration limits.

The 498 diagnostics comprise 59 shapes at six RF ceilings plus all 36 workbook rows at four common transmit powers. The 76-case solver pilot uses ten shapes for the first experiment and four workbook positions for the second. Each combination has eight shared starts and three solvers. We replay all 174 feasible primary classes in all three solvers, including the original method. The reference is the best validated point found, with MRT and strongest-tone baselines. It carries no blanket global guarantee.

## Reproduce from this folder

For a quick consistency check on the published evidence, run `python validation/check_release.py`. This takes the existing results as input and needs only the Python standard library. For a fresh numerical run, follow the steps below.

Use MATLAB R2025b Update 4 with Optimization Toolbox 25.2 and Statistics and Machine Learning Toolbox 25.2. Independent checks use Python 3.12.16 and NumPy 2.3.5. The report uses Tectonic 0.17.0. Run from the repository checkout so the original inputs remain at ../../baseline. On Windows, to mirror the reference run, start a single-threaded MATLAB batch from this directory.

~~~text
matlab -singleCompThread -batch "run_physical_pilot('rerun')"
python validation/verify.py --results rerun
matlab -singleCompThread -batch "build_physical_report('rerun','rerun/generated')"
python validation/check_release.py --results rerun
~~~

Use a fresh directory for another run. MATLAB writes checkpoints for recovery, then the combined ledger and carrier checks. A clean Python run writes a PASS record. Compare with the shipped results using row keys and numerical tolerances. Time, native SQP paths, support near zero and iteration counts can vary across machines. Do not use timing hashes as reproducibility thresholds. The published files were produced stage by stage with the same functions. The aggregation restart and why empty support needs explicit handling are in [DECISIONS.md](DECISIONS.md).

To regenerate only the shipped figures and tables, run `build_physical_report` with no arguments in MATLAB. This refreshes case_summary.csv and pairs.csv too. To compile the report as shipped, run `tectonic reconstruction.tex` inside report. When using a new run, point the builder at a copy of the report's generated directory and update numerical prose before compiling.

For the next campaign use `[jobs,plan] = run_physical_study`. It configures the 98,280 known jobs without launching them. The [migration guide](MIGRATION.md) explains the subsequent work that depends on those outputs. This pilot deliberately stops before the full campaign.

## Where the implementation lives

| Function group | Responsibility |
|---|---|
| [physical_config](physical_config.m), [physical_cases](physical_cases.m), [physical_problem](physical_problem.m) | Define units, choose channels and fix one link per case. Only here should physical scaling enter. |
| [physical_starts](physical_starts.m), [pilot_solvers](pilot_solvers.m), [solve_physical](solve_physical.m) | Pair starts, run SCP, PGA and SQP, and replay every primary class. |
| [physical_eval](physical_eval.m), [project_ball](project_ball.m), [check_endpoint](check_endpoint.m) | Stable objective, analytical gradient, projection, residuals, physical and correction metrics |
| [endpoint_classes](endpoint_classes.m), [check_rf](check_rf.m), [witness](witness.m) | Classify before filtering, test against direct carrier grids and investigate the W13 observation separately |
| [run_physical_pilot](run_physical_pilot.m), [run_physical_study](run_physical_study.m), [build_physical_report](build_physical_report.m) | Reproduce this pilot, plan the full study or rebuild outputs from saved evidence |

## Input provenance

The [archive manifest](../../provenance/archive-manifest.tsv) identifies these files byte for byte. The following SHA-256 values apply to the archived files, before reading with MATLAB.

| Input | SHA-256 |
|---|---|
| H_fulldata_expt.xlsx | `fb38d9b10c85df374ceec4e639df70f00449c8d044e16df267710e670009b3aa` |
| adversarial_endpoints_corrected.mat | `69a93e4df2ba84849097bc5acf3b1d821c6e29fdea377fd35109b5320663585a` |
| expt_basin_results_corrected.mat | `a43493648933960f8a003123034f0a3f20e9cd9423e05368515a4826f305e53e` |

The workbook is provisionally interpreted as 36 rows of 16 linear amplitude gains. Raw magnitudes are preserved. Absolute calibration, port mapping, alignment and hardware performance are unresolved. R4.1 stays open until the full evidence and manuscript changes are reviewed. When changing a method or interpretation, record why in the decision log and update the affected entries in [Issue #2](https://github.com/Dynkalm/WPT-paper/issues/2).
