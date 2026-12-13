# Baseline experiment map

Paths in this guide refer to the supplied development archive under [baseline/](../baseline/). Configuration values come from the scripts. Archived outputs remain as supplied, including artifacts from earlier variants.

## Solver implementations

The main MATLAB scripts define solver implementations as local functions. Each script carries its own copy and options.

| Solver | Where to look |
| --- | --- |
| SCP-QCLP | `solver_scpqclp` in Step 1, Step 2, both Step 3 versions, and the measured-channel script |
| PGA | `solver_pga` in the same scripts. The older Step 3 file uses a different implementation from the corrected version |
| SQP | `solver_sqp` in Step 1 and the measured-channel script. Step 2, Step 3, and the projected-gradient diagnostic use `sqp_amplitude_solver_logobj` |

The basin and measured-channel scripts use 16 tones from 910.625 to 920 MHz, spaced by 625 kHz. The archived model sets source resistance to 50 Ω, thermal voltage to 25.86 mV, and diode ideality factor to 1.05. The table records the numeric `P_T` setting in each script for the constraint `sum(s.^2) <= P_T`. The revision audit is where those settings will be traced to physical received power and input voltage.

## Basin, measured-channel, and correction-factor studies

| Workflow and entry point | Configuration and inputs | Output or saved evidence |
| --- | --- | --- |
| [Step 1 multistart, timing, and predictor scatter](../baseline/step1_multistart_solver_armijomodified.m) | `P_T = 1`, `Q = 10000`, seed 1, 36 LHS channels over [0.001, 0.5], and 20 random feasible starts per channel in the multistart test | MATLAB figures and console summaries. The archive includes [Test 1 text](../baseline/step1%20armijomodified%20results%20for%20TEST%201.txt) and a [plot-only script with embedded arrays](../baseline/step1_5_Plot%20for%20endpoint%20concentration.m) |
| [Step 2 adversarial basin search](../baseline/step2_adversarial_basin_search.m) | `P_T = 1`, `Q = 2000`, seed 42, 20 channels over [0.001, 0.5]. Includes Sobol, gradient-opposed, and basin-hop starts | [Endpoints](../baseline/adversarial_endpoints_corrected.mat), [raw runs](../baseline/adversarial_raw_runs_multisolver_corrected.csv), [channel summary](../baseline/adversarial_solver_channel_summary_corrected.csv), and [new basins](../baseline/adversarial_new_basins_multisolver_corrected.csv) |
| Step 3 cross-solver replay, [corrected](../baseline/step3_crosssolver_test.m) and [earlier](../baseline/step3_crosssolver%20test.m) | Replays the Step 2 configuration. Both expect the unsuffixed files `adversarial_new_basins_multisolver.csv` and `adversarial_raw_runs_multisolver.csv` in the working directory | [Corrected CSV](../baseline/sqp_basin_crosssolver_test_corrected.csv), [corrected endpoint MAT](../baseline/crosssolver_endpoints_corrected.mat), and [earlier CSV](../baseline/sqp_basin_crosssolver_test.csv) |
| [Step 3.5 projected-gradient diagnostic](../baseline/step3_5_pgnorm%20check.m) | Replays the seed 42 setup, reads the earlier [Step 3 CSV](../baseline/sqp_basin_crosssolver_test.csv), and evaluates the mapping with step `1e-3` | Script writes `sqp_antmrt_pgnorm_check.csv`. The archive contains [`pgnorm check results.csv`](../baseline/pgnorm%20check%20results.csv) under its supplied name |
| [Measured-channel Experiments 1 and 5](../baseline/antenna_basin_analysis.m) | `P_T = 1`, `Q = 1000`, seed 42, and 20 random restarts per channel. Reads the first 16 columns of the [36-position workbook](../baseline/H_fulldata_expt.xlsx), takes absolute values, and scales each nonzero row to unit maximum | [Corrected MAT](../baseline/expt_basin_results_corrected.mat), [earlier MAT](../baseline/Antenna%20expt_basin_results.mat), and Experiment 1 [histograms](../baseline/Exp1_cosine_histograms_corrected.png) and [per-channel plot](../baseline/Exp1_per_channel_corrected.png), plus the Experiment 5 [dynamic-range plot](../baseline/Exp5_dynrange_cosine_corrected.png) |
| Correction-factor studies, [prefactor statistics](../baseline/prefactor_statistics.m) and [phi analysis](../baseline/phi%20correction%20analysis.m) | Both set `P_T = 10`, `Q = 100000`, seed 1, and 500 LHS channels over [0.001, 1]. See each script for its LHS options and convergence settings | Scripts list their CSV, MAT, or figure output names. The archive includes a separate theory validation bundle described below |

**MATLAB dependencies.** Statistics and Machine Learning Toolbox supplies `lhsdesign` and `sobolset`. Optimization Toolbox supplies `quadprog` and its options for SQP. The measured-channel script starts a parallel pool using Parallel Computing Toolbox. Record the release and toolbox versions when replaying. Step 2 changes its samples or starting points when statistics functions are missing and skips SQP when `quadprog` is absent.

**Rerun gap.** The two unsuffixed Step 3 inputs are absent from the ZIP. The supplied Step 2 writes the `_corrected.csv` versions. The mapping between the legacy inputs and those versions needs verification before using the corrected files as substitutes.

## Independent checks and manuscript materials

- The Q-grid ablation contains Python and MATLAB implementations, archived output, and run metadata. Python uses NumPy and SciPy. The archive's README records that the MATLAB port had yet to be executed. Its checks use their own channel cases and grids. [Ablation README](../baseline/Other%20ablations/Q%20variation%20ablation/README.md) · [Run metadata](../baseline/Other%20ablations/Q%20variation%20ablation/results/run_metadata.json)
- The verification ZIP includes the ablation and the Proposition 1 LaTeX and BibTeX files. Extract it in a scratch directory to use its original bundled layout. [Verification ZIP](../baseline/Other%20ablations/WPT_verification_bundle.zip)
- The v1 and v2 manuscript source ZIPs each include `theory_validation/` with a README, a Python correction-factor check (NumPy, SciPy, pandas, and threadpoolctl), a MATLAB helper, and saved CSV, JSON, and MAT outputs. The manuscript PDFs, setup photo, and antenna photos are also available in the baseline. [v1 source ZIP](../baseline/WPT_hyunmin_dev%20ver1.zip) · [v2 source ZIP](../baseline/WPT_hyunmin_dev%20ver2.zip) · [Setup photo](../baseline/Setup.png)
