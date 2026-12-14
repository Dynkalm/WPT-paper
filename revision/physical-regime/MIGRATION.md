# Moving each experiment to a physical link

Use [the original experiment inventory](../../docs/experiments.md) to locate files under baseline. Preserve that folder for historical reproduction. Start a new study by calling `[jobs,plan] = run_physical_study` from this folder. Pass an output directory to save its two manifests. Each job links a family, mode, row, start slot, solver and level. A controlled level is a ceiling in dBm. A fixed level is transmit power in mW. This is a scheduler input. It does not launch the full study.

## Work queue and research purpose

| Source in baseline | What to preserve or recover | What to change and why |
|---|---|---|
| step1_multistart_solver_armijomodified.m, step1_5_Plot for endpoint concentration.m | 36 seed-1 Latin hypercube shapes over [0.001,0.5] and 20 starts | Save the same 20 directions for every solver and level. The original random draw was inside the solver loop. Compute concentration and stationarity from individual returns, replacing embedded plot summaries. |
| Step 1, tests 2 and 3 | Directional perturbations and initial quality hypothesis | Separate near-solution timing from practical initialization. Recalculate the predictor at the start. The old plot used the final SCP objective. |
| step2_adversarial_basin_search.m | Archived 20 by 16 matrix and 167 slots below | Keep repeated starts and original family IDs. Record true initial and final supports. Compare all classes to a common reference only after enumeration. Save an extra MRT start per solver and channel. |
| step3_crosssolver test.m and step3_crosssolver_test.m | Identify the corrected path and match the original raw rows to the stored endpoints | Replay each new nonsparse class on the identical channel, power and starting vector. Test near ties as well. Store a source key and both destination keys. Do not use archived high-drive vectors as evidence for the new link. |
| Step 3 historical check and step3_5_pgnorm check.m | Keep the original problem at 1 W and Q=2,000. Retain the old 14-case diagnostic for provenance. | Reconstruct the 28 selected plus 58 skipped nonsparse SQP classes by solver, row and basin ID. Verify vectors against objective values. Replay all 86 into both other solvers. Record any missing CSV dependencies. |
| prefactor_statistics.m and phi correction analysis.m | 500 seed-1 shapes each over [0.001,1]. The latter uses maximin, 20 iterations. | Keep both generation recipes, match rows before comparing. At each level show support, active gain mass, correction CV, angular error, DC and both certificate families. Count singletons separately. |
| Q variation ablation, verification bundle, proposition patch | Separate grid, independent 32-row approximation studies and the active-support angle argument | Sweep RF grids through class changes with reoptimization. Recheck approximations on each drive range. Prove the angle statement on its actual support. |
| Table VI runtime comparison | Recover the 20 matched historical inputs or document a newly sampled cohort | Randomize execution order, warm MATLAB first, repeat trials and show paired calls and times only for quality matches. Include PGA. Preserve failures and inferior stationary points. |
| antenna_basin_analysis.m, experiments 1 and 5 | Preserve all 36 rows, 23 starts and row IDs. Keep the measured anti-MRT complement distinct from the inverse direction. | Run both sweeps, add absolute link metadata before physical claims. Show per-position cosine, RF level, DC loss and dynamic range. Keep rows 19 and 29 visible. |

## What the 167 slots mean

In generator order, assign 1–16 to basis tones, 17 to inverse gain, 18–22 to perturbations, 23 to the below-median mask, 24–63 to two-tone splits, 64–67 to weakest-K, 68–117 to Sobol, 118–137 to gradient shifts and 138–167 to perturbed random vectors. Verify against the recorded start labels before joining historical data. The old antipodal direction is a mask. The gradient opposition implementation adds the orthogonal component. Basin hopping perturbs a random point. Label the actual construction and keep the old label for provenance.

## Release checks

1. Save start vectors once per family and row. Freeze seeds and verify amplitude, phase and frequency conventions. For a measured row retain the raw trace identifier.
2. Run the 87,984 controlled primaries, 360 additional references and 9,936 fixed-power primaries only after pilot review. The configuration enumerates these 98,280 jobs. Later transfers depend on observed classes. The 172 historical destination solves, correction studies, timing repeats and grid reruns are separate.
3. Recompute feasibility, PG, KKT and quality with a refined oracle. Resolve discrepant endpoints before grouping. Publish denominators for native success, stationarity and objective matching. A second class or failed bound alone does not prove another optimum.
4. Join each new figure to the source rows. Record exceptions and the relevant reviewer ID in [Issue #2](https://github.com/Dynkalm/WPT-paper/issues/2). The report's manuscript map identifies where the old statements must change.
