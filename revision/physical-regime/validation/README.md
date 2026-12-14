# Independent numerical checks

For a quick handoff check run `python validation/check_release.py` from the parent directory. It uses only the standard library and checks audit hashes, case keys, paired starts, replay completeness, direct RF agreement, status labels, stability probes and MRT DC inversion. It needs the completed case summary. Use the slower verification below to regenerate the numerical evidence after a solver change.

These checks are designed to catch a plausible-looking result with the wrong physical units, carrier sampling or feasibility. Run them from the parent folder with Python 3 and NumPy. The published run records its exact versions in [independent.json](../results/independent.json). No MATLAB files are imported into Python.

~~~text
python validation/verify.py --self-test
python validation/verify.py --results rerun
~~~

The first command tests Bessel values, analytical derivatives, finite differences, Taylor bounds and a two-tone angular scan. The second also reads the four pilot CSV inputs and writes independent.json in that directory. Omitting the results option targets the shipped results. A failed assertion means the run is unverified. Match source hashes and identify the first offending row before using any numbers in the paper.

| Check | How it is independent | What it can catch |
|---|---|---|
| RF reconstruction | Use 300,007 direct carrier nodes shifted by 3/8 sample, a different grid from either MATLAB rule. Compute energy and derivatives from RF samples. | Lost factors of two, incorrect dBm conversion, envelope or gradient errors. |
| Solver output | Recompute projection, normal-cone residual, DC by bisection and all primary counts. | Optimistic native flags, missing cases, an incorrectly scaled objective. |
| Stability and global tests | Use full moment matrices, direct tilted RF variance and an independent positive series for loss. | Missing symmetric pairs, an invalid local-to-global inference, numerical cancellation. |
| Candidate optimality | Search 42 two-tone problems at 16,385 angles each, then test mixed, sparse and nearly pure vectors on every interval pass. | A single superior feasible vector invalidates a proposed certificate. A finite search alone never proves uniqueness. |
| Submitted theorem | Recreate physical and historical grid bounds and compare numerical values and pass flags. | Confusing envelope length with Q or carrying normalized workbook results over to a different input scale. |

In MATLAB, [check_rf.m](../check_rf.m) runs direct 400,000, shifted 400,000 and 800,000 rules on every returned vector, including replays and the W13 witness. [probes.csv](../results/probes.csv) checks both perturbation sizes by direct RF integration. Changes to support or clustering should be checked in the summary tables too. Grid refinement of a returned point and a fresh optimization on a different grid answer distinct questions.
