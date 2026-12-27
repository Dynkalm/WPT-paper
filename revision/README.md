# TCOM revision workspace

**[Response v11](response-v11/README.md)** tracks the new evidence, 42 replies and supplementary package. The paper remains v10.1.

**Current revision** · [v10.1 paper, source, research files and reproducibility guide](v10.1/README.md). Start there for the 96-link sweep, 39 missed operating points, 384 timing cases, high-drive intervals, hardware sensitivities and seven-path example. [Physical-regime](physical-regime/) holds the original 76-case MATLAB pilot underlying the revised solver tables. The review below refers to the earlier submission.

Use the [research review](research-review.md) to trace the submission back to the experiments. The [reviewer checklist in issue #2](https://github.com/Dynkalm/WPT-paper/issues/2) is the shared record of progress.

## Updating the checklist

Use the comment IDs in commits and pull requests, for example `R1.6` and `R4.5`. After each fix, update the corresponding lines in issue #2 with the date and a link to the evidence. For partial work, keep the box open and say what remains. For a point already correct in the submitted paper, record the exact location. The editor items also track coverage in the supplementary response.

## Experiments

The [physical parameter audit](physical-parameter-audit.md) traces the scale of the archived inputs. The [physical-regime study](physical-regime/) reruns the optimization under controlled ceilings and common transmit powers. Begin with the [report](physical-regime/report/reconstruction.pdf) or follow the [migration guide](physical-regime/MIGRATION.md) to locate a workflow.

Begin with the physical parameter audit. Use the experiment map to trace the simulated channel amplitudes, transmit-power constraint, received RF power, rectenna input voltage, and diode exponent through the original MATLAB scripts. Trace the workbook and its per-row normalization separately so relative channel shapes and absolute gain are accounted for explicitly. Record the source lines, units, and unresolved assumptions in the audit. [Experiment map](../docs/experiments.md)

Put later experiment code, run configurations, and new results here as they are developed. Record the baseline commit, run command, input files or channel seed, power and scaling conventions, solver settings, and output location with each comparison. Report any changes to the scientific method with the run that uses them.
