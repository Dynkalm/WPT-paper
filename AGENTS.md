# Working on the WPT paper

- Read [the experiment map](docs/experiments.md) before changing or running a workflow. It identifies the original script variants, output files, and missing inputs.
- Use `baseline/` and `provenance/` as the reference for this import. Make a disposable copy for reruns that write relative paths. Keep revisions and new run outputs under `revision/`.
- Record the baseline commit, source script, input file hashes or channel generator and seed, power and channel conventions, numerical settings, and library versions for new results.
- Report legacy input gaps and uncertain physical conventions where they affect the analysis. In particular, the cross-solver scripts expect older CSVs and the measured-channel script normalizes each row to unit maximum.
- For a physical parameter audit, trace the configured values and units before changing the runs. Document changes to objective, solver, stopping rule, initialization, channel preprocessing, or power constraint alongside the results they affect.

## TCOM reviewer fixes

- Read the [research review](revision/research-review.md) and [live checklist](https://github.com/Dynkalm/WPT-paper/issues/2) before addressing a review comment. Refer to the affected IDs in the change description.
- After each fix, refresh issue #2, preserve other contributors’ edits and update the affected entries with a date and a link to the supporting commit, result or manuscript location. Keep partial work unchecked with the remaining action. Reopen affected items if evidence changes.
- Verify the issue after updating it. If GitHub is unavailable, report the pending IDs and evidence so the next update can reconcile them. Keep the tracker open across individual fixes.
