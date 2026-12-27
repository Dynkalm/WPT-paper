# Response v11 and supporting numerical evidence

27 December 2026 · [Manuscript v10.1](../v10.1/paper/1227ver10_1.pdf) · [Results and methods](../v10.1/REPRODUCTION.md) · [Live evidence checklist](https://github.com/Dynkalm/WPT-paper/issues/2)

The manuscript, marked copy, editable source and original 51-file v9.3 numerical supplement are unchanged. Response v11 revises all 42 replies. The response documents and editorial correspondence remain in the private local archive. This public page records the supporting research and does not indicate submission or acceptance.

## What changed from v10

* **Numerical precision.** The tight quadrature figures apply to [72 profile comparisons](../v10.1/supplement/position_checks.csv). The [2,355 RF evaluations](../physical-regime/results/rf_reference.csv) use different grids and have their own error maxima.
* **Endpoint quality.** [Historical counts](../v10.1/supplement/solver/legacy_counts.csv) now separate exit flags from independent screening. The [28 retained transfers](../v10.1/supplement/solver/legacy_transfers.csv) provide distances and gaps, with 19 PGA stationarity passes. This selected sample does not establish stability of the original clustering under every threshold.
* **Practical implications.** The revised evidence includes per-solver [paired costs](../v10.1/supplement/solver/pilot_pairs.csv), a sensitivity check excluding the three highest-range profiles and a four-tone power-cap calculation. At a 25% cap, equal shares on those four tones give 52.330 nW on Profile B at x = 2, below the capped MRT-started 52.409 nW.
* **Scope of the theory.** The reply supplies a sufficient harmonic condition for the closed-form weak-drive cutoff. With W equal to the span of harmonic indices, the condition is k_min > 5W. The degree-196 refinement still uses the actual carrier grid. The seven-path result concerns the specified restart strategy.
* **Physical interpretation.** The measured profiles supply channel magnitudes. The DC values are model predictions. The frequency assignment is numerical. The evidence distinguishes unknown geometry and the limitations of the static series-resistance study. The earlier inferred explanations for the Channel 25 dip and line-search failures have been qualified.

## Build the reviewer-facing numerical supplement

From the repository root, run Python 3.10 or later with a new output filename.

```shell
python -B revision/response-v11/build_supplement.py WPT_numerical_supplement_v11.zip
```

The [builder](build_supplement.py) verifies the source hashes from the [inventory](../v10.1/inventory.csv), retains the original paths cited by the response, adds [uniform.csv](../v10.1/research/output/mrt_recovery/uniform.csv) and appends [its data dictionary](paired-sweep.md) to the original README in the new ZIP only. It compares 9,696 paired results and confirms identical sets of 39 misses on 22 links. The equal-power file comes from [the comparison program](../v10.1/research/output/mrt_recovery/compare.py). No new optimization campaign was run.

**What remains outside the ZIP.** The original auxiliary phase draws for Triplet, the Rayleigh links, the separate 1,000-draw Profile B experiment and phase-aware reoptimization are unavailable. The fixed-waveform comparisons remain reproducible. The 39 shared misses use a best-found feasible reference. The independent global bounds answer a separate question. See the [archived v10.1 review](../v10.1/REVIEW.md) for the previous state of the checklist.
