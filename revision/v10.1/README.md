# WPT manuscript v10.1 · coauthor handoff

**27 December 2026 · TCOM-TPS-26-3198 · [Latest response and supplement guide](../response-v11/README.md)**

[Read the clean paper](paper/1227ver10_1.pdf) · [See the marked paper](paper/1227ver10_1_marked.pdf) · [Edit the source](paper/source/main.tex) · [Reproduce the evidence](REPRODUCTION.md) · [Check reviewer coverage](REVIEW.md)

## What changed in the research?

The original paper found strong agreement between local solvers. The earlier operating scale favored coherent peaks. A realistic power sweep asks a harder question. **When solvers agree, how much DC might a different waveform still recover?**

At weak drive, concentrating power on the best tone can maximize the useful RF energy. At greater drive, distributing amplitudes can increase the coherent peak. In between, different frequency groups can exploit the diode nonlinearity. Their relative ranking can reverse with power even when the channel stays fixed. The paper gives channel-specific sufficient conditions, and uses comparisons against feasible waveforms and independent upper bounds where those conditions leave a gap. An uncertified point alone tells us nothing about how many maxima exist.

Three experiments explain why the distinction matters.

* **Solver agreement.** All 228 primary MRT-started returns matched the selected pilot reference. Equal power matched it 228 times too. This checks consistency against a finite search. It does not establish either global optimality or a universal speed advantage.
* **Consequences.** On the same 96 simulated links, a 5 dB grid revealed no shortfall above 1%. With 0.1 dB spacing, 39 of 9,696 operating points on 22 links exceeded that level. A strongest-tone check, a split and eight further updates reduced the largest observed gap from 5.642% to 0.352%. The reference was the best feasible candidate found. The deliberately selected grid and repeated channels do not estimate a population failure probability.
* **Limits.** On a separate seven-path channel, another pair proves a shortfall of at least 1.37364127% for the specified leading-pair procedure. For a global loss guarantee, the paper also evaluates upper bounds. Among 74 eligible pilot cases, 32 direct MRT waveforms and 65 finite optimized waveforms were certified within 1%. Failure to certify is inconclusive. One percent is an illustrative tolerance.

## Which files should I use?

| Need | First stop |
|---|---|
| Cite the manuscript, identify final graphics or edit the text | [Paper folder](paper/) and [figure numbering guide](artwork/README.md) |
| Check a numerical claim | [Evidence and replay instructions](REPRODUCTION.md) and [supplement](supplement/) |
| Find original experiment code or inspect previous reports | [Research guide](research/README.md) and [code index](code-index.csv) |
| Distinguish a historical response from a new result | [Reviewer evidence](REVIEW.md) and [live issue #2](https://github.com/Dynkalm/WPT-paper/issues/2) |
| Check a file's origin | [Source archives and hashes](PROVENANCE.md) and [inventory](inventory.csv) |

Run `python -B verify.py` in this directory for a read-only check (Python 3.10+). Run `python -B supplement/summary.py` for tables. See [the rerun guide](REPRODUCTION.md) before running experiments. Historical programs may overwrite their output tables.

## Scope of the archive

The delivered paper is v10.1. Its companion numerical archive is labeled **v9.3** by the authors. We preserve both designations. The manuscript uses the term “measured” for 36 profiles of 16 transmission magnitudes. The spatial columns are assigned to tones in software. Load DC, phase and resistance results are predictions. Reuse of these files does not establish a calibrated end-to-end test. The private local ZIP additionally carries the exact submitted bundles, reviewer correspondence and historical working materials. This repository has no journal submission function.
