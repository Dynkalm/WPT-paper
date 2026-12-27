# WPT-paper

**Manuscript v10.1 · [Response v11 and numerical supplement](revision/response-v11/README.md) · 27 December 2026**

[Warm-Start Reliability and Multi-Basin Structure in Rectenna-Aware Multisine Wireless Power Transfer](revision/v10.1/paper/1227ver10_1.pdf)

The practical question is whether a local solve delivers enough modeled DC power, when it fails, and what a transmitter gains by doing more work. The revision connects channel-dependent guarantees to observed shortfalls, recovery costs and a counterexample. The VNA supplied channel magnitudes. All DC powers are calculated.

**[Start with the v10.1 research guide](revision/v10.1/README.md)** · [Marked paper](revision/v10.1/paper/1227ver10_1_marked.pdf) · [LaTeX](revision/v10.1/paper/source/main.tex) · [Results and reruns](revision/v10.1/REPRODUCTION.md) · [Reviewer evidence](revision/v10.1/REVIEW.md)

From a fresh clone, run `python -B revision/v10.1/verify.py` with Python 3.10 or newer to check the release and trace the headline counts back to their inputs. The submitted study and its older physical conventions remain in the archive below.

| Start here | Contents |
| --- | --- |
| [TCOM reviewer checklist](https://github.com/Dynkalm/WPT-paper/issues/2) | Live priorities, completed fixes and outstanding evidence for each reviewer and editor request |
| [R4.1 physical-regime pilot](revision/physical-regime/) | [Technical report](revision/physical-regime/report/reconstruction.pdf), MATLAB pilot, independent verification, result dictionary and guides for coauthors |
| [Research pipeline and revision priorities](revision/research-review.md) | How the drafts evolved, what the archived endpoints support and which claims need further testing |
| [Experiment map](docs/experiments.md) | MATLAB and Python entry points, solver locations, configurations, inputs, outputs, and known rerun gaps |
| [Baseline](baseline/) | Browsable copy of the archive contents with their original filenames and relative paths |
| [Provenance](provenance/README.md) | Original ZIP, SHA-256 checksum, and a manifest mapping each ZIP member to its repository path |
| [Revision workspace](revision/README.md) | Where to start the physical parameter audit and keep later experiments |
| [AGENTS.md](AGENTS.md) | Instructions for working from the baseline in Codex |

The original scripts use working-directory-relative inputs and outputs. Make a disposable copy of `baseline/` for any rerun so the archived outputs remain available for comparison. The import was verified against the ZIP byte for byte. It did not rerun the numerical experiments.
