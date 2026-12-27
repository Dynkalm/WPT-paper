# Which figures belong to this paper?

The [eight supplied PDFs](../paper/source/figures/) are the authoritative figures for v10.1. Keep their filenames when compiling [main.tex](../paper/source/main.tex) with pdfLaTeX. The author-supplied clean and marked PDFs are 14 pages each. The clean file identifies pdfTeX 1.40.29. A test compilation with Tectonic succeeded with typesetting warnings and produced 15 pages. Use the supplied clean copy for page citations. The Overleaf project is a clean source package. A separate final marked source was not supplied.

## The numbering changed

The first illustration came from PowerPoint. The next six plots were originally numbered 2–7. The later insertion of the VNA photograph as Fig. 6 moved the last two numerical plots to 7 and 8. The original MATLAB script in this folder is the same file as [the copy in the working plot tree](../research/figures-project/tcom_manuscript_v4/figures/matlab/make_matlab_figures.m). Its relative input path only works in that tree.

| Final figure | Source | How to recover it |
|---|---|---|
| 1. Signal chain | [Editable deck](fig1_system_model.pptx) | See the [PowerPoint generators](../research/figures-project/tcom_manuscript_v4/figures/powerpoint/) for the diagram and companion workflow. Use the supplied PDF for the paper. |
| 2. Profile B | `fig2_peak_energy_tradeoff` | Three spectra, envelopes and metadata. Original plot PDF matches the final PDF. |
| 3. Regimes | `fig3_operating_regimes` | Seven profiles in `fig3_regimes.json`. Final PDF differs from the earlier render. Preserve the final asset. |
| 4. Triplet | `fig4_triplet_bifurcation` | Branch and two barrier CSVs, plus metadata. Original plot PDF matches. |
| 5. Ranking reversal | `fig5_profileB_reversal` | Profile B sweep and two paths between candidate solutions. Original plot PDF matches. |
| 6. VNA | [Setup](Setup.png), [transmitter](tx_antenna.jpg), [receiver](rx_antenna.jpg) | [Final montage](../paper/source/figures/fig6_vna_testbed.pdf) is supplied. No verified one-step export for this exact layout was located. |
| 7. Recovery and counterexample | `fig6_recovery_and_7path` | Seven-path data and stage summaries. The earlier plot still references Table III. The final figure uses Table IV. |
| 8. Certification | `fig7_global_certification` | Counts in the MATLAB source, checked against the certificate tables. Original plot PDF matches. |

## Rerun without overwriting manuscript graphics

Run these commands from the v10.1 folder. Choose a new path outside the repository.

```shell
python -B workspace.py ../../../wpt-plots --figures-only
cd ../../../wpt-plots/figures-project/tcom_manuscript_v4/figures
python -B -X utf8 -c "import compute_all_figure_data as f; f.generate_fig2(); f.generate_fig3()"
python -B -X utf8 compute_figs456.py
matlab -batch "cd('matlab'); set(groot,'DefaultFigureVisible','off'); make_matlab_figures"
```

The generators share the low-drive routines in `figures-project/verify_low_drive_bounds.py`. Use the split invocation shown above. The later script writes the four-column gain layout used by the MATLAB reader. All 14 [CSV/JSON inputs](../research/figures-project/tcom_manuscript_v4/figures/data/) reproduced byte for byte. The six newly exported RGB PNGs matched the historical MATLAB PNGs pixel for pixel. The archived MATLAB PDFs for final Figs. 2, 4, 5 and 8 match the corresponding v10.1 source files byte for byte. This check does not imply identical PDF metadata on a fresh build. If only the plots are needed, the two Python calculations can be skipped because the input data are saved.
