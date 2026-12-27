# When Does Initialization Matter in Rectenna-Aware Multisine Wireless Power Transfer?

## Reading the paper

Open **WPT_initialization.pdf**. The eight-page paper asks how much DC an ordinary local solve recovers, why its success depends on power, and how a transmitter can respond when the solve falls short. Pages 9–12 collect the technical arguments, secondary comparisons and study records. The manuscript is a coauthor draft. Authorship and affiliations are left for the collaborators to confirm.

The most useful figures for a first discussion are 2, 3, 4 and 7. Figure 2 compares the same power budget three ways. Figure 3 shows where the channel permits a guarantee. Figure 4 explains why the original agreement among starts deserves a closer look. Figure 7 separates finding a better waveform from knowing how much more power is still available.

The three regimes organize the physics. The boundaries vary with all 16 gains in frequency order. Gray in Figure 3 means the corresponding test leaves the point unresolved. It says nothing by itself about the number of local maxima. At high drive the convergence statements concern the update in (6) with exact integration. A transmitter sends a finite waveform. Use (8) and Table IV for that question.

## Editing and compilation

**WPT_initialization.tex** contains the text, tables, equations and seven vector figures. Searching for `\paperpage{5}` locates page 5. Each `\cols` command contains the left and right columns. Figure coordinates are embedded in the source so the document compiles without the data directory. If you change the results, also update the coordinates and captions. The source uses fixed page compositions for the illustrated draft. After editing, compare each SHEET height with its TARGET in the build log and inspect the PDF.

Use a current TeX distribution with XeLaTeX and fontspec, Times New Roman and Arial. Run the following twice in a working copy.

    xelatex WPT_initialization.tex

Tectonic can also compile the paper. It uses installed fonts through fontspec when available. TeX Gyre Termes and Heros are fallbacks that can change line breaks. For the exact Windows layout used here, run the following in PowerShell from the unpacked directory. It makes a separate build folder. The fonts come from your local Windows installation. Keep that folder local.

    $target = Join-Path (Get-Location) 'local-build'
    New-Item -ItemType Directory -Path $target -Force | Out-Null
    Copy-Item -LiteralPath .\WPT_initialization.tex -Destination $target
    foreach ($name in 'times.ttf','timesi.ttf','timesbd.ttf','timesbi.ttf','arial.ttf','arialbd.ttf') {
        Copy-Item -LiteralPath (Join-Path "$env:WINDIR\Fonts" $name) -Destination $target
    }
    Push-Location $target
    try {
        tectonic --keep-logs WPT_initialization.tex
    } finally {
        Pop-Location
    }

With an already populated Tectonic cache, the offline command is `tectonic -C --keep-logs WPT_initialization.tex`.

## Checking the numbers

Use Python 3.10 or later with the standard library. From the unpacked directory run

    python -B check_tables.py
    python -B check_phase_coordinates.py

The first check reconstructs the A12 voltage envelopes, repeats the power-grid comparison, counts the policy outcomes and checks the pilot and proof summaries. It reads saved results. The second replays the two channel arrangements of Section VI.C using rational arithmetic and the included original helper modules. It shows why sorting gains can hide a change of optimizer. The phase_map folder supplies imports for this check only. The package omits the original large solver archives and full interval proof runs.

## Evidence guide

| Where to look | Saved files under data | Interpretation |
| --- | --- | --- |
| Figures 1 and 6, Table III | power_reversal, B_power_fractions, B_starts | Case B has four leaders at 0, 5, 10, 15. The additional permuted point swaps 10 and 11. The ordinary random starts precede concentrated starts. Dense pairs have a positive floor. |
| Figures 2 and 5b | A12, A12_envelope, A12_close | The six numerical starting choices include a pure pair and a perturbed pair. Envelopes are in millivolts. The signed local comparison divides by restart DC. |
| Figure 3, Table I | inputs_68, bands, spacing | The inputs contain squared normalized gains as fractions. The bound on joint convergence and the voltage screen have separate columns. The cases overlap some earlier populations. |
| Figures 4 and 7a, Table II | stress_links, sweep, starts, resolution | A point is a link and a power ceiling. These are 96 simulated channels, not 9,696 independent channels. Thresholds use unrounded percentages. Read each policy cumulatively in the order printed. |
| Figure 5a, Table V | triplet, dynamics | The traces guide the eye. The limiting comparisons come from separate interval enclosures. |
| Table IV and Section VIII | pilot, convergence, entry, fresh384 | The old keys match pilot case IDs. In new_bound, prior and verified count as passes. An open bound cannot establish a miss. The fresh set contains 48 profiles at eight levels. |
| Tables VI and VII | confirmed_misses, miss_endpoints, pair_study | The six loss floors come from certified comparisons. The 100 challenge cases were selected. In Table VII the columns are guard, gain1, anchor, score6, gain6 and dense in row order. |
| Appendix D and costs | pilot_summary, pilot_runs, timings | Primary and replay runs have separate labels. Pilot times are seconds in the raw file. The other benchmark reports microseconds. |

All file stems in the table have the extension .csv. Tone offsets start at zero in the paper. The original component columns u1 through u16 and h1 through h16 correspond to offsets 0 through 15. The RF ceiling is the most average RF input attainable at fixed link and transmit power. Individual allocations often receive less.

## Scope of this synthesis

The submitted manuscript supplies the original question and high-drive reasoning. Report 3 supplies the physical correction and the pilot. Reports 4 and 5 supply the recovery studies, including the difficult cases. Report 6 supplies the distributed solutions and convergence tests. Report 7 supplies the fixed-channel power intervals and transition analysis.

Table II is a new tabulation of earlier saved outputs. The same channels, powers, return values and reference scores were reused. The package makes no new hardware measurements. The workbook profiles remain provisional until the laboratory mapping and measurement planes are established. The DC figures are predictions of the stated model.
