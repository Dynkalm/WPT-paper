# The optimization landscape of rectenna-aware multisine WPT

Open **WPT_landscape_coauthor_briefing.pdf** first. The question throughout is how much DC a transmitter can recover from the available RF budget. Initializations help probe the landscape and select useful alternatives.

| Pages | Discussion |
|---|---|
| 1–5 | How the submitted problem changes when the absolute voltage at the diode is restored |
| 6–10 | What changes as the drive increases and why a good solution can lose first place while remaining locally stable |
| 11–14 | Which losses matter in practice, how to recover power and how to know whether further search is worthwhile |
| 15–21 | Supporting arguments, additional examples, verification and questions for the coauthors |

The power levels in the controlled studies are ceilings on average RF input. The plotted DC values are model predictions. The workbook labels identify provisional channel profiles. The supplied files do not constitute a laboratory calibration.

Read **WPT_landscape_verification.md** for the audit and its limitations. The later labels in the `mrt_*` folders reflect the older studies whose outputs are used as controls. Only the new briefing and its companion verification record express the consolidated conclusions.

## Quick checks after extraction

Use an unpacked working copy, Python 3.12 and NumPy. Leave assertions enabled. The direct RF script regenerates two CSV files in that copy. No MATLAB installation or external downloads are needed for these commands if NumPy is installed. Run from the directory containing this README.

    python -B coauthor_audit/independent/compare.py
    python -B coauthor_audit/numerical/confirm.py
    python -B coauthor_audit/independent/rf.py
    python -B coauthor_audit/theory/crosscheck.py
    python -B coauthor_audit/independent/limiting.py

The first command compares stored original and regenerated records. Expect 39, 8, 2 and 0 losses above 1% in the first four rows. The second checks integer records, loss floors and the independent sweep. The third evaluates the waveforms and four figure paths directly on the RF grid. The fourth checks the nominal shapes and selected local calculations. The last evaluates the earlier limiting constants. These short checks do not repeat the long solver campaigns or the interval proofs.

## Files for deeper review

- `coauthor_audit/origin` contains the submission audit, MATLAB pilot replay tables, global bounds and selected logs. The historical and MATLAB reproduction routines require the original WPT-paper research repository and its data. This package excludes the workbook, MATLAB checkpoints and manuscript.
- `coauthor_audit/numerical/REVIEW.md` explains the independent sweep, chosen alternatives, failures and proof records.
- `coauthor_audit/theory/REVIEW.md` describes the transition and the continuous high-power intervals. The full joint interval replay is recorded in `coauthor_audit/joint.txt`.
- `coauthor_audit/independent` contains the full supplementary replay results, targeted comparisons, direct RF sections, pointwise certificates and counterexamples. The directories `mrt_global`, `mrt_recovery`, `mrt_counter` and `mrt_framework` contain reference material for these comparisons.
- The audit folders include selected research sources and saved inputs. Older scripts may refer to other original research folders or platform-specific compiled libraries. Run longer experiments in a fresh working copy with the corresponding original project. Preserve the supplied results as controls. Binary programs and local fonts are excluded.

## Editing and compilation

**WPT_landscape_coauthor_briefing.tex** contains the text, tables, equations and eight vector figures. Search for `\chap{7}` to locate the transition page. All figures compile from this one source, with the plotted coordinates embedded. When editing a result, update the coordinates, labels and caption together. Each page is composed separately. Check the SHEET and TARGET heights in the build log and inspect the rendered pages after editing.

Use a current TeX distribution with XeLaTeX and fontspec, Times New Roman and Arial. Run the following twice in a working copy.

    xelatex WPT_landscape_coauthor_briefing.tex

Tectonic can also compile the briefing. It uses installed fonts through fontspec when available. TeX Gyre Termes and Heros are fallbacks that can change line breaks. For the exact Windows layout used here, run the following in PowerShell from the unpacked directory. It makes a separate build folder. The fonts come from your local Windows installation. Keep that folder local.

    $target = Join-Path (Get-Location) 'local-build'
    New-Item -ItemType Directory -Path $target -Force | Out-Null
    Copy-Item -LiteralPath .\WPT_landscape_coauthor_briefing.tex -Destination $target
    foreach ($name in 'times.ttf','timesi.ttf','timesbd.ttf','timesbi.ttf','arial.ttf','arialbd.ttf') {
        Copy-Item -LiteralPath (Join-Path "$env:WINDIR\Fonts" $name) -Destination $target
    }
    Push-Location $target
    try {
        tectonic --keep-logs WPT_landscape_coauthor_briefing.tex
    } finally {
        Pop-Location
    }

With an already populated Tectonic cache, the offline command is `tectonic -C --keep-logs WPT_landscape_coauthor_briefing.tex`.
