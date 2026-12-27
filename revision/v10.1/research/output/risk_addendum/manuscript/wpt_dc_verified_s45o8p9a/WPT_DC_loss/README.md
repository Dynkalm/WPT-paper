# Predicting consequential DC loss in multisine wireless power transfer

## What to read

Read pages 1 and 4 of the addendum first. Page 1 gives a link where the decision reverses. Page 4 asks what to do about it at low computational cost. Pages 2 and 3 state the tests. The appendix and the files below explain their scope and verification. The companion manuscript is *The Optimization Landscape of Rectenna-Aware Multisine Wireless Power Transfer*. Its original studies are unchanged.

The question is whether a feasible alternative can deliver enough additional DC to justify looking for it. We illustrate this with 1% of the unknown global optimum. The engineering tolerance is a design choice. A lower bound on a rival and an upper bound on the original search are enough to prove a shortfall. A guarantee of success instead requires a global upper bound or an applicable structural result.

These are nominal model calculations. Calibration, varying phases, load changes, switching overhead, estimation error and rectifier saturation are outside this check. Treat the fine sweep as a retrospective comparison. Nearby power levels on the same simulated link are correlated. Counts are not field probabilities.

## Try one link

Use Python 3.11 or later with NumPy, with assertions enabled. Work in the unpacked WPT_DC_loss directory. Keep the directory structure. The scripts resolve their data paths relative to themselves. The checker reads no terminal solver results.

```text
python -B risk_addendum/check_link.py --link 24 --dbm -20
python -B risk_addendum/check_link.py --link 15 --dbm -11 --steps 6
python -B risk_addendum/check_link.py --link 15 --dbm -10.5 --steps 1
python -B risk_addendum/audit.py
```

1. The first example certifies the strongest tone as the only local maximum and the unique global maximum. The exact normalized-gradient iteration converges there when started with positive amplitude on that tone. A transmitter can send the tone directly.
2. The second example bounds every future iterate from the MRT start. Its automatic radius gives a loss floor of about 1.795%. Table II uses radius 0.06 and obtains 1.796%. The audit checks the latter and the 0.071 nW bound on remaining improvement.
3. The third example warns that a neighborhood of the strongest tone returns to it. The tracking warning uses unoptimized trial waveforms and proves a loss of at least 3.555%. The first MRT update is a stronger feasible competitor. The audit combines its lower bound with the tone's upper bound to prove at least 6.203% loss for staying on the tone. This is a different operating point from example 2.
4. The audit checks the stored results, the 21 continuous intervals, the selected reversal and all 14 verified trajectory records and 58 fine-grid tone warnings by separate numerical RF integration. The 14 records are two after eight steps and twelve after sixteen. They describe twelve distinct points. The shifted grid of 65,537 samples is a numerical check. The guarantees come from inequalities and outward arithmetic.

To try a new channel, replace `--link 15` with `--gains` followed by 16 positive **linear amplitude gains in frequency order**. The frequency offsets are 0 through 15 on the grid in (3). Column h1 is offset 0. The suffix of S15 denotes simulated link number 15, whereas W13 denotes workbook position 13. The strongest tone on link 15 is offset 8. The file column labels and tone indices start at different numbers.

Use `--dbm` for the maximum attainable average RF input, in tenths of a dBm from −20 to 0. With transmit power in watts use 10 log10(1000 P_T max h_j²). Changing the allocation generally changes the actual received power. The drive model assumes matched input at 50 ohms, diode scale 27.153 mV and a 1600 ohm load. The checker reports an approximate upper limit on aligned peak voltage. Apply the relevant physical operating limit separately.

The optional `--percent` takes a percentage strictly between 0 and 50 and defaults to 1. The optional `--steps` takes an integer from 0 through 20 and defaults to 16. Positive step counts refer to the exact map (4), initialized at the normalized gain vector. The trajectory implementation requires drive norm below 8. A warning of excessive loss applies to the specified choice. An undecided check gives no safety guarantee. The absence of a trajectory warning cannot justify dispensing with an inexpensive comparison.

## Evidence and how to replay it

Use a working copy. Replays refresh the corresponding CSV files. No internet connection is required once Python and NumPy are installed.

| Folder under risk_addendum | What the files establish | Order of scripts in that folder |
| --- | --- | --- |
| bounds | Condition (14), its 32-bin refinement and high-precision cross-checks. PROOF.md gives the detailed derivation. The counts are 513 and 711 on the fine sweep. | screen.py, check.py |
| leader | Ordered squared gain ratios, stable loss intervals in Table I, and explicit neighborhoods around the strongest tone. The rational x bounds in bands.csv are primary. The dBm columns are for reading. | band.py, points.py |
| certificate | Outward enclosures for Table II and the automatic early checks in Fig. 2. The numerical search only nominates cases. Integer verification accepts each claimed loss. | verify.py, verify.py --fixed16, sweep.py, verify_sweep.py |
| warnings | Lower bound (13), comparison against all final one- and two-tone allocations, numerical alternatives and CPU timings. Only the moment-versus-tangent clearances are verified here by integer arithmetic. | screen.py, integer_check.py, assess.py |
| root of risk_addendum | reversal.csv and rf_recheck.csv, counts, saved comparisons and independent numerical RF checks. | audit.py last |

For example, run `python -B risk_addendum/certificate/verify.py` from the unpacked directory. The automatic test is evaluated at 0, 8 and 16 steps. It compares against a single tone and an equal split on the two strongest tones. The engineering comparison also optimizes that split, which is a separate calculation. A final waveform with two active frequencies is different from a restart that permits other frequencies to enter.

Figure 1 reads the MRT and tone powers in mrt_recovery/bank.csv. Figure 2 uses the same file's loss_one column together with certificate/proof_sweep.csv. The labels beneath its bars are supplied by certificate/sweep.py. The local comparison reference in best_nW is the best feasible waveform found. It need not be globally optimal. The numerical counts above 1% fall from 39 to 8, 2 and 0 when keeping the best result after each additional comparison. In the final comparison the archived procedure took up to eight updates from the leading pair, using equal power on that pair if the split collapsed to one tone. This final step has its own cost. Its runtime is excluded from the 0.32% figure.

The sibling mrt_recovery, mrt_global and mrt_framework folders contain the input tables and numerical reference data used by the checks, plus the CPU kernel. The original channel generation, historical solver campaigns and the separate high-drive proof are not rerun here. The 74 pilot rows, 384 additional inputs, 68 earlier shapes and 96 simulated links are distinct study sets. Do not combine their denominators.

## Optional timing replay

Run `python -B risk_addendum/warnings/bench_inputs.py`. In risk_addendum/warnings compile with `g++ -O3 -std=c++17 -fno-fast-math benchmark.cpp -o benchmark`. Run the executable with the contents of stress_drives.csv or fresh_drives.csv on standard input. The following portable example uses Python from that folder after compilation.

```python
from pathlib import Path
import os, subprocess
exe = Path("benchmark.exe" if os.name == "nt" else "benchmark").resolve()
for group in ("stress", "fresh"):
    with open(group + "_drives.csv", "rb") as data, open(group + "_replay.csv", "wb") as out:
        subprocess.run([exe], stdin=data, stdout=out, check=True)
```

Table III reports medians of seven shuffled rounds, each measuring mean time per input. The split solves a scalar balance of marginal gains in the balanced carrier average. The conditional split includes the floating-point screen. Solver times are for the CPU implementation in the package. The samples exclude verification, acquiring the channel, RF switching and other hardware costs. The screen and the much heavier proof of eventual loss serve different purposes.

## Editing the paper

The standalone LaTeX file includes both vector figures. Use Tectonic or XeLaTeX twice. The exact build used Tectonic and Times New Roman on Windows. The source looks for the local Times files, then the Windows font directory, and otherwise uses fontspec when available with Times New Roman or TeX Gyre Termes. Fonts and compiled executables are not redistributed. Each page uses two explicitly balanced columns. After editing, check the SHEET heights in the log against the target and inspect the rendered pages.
