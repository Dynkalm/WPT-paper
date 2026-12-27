# WPT report 4 · When MRT initialization misses a better waveform

## Start here

Read pages 1–3 for the research question and six counterexamples, pages 4–6 for the alternative initialization and tests, and pages 7–9 for the stopping decision and limitations. The editable TeX file is standalone. Run `tectonic WPT_multitone_recovery.tex` from the package directory or use a full TeX installation. The report does not load data from an external path.

Three comparisons answer different questions.

| Question | First file to open | What the number means |
| --- | --- | --- |
| Did an exact MRT start miss a better solution? | `guard.csv` | A conservative lower bound on loss. Positive proves a miss. The last column retains the single-tone alternative. |
| Did another tested start do better? | `summary.csv` and `bank.csv` | An observed shortfall to the best feasible score found. No other basins are ruled out. |
| Can I stop at 1% loss? | `pilot.csv` and `fresh_mrt.csv` | An upper bound or a pass flag for the actual normalized waveform. An open case may still be globally optimal. |

In `pilot.csv` the column `new_bound` is authoritative for this update. **prior** retains one of the 44 earlier passes. **verified** is one of 21 newly checked original rays. **open** records one of the nine unclosed cases. The earlier `optimized` and `optimized_max_loss_pct` columns are retained for comparison. Large open ceilings are bounds, not observed losses. The source case keys are unchanged.

## Use the rule on a link

Input is a length-16 positive real magnitude vector in increasing frequency order. The common scale cancels because the RF ceiling is specified separately. For known absolute gains and transmit power use `10*log10(1000*PT_watts*max(h)**2)` in dBm. Values outside −20 to 0 dBm are outside this interface. The code models phase alignment, a 50 ohm input and a fixed nominal diode. Its predicted DC in nW has no calibration guarantee.

After building the search library below, try

    python -B recommend.py A12 -13.75 --full
    python -B recommend.py W23 -17.25 --full

Or use Python directly.

    from recommend import choose
    answer = choose(h, ceiling_dbm=-15.0, full=True)
    u = answer['u']
    print(answer['choice'], answer['scores'][answer['choice']])

The normalized amplitudes are `u`. Transmit powers are `PT_watts*u**2`. The default retains the MRT solve, strongest tone, optimized split and up to eight updates. The optional full rule retains all four plus the dense pair restart. The returned `certified` field is always false. Global verification is a separate decision. A short candidate is feasible and need not be stationary. All final scores here use the 2,048-point envelope after a 256-point search. Near ties can change which waveform is returned.

A12 should move from about 65.0459 to 66.5492 nW. On W23 the short rule retains roughly 10.4884 nW and the full restart gives 10.5238 nW. This example shows why a weak initial pair score is insufficient reason to discard a restart.

## Build and quick checks

Tested on Windows x64 with Python 3.12, NumPy 2.3.5 and GCC 16.1. Use a copy of the package for reruns. Scripts overwrite their corresponding local CSV outputs. Python assertions must be enabled. The supplied source and frozen tables require no MATLAB, remote repository or original workbook. Run in this directory. In PowerShell limit BLAS threading with `$env:OPENBLAS_NUM_THREADS='1'`.

    g++ -std=c++17 -O3 -ffast-math -march=native -static -shared engine.cpp -o engine.dll
    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -march=native -static outward.cpp -o outward.exe
    python -B smoke.py

Only the numerical search library uses fast math. Do not use it for either global test. For Linux omit `-static`, build the shared library with `-fPIC -shared` as `engine.so` and omit `.exe` for the executables. The Windows build was tested here. `smoke.py` checks the waveform interface, example values, proof and table counts, and a small outward test. No executable binaries are distributed.

## Reproduce the paper

The supplied tables let readers check the headline results without running over a million local searches. The longer steps can take minutes or longer on a workstation. Keep the input files and their row order. Use the commands below in sequence for a full rebuild.

### 1. Reproduce the exact trajectory and geometry checks

    python -B proof.py
    python -B experiment.py target
    python -B structure.py

The first command requires only NumPy and the channel table. `python -B proof.py A12` checks a single link and writes `partial.csv`, leaving the complete table alone. The full run writes `certified.csv`. Results can appear in a different order due to multiprocessing. The exact proof does not depend on the search DLL or its speed settings. `PROOF.md` documents the error budget and proof restrictions.

`endpoints.csv` compares six starts on each of eight targets. `mixtures.csv` is the 101-point path between MRT and equal-pair starts. `neighborhoods.csv` includes 21 ceiling steps and two sets of 20 independent Gaussian dB perturbations per target. The two additional controls are W36, where the single tone wins, and W13, where the MRT-started result beats the pair. `structure.csv` holds the predicted first-order support and direct-RF derivative comparisons. `limits.csv` holds outward DC comparisons before the tone check. Figure 1 uses the first 21 A12 trials. Figure 2 uses the pair and progression columns of `structure.csv`.

### 2. Rebuild the two independent simulated populations and the old-case replay

    python -B experiment.py
    python -B stress.py
    python -B bank.py
    python -B compare.py
    python -B polish.py
    python -B compare.py bench

`experiment.py` generates `assessment.csv` in fixed order with 384 fresh, 30 unresolved pilot and eight target cases. The 48-profile generator uses seed 20261217, independent complex Gaussian taps, one zero delay and the other delays uniform within each span. Path amplitudes decay as exp(−delay/span). Each response is sampled at 625 kHz spacing. A separate challenger bank tries all 120 equal pairs, four absolute Gaussian vectors and uniform. Its selection uses numerical comparisons. The archived targets are case studies, separate from the simulated populations.

`stress_links.csv` stores the 96 magnitudes, keyed from 0. Seeds 478901 through 478996 give one fixed equal-variance ten-path realization per link. `stress.csv` gives preliminary results. Use `bank.csv` for the final five cumulative comparisons. The added five dense challengers start at two unit entries plus 0.001 on each coordinate before normalization. The policy restart itself uses a unit-norm equal pair plus 0.001 on all coordinates before renormalization. These conventions are intentionally recorded separately. The total number of extra starts is 96 × 101 × 130. The table stores the winner, candidate values and aggregate cap counts, not 130 separate trajectories. The stress and wide populations are distinct, so the contrast does not isolate power spacing as the only cause.

The numerical solver uses the Bessel envelope with 128 or 256 slope samples, a normalized gradient, nonnegative clipping and a support mask derived from the gcd of occupied absolute harmonics. This avoids artificial exit from an exactly invariant RF face. Surviving coordinates can still be affected by grid aliasing. Base search tolerance is a step of 2e−11 with 12,000 updates. The stress bank uses 1e−8 and 5,000 updates per challenger. Its winner is refined at 256 points and cases with a discrepancy or high residual are rechecked at 2,048. `polish.csv` covers the 62 high-residual fresh rows, three neighborhood trials and one stress row with an additional long solve. Original records are preserved. `uniform.csv` independently pairs the distributed starts at 256 points and a 60,000-step cap. `benchmark.csv` reports median C++ kernel costs over seven randomized repeats after a warm-up. Run this timing step on an idle system.

### 3. Reproduce the global ceiling test

Build the fast screens with the same strict arithmetic flags as the verifier.

    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -march=native -static bound.cpp -o bound.exe
    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -march=native -static -DGRID=97 bound.cpp -o bound97.exe
    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -march=native -static -DGRID=243 bound.cpp -o bound243.exe
    python -B bounds.py 1501
    python -B refine.py
    python -B freshref.py
    python -B replay.py
    python -B audit.py

`thresholds.csv` and `jobs.txt` define the targets. The first pass allows 1,501 nodes at M=49. Remaining pilot and target screens use M=97 and 60,001 nodes. Remaining fresh cases at or above −12.5 dBm use M=243 and 1,801 nodes. The three output files are `bounds_new.csv`, `refine.csv` and `fresh_refine.csv`. The screen can leave a case open. Its positive results are provisional until replay.

To verify frozen results skip directly to the last two commands after the basic build. `replay.py` regenerates the inputs from nominal decimal data and rechecks successful cases from the root using the separate outward verifier. `replayed.csv` is its 259-row log. `status.csv` is the 422-row decision ledger. Use `verified` and `saved_verified`, never a preliminary `closed` flag. The fresh cases use the 16 decimal `b` coefficients stored in `assessment.csv`. `audit.py` computes `guard.csv`, `pilot.csv`, `fresh_mrt.csv` and `summary.csv`. It tests actual refined MRT directions against the corresponding caps. It can also run on the supplied verification tables. For exact integers, open CSVs as text or read with Python. Spreadsheet import can truncate long numbers.

### 4. Read the original global check and fallback

`prior/` is an unchanged snapshot of the earlier 74-case verifier and its readme. Its commands run from inside that directory. `prior/results.csv` is the baseline, while the parent `pilot.csv` records the new decisions. `prior/direct.py` supplies the separate complete RF subdivision fallback and supports a finite split budget. It can be very expensive. The report makes no claim of completion for the nine open pilot cases. The new tests target a 1% performance bound instead of exact uniqueness.

## Provenance and interpretation

`shapes.csv` contains 59 raw profiles from the local WPT physical-regime cases table. `open.csv` combines the earlier unresolved input rows and their old ceilings. Gain ratios and exact archived decimal coordinates define nominal mathematical problems. The original workbook's absolute calibration, antenna mapping and reference planes remain unresolved. The original reports and manuscript are unchanged. All experiments and derived files here were kept local.

Power columns labeled nW are modeled DC. Offset numbering starts at zero. CSV vector fields use suffixes 1 through 16. `focus` lists offsets carrying at least 0.1% of transmit power. `rho` is the largest tangent eigenvalue of the normalized objective Hessian divided by its radial multiplier. Interpret it as local stability only at stationarity. `resid` is the norm of the gradient component tangent to the unit sphere divided by the radial multiplier. `loss_one`, `loss_two`, `loss_three`, `loss_short` and `loss_rich` retain all preceding candidates. Relative loss is a percent of the higher reference DC. Below 1e−5 percent differences are treated as numerically negligible in the start comparisons. A small empirical difference never triggers an automatic global pass.
