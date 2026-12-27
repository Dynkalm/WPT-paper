# The leading pair can miss a better resonant triple

## The shortest way to check the result

Read the first page of the PDF. The fixed challenger uses transmit-amplitude ratios 10, 4 and 3 on offsets 0, 6 and 12. Its power fractions are 0.8, 0.128 and 0.072. The third column of `channel.csv` gives gain ratios in increasing frequency order. With the channel held fixed, `waveforms.csv` compares the actual average RF power, peak input voltage and predicted DC for each direction. Indices in this package start at zero.

The question concerns the normalized-gradient iteration of Report 4. The full restart uses the leading gains, offsets 0 and 10. It starts with equal amplitudes of 1/√2, adds 0.001 to all 16 amplitudes and normalizes again. Every tone is available during the search. A restart on every possible pair is a different rule. A bound on every final two-tone allocation does not imply a bound on what a search could reach after leaving a pair.

The strongest statement follows from a third certified trajectory. Replacing offset 10 by offset 6 in the restart gives a feasible limit with at least 107.358224809 nW. The original three-way winner has at most 105.883507923 nW. Their separation proves the loss to global optimum exceeds 1.3736%. We do not claim the new limit is global.

## How to reproduce

Use a writable copy with Python 3 and NumPy. The files have no other runtime dependencies. Use assertions. Run the following in this folder.

    python -B example.py
    python -B diagnostics.py
    python -B sweep.py

The first command overwrites `link.json` and `certificate.json`, checking three trajectories plus two explicit feasible challengers and an upper bound for all final allocations with at most two tones. Integer polynomial and matrix work can take several minutes. The second command compares the result with two direct RF averages and writes `channel.csv`, `taps.csv` and `waveforms.csv`. The third command writes the numerical sensitivity table `sweep.csv`. To independently replay just the basic three-way falsification from saved squared coefficients, use `python -B verify.py link.json`. See `CHECKER.md` for the proof of its rounding, derivative and contraction bounds.

### Proof ledger

`certificate.json` stores large exact integers. Use a text viewer or Python to avoid spreadsheet rounding. For `MRT`, `dense` and `extra_0_6`, divide `F_D` by `scale_D`, and `L_R` by `scale_R`. The first is a center value. Bounds on the limiting objectives use an additional relative allowance of 10^−12. The unscaled integer fields in `dc_bounds_1e_9_nW` are in billionths of a nanowatt. The three original branches and every-pair entry round upward. Challengers round downward. The percentage fields ending in `_floor_e8` round downward and must be divided by 10^8. No comparison depends on the number of digits printed in the paper.

The main script checks the strict order of all three local limits and a stronger claim for every final two-tone allocation. For that latter test the two independent balanced phases give a product of two modified Bessel functions. Each increases with gain at fixed allocation. Hence the two largest gains suffice for an upper bound. Divide the power fraction of the weaker tone into 16,384 intervals, take each factor at its larger argument in the interval, multiply up and maximize across all intervals. For argument z with z²/4 ≤ 2, the omitted I0 series tail beyond 32 is bounded by 2·2^33/(33!)². Upward integer recurrence and one unit at scale 10^44 cover this tail. Since the gain-vector norm is below 6, the unbalanced RF tail is below 2·6^197/197!, also below one unit at this scale. The resulting bound 105.896876 nW is intentionally conservative.

### What the physical example represents

The channel was constructed by fitting a seven-path response to a failure pattern found in a targeted search over two competing frequency spacings. The proof then starts from exact integer tap parameters. It does not require the fit or any random seed. The path coefficients include the phase at 910.625 MHz. The scalar normalization sets the ceiling once at fixed transmit power 100 mW. All subsequent waveforms face the same link. In `taps.csv` the coefficients already include that normalization. At offset j the phase rotation uses −2π times j times the 625 kHz spacing times the delay in seconds. The largest echo delay is approximately 888 ns. The sum of the scaled path magnitudes is below 0.031, so the realization is attenuating throughout frequency. No claim is made that this particular channel occurred in a laboratory or is representative of a specific installation.

Why the triple works is visible already at fourth order. The product of tones 0 and 12 mixes with twice tone 6 to create a constant term. This increases DC relative to what gain ranking alone suggests. This mechanism motivates testing equally spaced triples as alternative starts. It provides no universal guarantee for an expanded search.

### Sensitivity

`sweep.py` changes the common drive x with frequency shape fixed. This is equivalent to changing transmit power on the original link by the factor (x/2.825)². The script uses a 256-point envelope and a finite update tolerance. The fixed triple wins at 10 consecutive sampled levels from roughly −12.319 to −12.181 dBm, exceeding a 1% advantage at four of those points. The proof concerns the nominal point. The strict terminal tests also imply persistence in an open neighborhood by continuity. The samples neither certify the whole interval nor estimate failure probability.

`sweep.csv` uses signed advantage 100(1 − best-of-three DC / fixed-triple DC). A negative entry only indicates that the three-way rule beat that specific fixed challenger. The model still assumes ideal phase compensation, constant matching and the nominal diode law. The practical severity depends on calibration and the deployment tolerance.
