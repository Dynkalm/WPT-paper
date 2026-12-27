# When can a multisine transmitter stop at MRT?

## What a coauthor should read first

The six-page note gives the argument. Page 1 compares two different decisions. One transmits MRT unchanged. The other starts a local optimizer at MRT and transmits the final waveform. Page 2 explains the role of resonance. Pages 3 and 4 derive the bound. Page 5 describes its coverage and page 6 gives a globally convergent fallback.

For the 74 nominal problems, the raw waveform can always be improved. In 32 cases the possible gain is already small enough to accept raw MRT at the chosen 1% loss tolerance. After local improvement 44 qualify. The 30 remaining cases have unresolved upper bounds. This is a deterministic case study. It offers no distributional success probability and makes no assertion about a measured rectifier.

Open results.csv to inspect a row. An example is the near-tie shape at ID 58. The loss of raw MRT lies between 61.455% and 61.606%. The saved local solution loses at most 0.389%. The last number remains valid even if another basin exists.

## What changed from the earlier pilot

Both the strongest-tone and equal-pair starts already existed. The new test bounds the best possible waveform in the full problem. It uses saved directions and does not rerun any of the eight starts or historical optimizers. A separate argument checks a fixed W23 waveform against the whole set of two-tone designs. The earlier off-grid local solver numbers for W23 and A12 are context. They are outside the 74 pilot cases and the reproduced proof checks. This package does not claim to certify those solver trajectories.

## Quick checks

Use Python 3.12 with NumPy. The test machine used Python 3.12.16 and NumPy 2.3.5. Run the commands in this folder with assertions enabled. No MATLAB, external datasets or network connection are needed after installing NumPy.

    python -B audit.py
    python -B direct.py --check
    python -B four.py

The first command rebuilds results.csv, checks the DC inversion by independent decimal exponentiation, checks the two analytic tail limits and recomputes the envelope objective and gradient by one-sided polynomial powers for IDs 1, 58, 178 and 352. The second checks consistency of all 74 enclosure pairs against a separate direct RF series. It does not perform a second global optimization. The third checks the W23 support comparison. Expect a two-tone log ceiling below 0.558914 and a four-tone log floor above 0.565134.

## Rebuild the global upper bounds

These commands overwrite the corresponding result tables in this folder. Work in a copy if you want to compare files. No command edits the original WPT project.

    python -B verify.py
    python -B search.py 27 58 1 8 17 39 49 53 57 60 67 76 86 98 108 112 116 117 119 126 135 145 157 167 171 175 176 --budget 24
    python -B search.py 361 383 397 409 419 423 445 455 459 --budget 24 --out fixed.csv
    python -B audit.py
    python -B direct.py --check

The first pass uses 243 envelope points and at most 28 contractions per problem. It can stop early upon a conservative relative DC gap of 0.000001 as a fraction or when the box stops shrinking. It certifies 38 cases at the 1% target. The next two commands start fresh upper problems with 49 points on the unresolved 36 cases. The algorithm splits at most 24 times per case, using 762 splits in total. Six more cases clear 1% at IDs 17, 27, 58, 117, 455 and 459. No tested midpoint improved the stored feasible value. The checker takes the smaller certified value bound for each case. The locations of the two envelope maximizers can differ.

## Reading the evidence

- inputs.csv contains id, shape, mode, level, PT in W, pmax_W in W, 16 scaled channel magnitudes and 16 saved amplitudes. The column h1 corresponds to zero-based offset 0. For controlled rows level is the maximum attainable average RF power in dBm. For fixed rows it is the transmit power in mW.
- bounds.csv holds the first-pass upper and lower values. search.csv and fixed.csv contain subdivision results. Columns ending in _D encode integers with divisor 10^34. Import those columns as text to avoid spreadsheet rounding.
- results.csv contains both waveforms' actual RF input power in dBm, aligned peak voltage, split count, relative loss bounds in percent and the decision at 1%. The raw minimum loss comes from comparing the raw upper value with a feasible lower value. The maximum losses use a global upper bound. The floating-point display columns are summaries. The classifications use integer inequalities.
- Within means that the loss relative to optimal modeled DC power is at most 1%. Exceeds means an explicit feasible comparator proves greater loss. Open means neither conclusion follows. An open row with a 30% upper loss bound need not actually lose anything.
- All positive coefficients and circuit parameters are treated as nominal. ID 352 exceeds 1 V. Physical interpretation of the workbook rows still needs calibration and confirmation of the frequency mapping.

## Why the numerical bounds point outward

The exact decimal channel parameters define the problem. The verifier forms lower and upper integer enclosures of b using rational squares. The upper model uses the same upward-rounded b at every step, including the gradients. A lower candidate uses the lower b and linear convolution. The stored candidate ray is clipped at zero, truncated at 34 decimal places and renormalized with outward square-root bounds. The nominal raw direction b / norm(b) is enclosed by combining opposite ends of the numerator and denominator. Independent direct RF checking uses the saved nonnegative ray before truncation.

For the envelope series both coefficients and the convolution kernel are nonnegative. If A is the sum of the physical amplitudes and E is a uniform absolute coefficient error in integer units, each convolution step admits the new error 1 + ceil(E A^2 / (4 n^2)). The same series with factor 1/(n+1) gives the gradient kernel. The scalar Bessel series bounds omitted terms. One additional integer unit covers the unbalanced RF remainder. The Cauchy weights stop at 98 because even the omitted derivative tail at norm 47 is smaller than one unit. The DC checker brackets the inverse of (1 + 3.394125 y) exp(y) by bisection, with a positive Taylor sum and a geometric tail.

The branch search also uses the upper multiplier bound 2k + sum over n>k of 2(n-k)q_n / F0. It follows by dropping the negative terms in the same Euler identity as the lower bound. The new constraint from page 4 uses the upper multiplier in place of its unknown true value. Squared coordinate distances to a box use the farther endpoint in each coordinate. The exponential loss bound is evaluated by exp(z) <= 1/(1-z) for 0 <= z < 1. Where this bound is unavailable the program retains an independent series or parent bound.

## The complete fallback

    python -B direct.py --id 1 --limit 8
    python -B direct.py --id 178 --saved

The first example deliberately has a small budget and reports open. The second uses the saved global value bounds on unmodified inputs. Never reuse saved upper values for another channel. The direct search restarts on the whole orthant sphere. It discards boxes missing the sphere, evaluates normalized midpoints and bounds the objective through Theorem 2. It increases arithmetic precision with depth. The subroutine explicitly includes unequal positive and negative frequency counts whenever they can contribute. The direct stopping rule uses the conservative DC ratio ((f-1)/(U-1))^2. Concavity of the inverse voltage map, which vanishes at F=1, makes this a lower bound on the achieved power ratio.

A negative limit removes the split budget. In 16 dimensions the time and memory demands can be prohibitive. A finite run gives a gap even when it cannot close it. Arbitrary positive accuracy is an in-principle convergence result. Exact finite recovery and uniqueness do not follow.

## Input provenance

The local WPT-paper checkout was at commit a73ea6aa1df6a79b232503c2dd4c1c01980c66e4. The source directory was revision/physical-regime/results. We joined primary SCP rows initialized at MRT to cases by integer ID. We excluded 373 and 387 because their fixed-power RF ceilings fall below -20 dBm. The hashes below identify the exact local files, including their line endings.

    cases.csv      e45bc77d7b0f2d0a063016ae6b08c42c957f3134f63ffeb12140b910983f412a
    endpoints.csv  9cd1766779a0ac8ee27583fe563808569bcb4d9f5768ac34aff37e7f85e4ba16

The W23 comparison in four.py uses the unscaled raw magnitudes from row 43 of cases.csv at a new ceiling of -17.25 dBm. The four active offsets use the ray (1, 8, 18, 4). The pointwise interval upper bound covers all continuous two-tone splits including both vertices. It does not assert that this ray is a global maximizer.

The LaTeX file is self-contained. To rebuild the six-page paper use Tectonic with its standard package bundle.

    tectonic WPT_MRT_global_check.tex
