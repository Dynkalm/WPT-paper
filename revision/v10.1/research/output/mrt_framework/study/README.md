# When does MRT initialization recover the global optimum?

Read WPT_distributed_basins.pdf first. Pages 3 and 4 give the main counterexample and its physical mechanism. Pages 5 and 6 give the positive theorem and its coverage. Pages 7 and 8 explain when a pair restart can help. The TeX file is standalone and embeds the plot coordinates. To compile it run `tectonic WPT_distributed_basins.tex`.

## What changed

The old high-drive threshold leaves the physical range uncovered. The new theorem uses an attainable floor and an upper bound on the change of the gradient. On each passing link, exact normalized-gradient iteration from MRT reaches the unique global maximizer. Other local maxima below the floor may exist. In the upper-level sample uniform enters this same region after at most one step. Raw transmission, exact limiting convergence and the score of a finite solver output are different claims.

Outside that certificate, cases A through D exhibit competing distributed local maxima. The proof compares limits and leaves the global winner open. Case E also rules out using the strongest tone as the compulsory anchor for all restart pairs. A six-pair heuristic matched every observed reference in this selected bank. We do not have an all-links guarantee, including for the full 120-pair policy.

## Quick check

In a writable copy of this folder, use Python 3.10 or later with NumPy and assertions enabled. No dependencies on the earlier folders, original workbook, MATLAB or GitHub are needed. To check the saved evidence without rerunning the experiments use

    python -B check_results.py
    python -B uniqueness/summarize.py

The first command checks the proof ledgers and tables for consistency and verifies the simple two-tone DC ceiling. The second counts eligible inputs using exact rational squares. To reproduce the proofs from scratch use the following sections. Scripts replace the corresponding results in the working copy.

## Global convergence tests

The file uniqueness/THEORY.md explains the intervals, multiplier and curvature test. From the package root on Windows with GCC use

    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -static uniqueness/unique.cpp -o uniqueness/unique.exe
    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -static -DLIMIT=20 uniqueness/unique.cpp -o uniqueness/long.exe
    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -static -DLIMIT=20 -DBOTH uniqueness/unique.cpp -o uniqueness/both.exe
    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -static -DLIMIT=20 -DENTRY uniqueness/unique.cpp -o uniqueness/entry.exe
    python -B uniqueness/run.py
    python -B uniqueness/run.py extended
    python -B uniqueness/run.py both
    python -B uniqueness/run.py entry
    python -B uniqueness/summarize.py

On Linux omit -static and the .exe suffix. These proofs need strict IEEE arithmetic. Keep the compiler flags and assertions. The initial 12-round results live in uniqueness.csv. The 20-round results in long.csv are the basis of the paper. Entry.csv (lowercase filename) checks the exact steps from uniform. Both.csv covers the separate test with a lower score threshold. The latter proves a larger superlevel region on fewer links. A nonpass does not establish any failure.

The frozen 458 inputs in uniqueness/cases.csv give rational squared coefficients. The 74 old rows use archived decimal gains and powers from the earlier global check. That archive has 14 fixed-power inputs. It differs from the full original 76-case solver pilot. The other 384 rows are the nominal archived decimal coefficients on 48 simulated shapes H01 through H48. Each has 5 or 12 Gaussian complex path weights with exponential delay decay and a span of 80, 240 or 720 ns. The original generation seed was 20261217. Repeated power levels on one channel are paired observations. Test the supplied numbers for exact reproducibility.

## Counterexample proofs

    python -B certify.py
    python -B reverse.py
    python -B permute.py
    python -B edge_proof.py
    python -B realize.py
    python -B anchor_proof.py

Each exact trajectory uses verify.py, documented in CHECKER.md. These checks can take several minutes. All offsets start at zero. A pair means equal amplitudes on two tones followed by a 0.001 amplitude floor everywhere and normalization. Neither tone is locked after initialization.

| File | What it establishes |
| --- | --- |
| basins.json | A uses a two-path profile, B the main three-path profile, C a nearby gain ratio. DC intervals, effective count and top-two bounds follow from terminal balls. |
| reverse.json | Holding the physical link B fixed and multiplying power by 1.1025 reverses which start wins. |
| permuted.json | Exchanging gains 10 and 11 in B makes the terminal balls intersect. A point in their intersection converges to the same fixed point under both contraction arguments. |
| edge_distinct.json | D has a unique largest gain. Both strict local maxima have every coordinate positive. |
| edge_distinct_taps.csv | One numerical spectral factor for D at 100 mW, with first-tone phases absorbed. The construction verifies positivity of the trigonometric interpolant before factoring. |
| anchor.json | E checks MRT, the strongest singleton, all 15 pairs anchored at offset zero, and a better dense restart on (1,3). |

Integer ledgers store directions, F and y at scale 10^44, and Lipschitz bounds at 10^10. Percent loss floors and DC bounds with suffix 1e8 use scale 10^8. The C2 and effective count bounds in basins.json use 10^6. Do not import these integers as spreadsheet floating-point numbers.

## Finite numerical comparisons

Only the search library uses fast arithmetic. In PowerShell set `$env:OPENBLAS_NUM_THREADS='1'`. Build and run from the package root.

    g++ -std=c++17 -O3 -ffast-math -march=native -static -shared engine.cpp -o engine.dll
    python -B upper.py
    python -B sensitivity.py
    python -B search.py
    python -B compare.py
    python -B audit.py
    python -B faces.py
    python -B check_results.py

On Linux replace -static with -fPIC and name the library engine.so. The numerical bank may differ slightly by compiler and machine, particularly for sparse seeds that excite tiny harmonics. No trajectory proof uses this library. The exact pruning calculation in faces.py uses integer arithmetic on a feasible ray derived from the numerical audit.

- upper.csv gives the finite MRT and uniform comparison on 174 upper cases. sensitivity.csv gives the signed difference plotted on page 4. The last row is the separate permutation.
- inputs.csv stores the 100 ordered coefficient vectors. The selected group comprises the 86 earlier misses above 1e-5 percent in the 9,696-point ten-path simulation bank. The previous best score is retained. The controls include A12, W23, W22, A03, W16, W17, W36, W13 and the prior seven-path case. A through E are targeted constructions. This selection is strongly biased toward difficult channels.
- outcomes.csv contains one row per seed. Vectors u1 to u16 and b1 to b16 have one-based column suffixes. Offsets i and j are zero-based. Dense means a perturbed equal pair. Sparse means exactly equal entries with all other entries initially zero, with an absolute-harmonic gcd mask. Random means 16 absolute Gaussian vectors and 16 fifth-power versions per case using independent draws. Seeds are 66001 plus the zero-based row number. Six cases also try all perturbed equal triples.
- best.csv records a refined observed winner. policies.csv stores losses as percentages of the best available feasible reference. For guard and every pair policy the MRT and strongest-tone candidates are retained. Gain ranking uses decreasing product and then increasing lexicographic offsets for ties. The score ranking uses the balanced one-step expression on page 8. Both rankings are exploratory.
- audit.csv replays each retained gain-six policy winner from its original seed on a 256-point envelope, checks a 2,048-point envelope and an independent shifted 400,000-point RF grid. The residual is the tangent gradient norm divided by the radial multiplier. The full bank uses a 128-point envelope, step tolerance 1e-9 and cap 8000. Capped outputs remain feasible. The best reference includes all these scores, each refined winner and the selected inputs' earlier comparison.
- faces.csv uses scale 10^32. Its pruning counts apply only to exact sparse starts. They give no authority to skip a dense restart.

These files are a local research supplement. Earlier manuscripts and research reports are unchanged. The DC model and frequency assignment remain assumptions pending lab calibration. All channel realizations are illustrative.
