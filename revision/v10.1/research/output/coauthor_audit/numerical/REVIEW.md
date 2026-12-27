# Numerical evidence for the landscape, Reports 4–6

## What was checked

The checks separate three questions. Which power did a saved waveform deliver under the stated model? Does rerunning the local search recover that power? Which statements survive a rigorous limit calculation? Each answer has a different scope.

**Result.** The central numerical claims survived independent reconstruction. Losses are percentages of modeled DC, measured against a feasible reference. Their values give lower bounds on any loss against the unknown global optimum. An empirical shortfall below 1% alone does not certify an operating point.

## 1. A controlled reconstruction of the fine power sweep

I regenerated the 96 ten-path frequency responses from their original seeds and checked every magnitude against the stored input. The ceiling and ordering were held fixed across waveforms. The maximum attainable aligned peak across all 9,696 points was 0.31905 V.

The new implementation in `sweep_check.cpp` uses shifted angular nodes, a reverse-order Bessel series for the update, a separate Bessel-function derivative for the pair split and bisection for the DC load. It shares the research model with the archived solver. It uses no archived optimization library. I ran 9,696 cases with six alternatives per case. The worst difference from the stored DC powers was below 4 × 10⁻⁹ percent. Sparse eight-step trajectories retain the original harmonic support restriction. The positive-floor restart includes all 16 coordinates.

| Power increment | Points | Above 1% | Affected links | Worst shortfall |
| --- | ---: | ---: | ---: | ---: |
| 5 dB | 288 | 0 | 0 | 0.59264% |
| 1 dB | 1,056 | 6 | 6 | 2.15391% |
| 0.5 dB | 2,016 | 12 | 12 | 5.64195% |
| 0.2 dB | 4,896 | 19 | 14 | 5.12357% |
| 0.1 dB | 9,696 | 39 | 22 | 5.64195% |

Both ordinary starts missed the same 39 points. Five runs from each start reached the 60,000-step cap. Their largest observed shortfall was less than 1.55 × 10⁻⁸ percent. They did not cause the material misses. The largest final normalized step was 3.39 × 10⁻⁸ for these two starts. For the perturbed pair it was 1.41 × 10⁻⁷, with six cap hits. A deliberately short follow-up can end with a step of 0.276. Its power is usable even though it need not be near stationarity.

**What the reference contains.** The original comparison takes the best of five policy candidates and 130 additional searches. Some of those searches explore similar supports. I held the archived challenger bank fixed and compared the new outputs to this bank alone as a separate check. Both comparisons yielded 39 single-solve misses and a worst shortfall of 5.64195%. Both yielded zero misses above 1% and a worst gap of 0.35194% for the cumulative short policy. I did not rerun the 1,260,480 supplementary searches. The recorded cap count was 3,011. This comparison does not establish globality.

## 2. What kind of alternative changes the outcome?

| Link and ceiling | MRT-started | Strongest | Best leading split | Eight updates | Reference |
| --- | ---: | ---: | ---: | ---: | ---: |
| 50 at −11.5 dBm | 145.688 | 154.400 | 154.400 | 153.537 | 154.400 |
| 69 at −15.7 dBm | 21.697 | 21.257 | 22.383 | 22.383 | 22.383 |
| 87 at −15.9 dBm | 19.805 | 19.344 | 19.457 | 20.124 | 20.135 |
| 28 at −10.6 dBm | 348.077 | 235.255 | 348.094 | 348.094 | 349.324 |

All entries are nW. Each column shows the individual candidate. On link 50 the optimized split reduces to a single tone, so the eight-step trajectory starts from the equal pair. It is essential to retain the best preceding candidate.

Of the 39 material misses, retaining the strongest tone brought 31 within 1% of the best observed DC. The leading pair split resolved six more, then eight updates on the full problem resolved the final two. The maximum observed gaps at these stages were 3.06697%, 1.63517% and 0.35194%. The full additional solve brought the maximum below 10⁻⁸ percent. These counts describe how much power each alternative recovered. They cannot count the number or support of the global maximizers.

## 3. Direct RF recalculation and stationarity

The independent evaluator in `rf_checks.py` synthesizes the real passband signal on a half-sample-shifted grid with harmonics 1457 through 1472. It evaluates the exponential sample by sample and takes the Fourier coefficients for the gradient. The comparison uses the actual archived amplitude vectors. No optimization is done during this check.

| Set | Number | RF samples each | Maximum absolute relative DC discrepancy in percent |
| --- | ---: | ---: | ---: |
| Report 6 challenge returns | 30,860 | 16,384 | 8.54 × 10⁻¹⁰ |
| Report 4 fresh returns | 384 | 131,072 | 2.78 × 10⁻¹³ |
| Report 4 named endpoints | 48 | 65,536 | 2.27 × 10⁻¹² |

The values above are rounded up. All 30,860 challenge waveforms were feasible to roundoff. Of the 279 capped runs, 27 still had a normalized-gradient step above 10⁻⁶. Every uncapped step was below 1.01 × 10⁻⁹. Treat the bank as feasible score comparisons. Counting every terminal point as a distinct local maximum would be a mistake.

Independent RF scores reproduced all 100-case policy counts at a 10⁻⁵ percent matching tolerance. Keeping MRT and the leader matched 54. Adding the leading pair matched 98. The 15 pairs containing the strongest tone matched 99. Six pairs ranked by one-step score matched 99. Six pairs ranked by gain product matched 100, as did all 120 pairs with and without a positive floor. The 100 inputs were selected for difficulty, and the six-pair selection was exploratory. This is neither a new population sample nor a general guarantee.

## 4. Replayed integer enclosures

I reran the integer trajectory checks from the archived proof sources in separate working copies, with assertions enabled. The computational results below match the original records exactly. This checks reproducibility of the original arithmetic and assumes the accompanying analytical error bounds.

| Report 4 link | MRT loss floor | Floor after retaining the strongest tone |
| --- | ---: | ---: |
| A12 | 2.25904% | 2.25904% |
| W23 | 0.33659% | 0.33659% |
| W22 | 0.51870% | 0.51870% |
| A03 | 0.10957% | 0.10957% |
| W16 | 0.56200% | 0.07671% |
| W17 | 2.26052% | 0.05465% |

The twelve terminal records matched. An independent 85-digit decimal inversion and single-tone series reproduced the displayed floors. These failures concern the exact normalized-gradient update at the specified nominal inputs. The witnesses suffice to prove a miss without establishing which allocation is globally best.

The three Report 6 distributed examples A, B and C reproduced loss floors of 0.08151029%, 1.22032069% and 0.23977385%. Increasing drive on B to 2.1 reversed the ordering with a floor of 2.22880495% for the pair-started solution. The permutation check put both starts in intersecting contraction balls at 47.78201705 nW. Case D retained every tone in both distinct solutions with a 0.35489684% gap floor. Case E reproduced the 0.63742201% lower bound against MRT, the leader and all 15 leading-tone pairs.

## Reproduction

Use Python 3.10+ with NumPy and a C++17 compiler. In a copy of this directory compile `g++ -std=c++17 -O3 -march=native -fopenmp sweep_check.cpp -o sweep_check`. Use the .exe suffix on Windows. Set OPENBLAS_NUM_THREADS to 1 for the RF check. Run `python -B replay.py`, `python -B rf_checks.py` and `python -B confirm.py`. An optional first argument specifies the original output directory containing mrt_recovery, mrt_counter and mrt_framework. The default is two directories above this file.

The proof replays require the original supporting data. The order for regenerating the integer output files within this working copy is proof.py, certify.py, reverse.py, permute.py, edge_proof.py, and anchor_proof.py, each run with Python and assertions enabled. The saved comparisons and command outputs are included for checking the numbers. The helper programs do not replace the analytical arguments in the research reports.
