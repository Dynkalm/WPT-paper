# Independent review of the landscape arguments

## Scope and conclusion

This review covers the aligned 16-tone continuous RF model in Reports 6 and 7 and the related statements of the initialization synthesis. The gains are positive, stored in frequency order, and the only resource constraint is total transmit power. A statement about one computed waveform, a unique global maximum, an attractive solution and a whole basin of attraction can have four different answers.

The strongest conclusion for the engineering story is the separation between the power at which an incumbent is surpassed and the power at which a local move can detect that change. There is also a separate, constructive upper-region result. A high enough score can exclude any second stationary point of comparable score. Together these results explain how local optimization can work so consistently on some links, yet leave power uncollected on others.

## What was checked

All original sources were left in place. Replays ran on an isolated copy of the phase-map supplement with assertions enabled. They used the existing nominal inputs. This is a recheck of computations and a mathematical review of their logic. Only the cross-check in crosscheck.py is a new, separate implementation. Full formal verification or a claim about experimental hardware would go beyond these checks.

| Claim | Review | What a coauthor may conclude |
|---|---|---|
| Old high-score region | Jensen's inequality applied with weights proportional to the nonnegative received amplitudes gives F ≤ I₀(sum of amplitudes) ≤ I₀(S). Convexity of log I₀ and log I₀(0)=0 make log I₀(S)/S increasing. | For the specified ceiling up through 0 dBm, the threshold 0.95S exceeds what the continuous model can reach. The finite-sample theorem retains its own assumptions. |
| Weak-drive global certificate | Recomputed onset.py over all 498 cases. Checked the lag grouping in the variance bound, rank-one eigenvalue tests, rounding direction and the RF tail proportional to the quadratic power deficit. | The closed bound certifies 11 operating points, the stronger test 38. Coverage includes 18 of 59 at −20 dBm and 13 of 36 at fixed 5 mW for the stronger test. An inconclusive result gives no classification. |
| Departure of the strongest tone | Rechecked the power series argument. For each competitor the normalized advantage over the unique leader has increasing secant slopes in the balanced terms. All remaining constant Fourier terms have nonnegative coefficients beginning at degree 197. The logarithmic slope of the normalization is at most 2+x on 0<x≤12. | Once beaten, the strongest tone stays beaten in this range. This ordering is special to the comparison against the strongest tone. It supplies no count or ordering of distributed maxima. |
| Local stability and frequency order | Checked the reflected-pair blocks in the constrained Hessian. The scalar threshold in a reflected pair with squared ratios p and q is (p+q−2pq)/(1−pq). The controlling block is the first reached as 2 I₁(x)/(x I₀(x)) decreases. | A positive feasible tangent curvature rules out a local peak. At equality a higher-order check is needed. Reordering the same gains can change the result. |
| Resonance | Replayed resonance.py and direct RF checks. The cubic test detects Triplet. Positive fourth variations identify H45, W36 and W19. W19's interval falls below −20 dBm. There are 59 inconclusive signs, four tied leaders and one local threshold above x=12. | For W13 a 14-tone challenger still wins while the leader is stable. A nonpositive fourth variation fails to rule out a jump. These tests concern local variation of the full model, distinct from truncating in drive. |
| Three strong tones within a 16-tone channel | Regenerated the fold, 93 continuation cells, exchange, exclusion and trajectory checks. For x≤2 the weak group can be eliminated because its gain penalty dominates the exponential reward at fixed group directions. Multiples of six form the strong group. | The fold precedes global exchange, which precedes local instability. There are exactly two global maxima at the exchange. This supplies an example and a mechanism, with no assertion that all local maxima are enumerated. |
| Common global solution | Reviewed the tilted cosine monotonicity, the spectral test, and the convergence argument. The two-copy covariance identity gives nonnegative derivatives of every tilted cosine moment. A box contains the eligible stationary points and their chords. A positive weight vector bounding the row norm below the multiplier rules out two eligible solutions. Convexity then gives vanishing steps and a unique accumulation point. | This proof permits lower-scoring stationary points. It certifies trajectories whose scores reach the floor. Only an independent value bound decides a prescribed loss for a finite returned waveform. |

## A reproducible example of why local search can miss the change

The strongest frequency has offset 1, the runners at 7 and 13 have relative gains √(3/4), and the other 13 amplitudes equal 0.08. The dimensionless strength x refers to transmitting on the strongest tone.

| Event | Full exponential RF ceiling | Fourth-order approximation |
|---|---:|---:|
| Local maximum and saddle appear | −17.306614 dBm | −16.121480 dBm |
| Global tie | −17.227299 dBm | −16.032489 dBm |
| Leader loses local stability | −16.582996 dBm | −15.303044 dBm |

The exact tie moves 13.02378% of transmit power off the strongest tone. The former solution remains locally stable for another 0.644303 dB. The fourth-order model gets the order right and puts the tie about 1.195 dB too high. The true optimal DC varies continuously at the switch.

At x=1.595, both ordinary distributed starts end at a strict local maximum, falling at least 0.05452665% below the strongest tone. At x=1.700, starting near the strongest tone loses at least 1.14337244% to the distributed optimum. All six trajectories were re-enclosed. Global comparison uses 84 excluded boxes and four small residual patches at the tie, and 53 exclusions and two patches at the second drive. Strict curvature controls the remaining patches. The continuum between these examples was not surveyed for all possible maxima.

## Independent cross-checks against the continuous model

The supplied crosscheck.py differentiates the original RF integrand and uses a half-step-shifted 65,536-sample grid. It does not import any of the proof routines. The largest absolute entrywise discrepancy between the scaled tangent matrix and its analytic block form was below 1.77×10⁻¹⁴ across all 63 finite local thresholds. The largest absolute leading eigenvalue at the threshold was below 2.76×10⁻¹². Every one changed sign as predicted at 0.9999 and 1.0001 times the bracket midpoint. The four tied profiles and one threshold above the study range were outside this comparison.

At the fold the challenger still scores about 0.000397876 below the leader in F units. At exchange the direct difference had magnitude 4.45×10⁻¹⁶ or less. The largest tangent curvature of F divided by its value was about −0.03190 at the competing maximum. The direct quadrature confirms the event values numerically. The interval argument supplies the global conclusion.

An independent matrix eigensolve on all 60 unique-leader inputs to the closed weak-drive test agreed with the conservative ten-decimal endpoints to within 9.85×10⁻¹¹. The separate rational-series check gives I₀(46.59)/exp(0.95×46.59) below 0.603, with log I₀(46.59)/46.59 about 0.93911.

## Power intervals and operating assumptions

A positive certified DC loss for one local optimum does not specify how frequently a solver reaches it. The statements below refer to stability of the strongest tone and comparison with at least one feasible alternative. The intervals are sufficient subintervals. Their endpoints are approximate RF ceilings, rounded inward below to preserve inclusion.

| Profile | Example interval in dBm where the leader is locally stable but already inferior |
|---|---|
| W13 | −16.01 through −14.80 |
| W36 | −14.57 through −14.28 |
| H45 | −19.08 through −19.00 |
| Triplet | −17.22 through −16.59 |
| E | −8.84 through −8.43 |

W13 and W36 represent provisional workbook shapes. H45 is simulated. Triplet and E are constructed controls. For Triplet, the lower endpoint above uses the exact tie calculation. The inexpensive finite-rival test printed by crosscheck.py yields a narrower interval.

For the high-score test, the continuous-power argument uses the received-drive variable x, a different attainable floor at each power, and an outward enclosure on each entire interval. The common-power endpoint for a group is rounded upward from its least favorable member. The three groups are 48 simulated profiles from −6 dBm, 14 archived profiles from −5 dBm and six constructed profiles from −3 dBm, all through 0 dBm. All 68 stay below 1 V for every allocation through −3 dBm. At 0 dBm that uniform restriction holds on 58 profiles. No data from outside these 68 profiles support any universal cutoff.

The strict C++ replay used both full degree-196 builds with binary64, disabled fast math and disabled contraction of floating operations. The 599 MRT-only interval cells passed, largest ratio 0.99930205. The 608 common-start cells passed the archived coverage, interval and endpoint checks. See high.txt for the separately regenerated degree-196 results.

## Repeating the review

The archive’s phase_map directory should be copied to a private writable working folder because several scripts regenerate their own tables. Use Python 3.10+ with NumPy and assertions enabled. Run the following from that working folder, putting crosscheck.py one directory above it.

    cd onset
    python -B onset.py
    cd ../fold
    python -B quartic.py
    cd ../dynamics
    python -B starts.py
    cd ..
    python -B rf_events.py
    python -B connect.py
    python -B exchange_bound.py
    python -B winner.py
    python -B channel_map.py --table
    python -B resonance.py
    python -B check_results.py
    python -B ../crosscheck.py .
    cd peak
    g++ -std=c++17 -static -O2 -ffp-contract=off -fno-fast-math -DFULL band.cpp -o full.exe
    g++ -std=c++17 -static -O2 -ffp-contract=off -fno-fast-math -DFULL -DUNIFORM band.cpp -o full_uniform.exe
    python -B audit.py --full

The compiler commands above are for Windows. The interval code assumes strict IEEE arithmetic, round to nearest, correct square roots and gradual underflow. The large programs exercise prior proof logic on nominal inputs. The independent direct numerical checks complement those replays. Neither establishes calibration, circuit behavior, a universal landscape diagram, or a fixed number of attractive solutions.
