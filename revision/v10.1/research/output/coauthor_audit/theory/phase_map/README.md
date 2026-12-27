# When does initialization change the harvested power?

This folder is a local research supplement for the 16-tone SISO waveform problem. It asks when one local solve is enough to recover the global optimum, what goes wrong in the transition range and which conclusions follow from a channel vector. It leaves the submitted manuscript and earlier studies intact.

## Where to start

1. Read **WPT_phase_map.pdf**, especially pages 1, 3, 5, 6 and 11. The standalone **WPT_phase_map.tex** contains the figures as editable TikZ. It needs no external graphics.
2. Open **WPT_explorer.html** in a browser. It works offline. Select **Before the tie** and **After the tie**, then H45, W13 and Dominant. Read the three rows separately. The leader can be stable but inferior. The two ordinary starts can agree while both miss. Sometimes both find the sparse solution.
3. Use **channel_map.csv** for guaranteed intervals and **resonance.csv** for the spacing test and additional witnesses. **order_check.csv** is a controlled comparison with one swap of the H45 gains. These tables use exact rational endpoints alongside approximate displays.
4. To check a claim, follow the index below. All numerical tables needed to understand the new work are included. The distribution ZIP contains no compiled executables.

## The change in the argument

The submitted work inferred a practically dominant solution from extensive agreement between starts, plus a uniqueness test in a high-score region. At physical input levels the old continuous-time score floor can be unreachable. This study instead asks which *attainable* score guarantees uniqueness and which starts provably reach it. It also separates birth of a new maximum, exchange of global optimality and loss of local stability. The three events can all differ on one channel.

| Question | What is established here | Evidence |
|---|---|---|
| When is the strongest tone enough? | A closed sufficient threshold for positive shapes with a unique leader, sharp to first order for one nearly tied runner, plus a tighter series test | onset/README.md and onset/thresholds.csv |
| Can the leader regain the optimum? | Once strictly beaten it stays inferior as drive rises through the study band. A loss before local instability implies a finite jump. | Paper p. 11 and JUMP.md |
| Does frequency order matter? | Equal frequency sums create a cubic or a fourth-order correction at the local threshold. Positive signs force an earlier global switch. | JUMP.md, resonance.py, resonance.csv and order_check.csv |
| Can we classify all maxima? | Yes for the stated progression family under the fourth-order objective. This classification has a restricted-start recovery result at squared ratio 3/4. | fold/README.md, fold/INITIALIZATION.md and fold/intervals.json |
| Is the switch a truncation artifact? | The full RF exponential has a fold, a connected branch and a two-way global tie on Triplet. The local threshold comes later. | PROOF.md, rf_events.json, continuation.json, exclusion.json |
| Can a common answer be wrong? | Yes. At drive 1.595 both MRT and uniform reach an inferior strict maximum. At 1.700 they reach the unique global maximum and a near-tone start misses. | dynamics/CHECKER.md, dynamics/starts.csv, dynamics/starts.json and winner.json |
| When is one standard search justified? | Continuous joint intervals for 68 fixed shapes under the specified iteration. The analytic eventual threshold is far more conservative. | peak/README.md, peak/THEORY.md and peak/uniform_cells.csv |

The study establishes no universal number of basins or universal list of restarts. A proof about MRT initialization assumes the normalized-gradient iteration is carried to its limit. Transmitting the unoptimized MRT waveform and terminating an iterative solve early are separate questions. In unresolved cases keep the best feasible value and compare it to a valid upper bound before making a global claim.

## Use the same physical units

The tones are in increasing frequency order, with offsets 0 to 15 and RF harmonics 1457 through 1472 at 625 kHz spacing. Use matched input, 50 ohms and diode voltage scale 0.027153 V. Write b=xr where r is the gain vector divided by its maximum, x is the largest diode coefficient and R is the Euclidean norm of r. Then S=xR. The RF ceiling in mW is 10(0.027153 x)². Actual RF power equals the ceiling multiplied by the sum of r_j² u_j². The peak over all feasible allocations is 0.027153 S volts. The dBm labels are RF ceilings, including on links where no optimum attains the ceiling.

The upper-range proof and hardware screen are independent. At −3 dBm all 68 shapes pass both. At 0 dBm ten fail the requirement that every waveform stay below 1 V. The shape labels W refer to provisional workbook rows. Neither the absolute power calibration nor the frequency assignment has been verified at the lab. All numbers are predictions under the stated fixed model.

## Read the channel tables

- **peak/shapes.csv** is the input for the 68-profile study. It stores exact squared gain ratios in frequency order for 14 archived, 48 simulated and 6 constructed shapes. The optional peak/prepare.py documents their extraction from the earlier project directories. It is unnecessary for replay.
- **onset/gains.csv** is a separate archive used to compare the two low-drive bounds. Its 498 tests reuse 59 shapes at six controlled ceilings and the 36 workbook shapes at four transmit powers. Do not add those tests to the 68-profile count.
- **x_closed** and **x_series** prove unique strongest-tone optimality at and below the listed positive drive. Blank entries for tied leaders mean the test does not apply. Values of 12 in the series test indicate a search cap.
- **x_stable** and **x_unstable** bracket local escape. A lower bound of 12 with no upper bound certifies stability through the study. The threshold uses every gain, including reflected partners.
- **x_rival** gives one drive with a strictly superior feasible waveform, which by the monotonic comparison remains superior at larger drives up to 12. The interval through x_stable is dangerous for a start close to the leader. The width is a lower bound. Blank means that this limited set of candidates was inconclusive.
- **x_joint** is the beginning of the verified continuous band through x=12 for both full MRT and uniform starts. The first successful cell boundary is a sufficient endpoint only. **x_1V** is a separate strict upper limit for keeping all allocations below 1 V. **S_high_conservative** is an approximate evaluation of the eventual analytic threshold in coherent units and should never be used as a hardware setting.
- The explorer combines the series bound, feasible rivals from both tables, local instability and the joint band. It uses the tighter proved global exchange for Triplet. The figure on p. 5 highlights only the overlap between proven inferiority and local stability in orange. The explorer labels the entire proven inferior region and shows stability on its own row.
- An exact decision should use the rational x columns. Conversions to dBm and plotted boundaries are rounded. Keep fractions as text when importing into a spreadsheet.

### How a rival is checked

channel_map.py selects the k largest gains, with ties in index order. Multiply the strongest amplitude by w, keep the other selected gains as amplitudes and normalize. Try k from 2 through 16 and weights 1, 2, 3, 5 and 8, using only 1 for k=2. For precision M=10¹⁵, the received coefficients before normalization are bounded below by floor(M r_j²), with the leader replaced by wM. An upper bound on M times the squared transmit norm is the sum of ceil(M r_j²) over that subset plus (w²−1)M. Denote this bound by m. At order n the squared norm of the n-fold linear convolution of the integer coefficients divided by (M m)ⁿ is a lower bound on the moment. Use balanced terms through n=26, all omitted contributions nonnegative, and compare with an upper bound on the single-tone Bessel value through n=98 plus twice the next term. The bisection only proposes a successful drive. A failed comparison never excludes a different rival. JUMP.md gives the separate spacing-directed check.

### Previous evidence carried forward

The earlier report *WPT_distributed_basins* and its study folder are the source for example B on p. 6. **prior_B.csv** is the relevant extract from that study's outcomes.csv. The two ordinary deterministic starts and the restart counts are included. For random rows the index i is the draw number. Draws 0–15 use absolute normal coordinates, and draws 16–31 raise those coordinates to the fifth power before normalization. Dense starts use a perturbed pair. The sample counts describe that bank only. The previous proof for the two distributed maxima belongs to that earlier study. The new Triplet proof and 68-shape interval results are independently reproducible here.

## Reproduction

Use a writable copy, Python 3.10 or newer and NumPy. Keep assertions enabled. No network, workbook or earlier solver is needed. A quick consistency check takes the included results as inputs and independently cross-checks the new resonance coefficients by direct RF quadrature.

    python -B check_results.py
    python -B channel_map.py Triplet
    python -B channel_map.py W13

To supply a new shape replace the following sample with 16 strictly positive gain amplitudes in frequency order. This defaults to the low and middle tests. To compute a new upper band, first build the uniform executable using peak/README.md, then append --compute-high. The resulting custom cell ledger is written to peak/custom_cells.csv on a successful run.

    python -B channel_map.py --gains 1 0.8 0.6 0.5 0.4 0.3 0.2 0.1 0.15 0.2 0.33 0.4 0.55 0.3 0.45 0.2

For full replay use the following sequence from the supplement root. Regeneration overwrites the corresponding tables. The trajectory enclosure may take several minutes. The strict C++ builds in peak/README.md are required for a fresh proof over the high-drive cells. The upper tables in this package have also been replayed with the full degree-196 evaluator.

    cd onset
    python -B onset.py
    cd ../fold
    python -B quartic.py
    cd ../dynamics
    python -B starts.py
    cd ../peak
    python -B audit.py
    # Follow the build and full replay instructions in this folder's README.md
    cd ..
    python -B branches.py
    python -B rf_events.py
    python -B connect.py
    python -B exchange_bound.py
    python -B winner.py
    python -B channel_map.py --table
    python -B resonance.py
    python -B check_results.py
    python -B explore.py

The curve in rf_curve.csv is a numerical illustration using a balanced approximation. The RF event and exclusion proofs enclose the omitted terms independently. The explorer is regenerated from explore.template and the saved tables. The paper embeds fixed plot coordinates for portability. For changed inputs, update those coordinates and displayed numbers before compiling. Use **tectonic WPT_phase_map.tex** with the relevant LaTeX resources installed. The paper was built using Tectonic with cached resources.

An assertion failure, missing bracket or unfinished certificate leaves a claim unverified. Several checks deliberately use different arithmetic and tolerances. A numerical match on its own never replaces the interval steps.
