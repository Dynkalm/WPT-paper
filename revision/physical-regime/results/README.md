# How to read the saved evidence

Use a CSV reader that preserves NaN and negative infinity. Do not sum row counts across these tables. Most tables describe the same links from different perspectives. All channel and tone indices start at one.

| File | One row describes | Why it exists |
|---|---|---|
| [cases.csv](cases.csv) | One of 498 link designs, keyed by id | Records source and effective channel, frozen scaling and units. The pilot flag selects 76 cases. |
| [theory.csv](theory.csv) | One diagnostic row per id | Each gate of Eq. (32), incumbent threshold, local curvature, both global tests and timing. See the [theory guide](../theory/). |
| [transitions.csv](transitions.csv) | One of 59 shapes | RF ceiling for loss of local stability, root residuals and independent series check. A tied leader has no positive crossing. |
| [historical.csv](historical.csv) | One of 1,164 cohort and row combinations | Reproduces old RF-grid decisions. Includes several tests of the same underlying shapes. |
| [probes.csv](probes.csv) | One id and perturbation step | Top unused-tone direction d1…d16, predicted and observed change in log objective. |
| [endpoints.csv](endpoints.csv) | One (id, run) in the pilot | 1,824 primary and 522 replay returns. Parent is the representative run on the same id. Zero parent means primary. |
| [witness.csv](witness.csv) | One follow-up on id 92 | Nine W13 solves following the diagnostic screen, excluded from pilot denominators. |
| [rf_reference.csv](rf_reference.csv) | One (id, run) from either return file | All 2,355 comparisons with the direct RF calculation, including shifted and refined grids. |
| [independent.json](independent.json) | One complete audit | Python, NumPy and input SHA-256 after LF normalization, check totals, and maximum errors. |
| [case_summary.csv](case_summary.csv) | One best stationary pilot case return | Join (id, run) to endpoints. Includes loss of raw MRT and strongest-tone waveforms and unfiltered primary class counts. |
| [pairs.csv](pairs.csv) | One solver and one alternative to MRT | Paired medians in seconds, objective and gradient calls and iterations, limited to cases where both starts match. |

## A first analysis

Filter cases by shape W29 and mode controlled, then join to case_summary by id. At −20 dBm the winning direction has one active tone and cosine about 0.440. At 0 dBm it has 16 and cosine about 0.9999. Join the −20 dBm id back to endpoints. Compare the actual MRT start, its final vector and the strongest-tone return. The start label records the input to the algorithm. The recorded metrics describe the output.

## Units and column groups

* **Design.** A means an archived adversarial row. W means a workbook position. The other three names are constructed controls. Controlled level is the maximum attainable RF power in dBm. Fixed level is transmit power in mW. PT and pmax_W are watts. Raw magnitudes raw1…raw16 times scale give h1…h16. S is the maximum possible exponent.
* **Waveform.** x1…x16 and u1…u16 are normalized initial and returned amplitudes. Multiply by the square root of PT to recover physical amplitude. rf_W and rf_dBm report actual average input. peak_V and exponent use the aligned sum. over1V includes equality. The two signed infeasible SQP returns have no physical peak interpretation. dc_V and dc_W are ideal model predictions.
* **Quality.** L is the natural log objective. bestL includes feasible stationary returns, raw MRT and the single-tone baseline. gap equals bestL minus L, including for failed rows. lossF is 1 minus exp(−gap). Neither is a DC loss. cosMRT and cosTone describe direction. concentration is the largest squared component divided by the squared norm. A zero vector has −Inf dBm and undefined direction.
* **Support.** Active tones have positive amplitude at least one millionth of the largest. phiCV uses population standard deviation divided by the magnitude of the active mean with an epsilon floor. phiRange and phiRatio are the active range and max/min ratio, the latter only above a 1e−12 floor. phiCos uses the full gradient and activeMass the norm of the MRT vector on the active set. A singleton has trivial zero spread. Empty support has undefined correction statistics.
* **Status.** feas, pg and kkt are independently recomputed. stationary requires feasibility and normalized PG. matched additionally requires the common log gap cutoff. flag and stop record native termination. nf and ng count calls to the objective and analytical gradient inside the solver. seconds includes setup and excludes endpoint checks. Never treat a positive native flag as a quality certificate.
* **Classes.** class, tight and loose use pooled first representatives per id at the nominal, one-tenth and tenfold distance and relative log thresholds. Label zero denotes infeasibility. Cluster numbers are local to an id. A restart of a stationary inferior point may return to it immediately.

## Exceptions worth reproducing

In case_summary, MRTdc_W uses the exact same DC inversion on the reference MRT objective. MRTlossDC is one minus this value divided by the case winner's DC power. Multiply by 100 for the table percentages. Check the case winner before using these quantities as a baseline.

The zero waveform occurs at id 116 run 15 and its three replays. Infeasible SQP cases are id 175 run 15 and id 236 run 18. Four capped SCP/PGA returns occur at id 361. At the 0 dBm ceiling only the flat control (id 352) reaches 1 V among the primary and replay outputs. Filter before aggregating. Full study conclusions require a wider cohort and separate evidence for the calibrated link.
