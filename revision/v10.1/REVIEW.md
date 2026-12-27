# Reviewer evidence · 27 December 2026

**Historical snapshot before response v11.** See [current evidence](../response-v11/README.md) for the updated coverage and remaining limitations.

[Current paper](paper/1227ver10_1.pdf) · [Reproduction guide](REPRODUCTION.md) · [Solver dictionary](supplement/solver/README.md) · [Live checklist](https://github.com/Dynkalm/WPT-paper/issues/2)

This is a snapshot of the 36 reviewer items and six editor requests. “Covered” means the requested analysis, correction or restriction of scope is present in the draft or supporting records. It carries no implication of reviewer acceptance. “Open” includes partial coverage and reply checks. Keep issue #2 authoritative for later updates. Paths in the table are relative to [the supplement](supplement/) unless indicated.

## Checks that affect how the response should be read

* **R1.2.** The maxima of the absolute log and gradient differences in [72 position comparisons](supplement/position_checks.csv) are 8.88 × 10⁻¹⁶ and 2.22 × 10⁻¹⁵. The maxima of `valueError` and `gradientError` over [2,355 RF evaluations](../physical-regime/results/rf_reference.csv) are 7.19 × 10⁻¹³ and 5.49 × 10⁻¹². Name the grid comparison and denominator alongside each pair.
* **R1.5–6 and R4.5.** [Legacy counts](supplement/solver/legacy_counts.csv) include 974 agreements among 975 PGA screen failures and 3,173 agreements among 3,338 SQP screen failures. Agreement alone can mask poor endpoints. The legacy replay table covers 28 selected cases. The 522 revised transfers answer a different question.
* **R4.4.** In [the legacy certificate table](supplement/solver/legacy_certificates.csv), all 36 row-normalized profiles passed the historical 0.95 test. Zero of 36 stored-magnitude profiles passed it. The new 608 intervals concern a different sufficient condition.
* **R3.1, R3.6 and R3.10.** The seven-path comparison demonstrates failure of the specified restart policy. It cannot prove that every possible global guarantee requires this paper’s upper bound. The degree-196 argument depends on the frequency grid. The manuscript and response have been preserved as received.
* **R4.2 and R3.5.** Geometry, calibration and loaded output cannot be inferred from a magnitude matrix. The archive follows the v10.1 virtual-aperture description. Confirm the laboratory details before treating that description as independently verified.

## Item-level record

| ID | Status | Supporting evidence and remaining action |
|---|---|---|
| <a id="r4-1"></a>R4.1 | Open | II–VI and Tables I–X use the revised RF scale. The 96-link search, 76-case pilot and 384-case benchmark replace the initial pilot-only status. Check remaining voltage and hardware wording in the reply. |
| <a id="r4-2"></a>R4.2 | Open | V-C and Fig. 6 describe a translated transmitter and offline spatial-to-tone mapping. Confirm the setup, separation, geometry, calibration and interpretation of the 489.78× range against lab records. |
| <a id="r1-4"></a>R1.4 | Covered | Appendix D, Table X, solver/failed_runs.csv and legacy_counts.csv separate screen failures, gaps and return flags. Four pilot runs hit iteration caps and two SQP returns were infeasible. |
| <a id="r1-5"></a>R1.5 | Open | Use solver/legacy_counts.csv to report success-conditioned percentages by solver and denominator in the reply. Native termination and the independent screen differ. |
| <a id="r1-6"></a>R1.6 | Open | The legacy transfer file contains 28 selected cases. The revised pilot has 522 transfers. Preserve the selection rule and state the limits of historical coverage and tolerance sensitivity. |
| <a id="r3-8"></a>R3.8 | Covered | Appendix D, pilot_runs.csv, the original endpoint flags and solver/failed_runs.csv document common tests, budgets and all six screen failures. |
| <a id="r4-5"></a>R4.5 | Open | Appendix D and solver/ describe the revised common test. Qualify any proposed cause of historical PGA or SQP failures and reconcile legacy infeasibility separately. |
| <a id="r1-2"></a>R1.2 | Open | Appendix D-B and position_checks.csv support the 72 envelope comparisons. Use the separate 2,355-row RF error maxima below in the response. |
| <a id="r1-3"></a>R1.3 | Covered | Section III-B and Appendix B replace the earlier uniqueness argument with the attainable-score result. The interval test and inputs are in high_drive/. |
| <a id="r2-2"></a>R2.2 | Covered | Sections III–IV distinguish sufficient regions from actual competing solutions. Figs. 3–5 and Table IX supply the channel-specific examples and limitations. |
| <a id="r4-4"></a>R4.4 | Open | Appendices A–B address the new continuous-time results. Include historical extrema and pass counts from solver/legacy_certificates.csv separately in the response. |
| <a id="r1-7"></a>R1.7 | Open | Table IV and solver/pilot_pairs.csv contain 76 SQP pairs. Cite the per-case rows and matched-quality subset explicitly in the response. |
| <a id="r1-11"></a>R1.11 | Covered | V-B and Table IV separate MATLAB per-solve times from C++ cumulative costs. The solver pairs report evaluations and time in each arm. |
| <a id="r2-4"></a>R2.4 | Covered | Table IV includes PGA. The 76 paired comparisons are available for each solver and the paired residual filter is explicit. |
| <a id="r3-9"></a>R3.9 | Covered | V-B reports computational latency for the named implementation. Separate timings.csv from solver/pilot_pairs.csv and from any device latency. |
| <a id="r1-1"></a>R1.1 | Covered | II-B gives the diode objective and fixed-load relation. VI-C discusses a static series-resistance sensitivity test. |
| <a id="r1-9"></a>R1.9 | Covered | Title, V-C, Fig. 6 and conclusion distinguish VNA channel profiles from model-predicted DC. |
| <a id="r2-1"></a>R2.1 | Covered | The revised claims limit the experiment to measured channel magnitudes. VI-C provides model comparisons. A loaded receiver was not measured. |
| <a id="r2-3"></a>R2.3 | Open | VI-C quantifies phase and per-tone caps. Check the response on composite PAPR and back-off under a real feed architecture. |
| <a id="r2-5"></a>R2.5 | Covered | Sections III–IV and Fig. 4 treat sparse competitors and local stability. Appendix D reports strongest and perturbed starts separately. |
| <a id="r2-6"></a>R2.6 | Covered | V-A and V-C separate the simulated multipath ensemble from the indoor VNA profiles and bound the measurement claim. |
| <a id="r3-2"></a>R3.2 | Open | The archived phase and 39-case tests replay. Locate or explicitly label the missing auxiliary trial records. Separate static errors from hardware impairments. |
| <a id="r3-3"></a>R3.3 | Open | Table VIII and hardware/series.csv quantify the static resistance effect. Parasitics and device-specific saturation remain outside the validated scope. |
| <a id="r3-4"></a>R3.4 | Covered | Appendix D and solver/pilot_corrections.csv give physical-scale variation by case and the support rule. The pilot no longer assumes a negligible correction everywhere. |
| <a id="r3-5"></a>R3.5 | Open | No loaded-rectenna DC measurements were found. Keep the validation boundary explicit and verify the wording of the response. |
| <a id="r3-6"></a>R3.6 | Open | The numerical design uses 16 tones. Specify the grid and harmonic conditions before generalizing the finite-degree argument in Proposition 1. |
| <a id="r3-7"></a>R3.7 | Covered | Table X separates eight initialization families. Sparse boundary tests can be stationary without matching the best feasible reference. |
| <a id="r4-3"></a>R4.3 | Open | VI-C and hardware/caps.csv address clipped starts and per-port caps. Verify the architectural limits and avoid implying circuit or PA measurements. |
| <a id="r3-1"></a>R3.1 | Open | Sections I, III and VI distinguish the landscape study, recovery comparisons and certificates. Limit the seven-path implication to the policy actually tested. |
| <a id="r3-10"></a>R3.10 | Open | The example rules out the tested universal policy. Recheck the broader necessity wording in the abstract, VI and conclusion. |
| <a id="r1-8"></a>R1.8 | Open | Appendix D gives current physical-scale corrections. Reconcile the old 500-channel statistic and its generating script separately in the response. |
| <a id="r1-10"></a>R1.10 | Covered | V-C, position_checks.csv and the per-profile workbook provide directional comparisons at two ceilings. The manuscript qualifies the predictive value of dynamic range. |
| <a id="r4-m1"></a>R4.m1 | Covered | Verified in the earlier submission on page 4, Eq. (20). Keep the historical reference distinct from the current numbering. |
| <a id="r4-m2"></a>R4.m2 | Covered | Earlier Table V and text agree on 6.57 × 10⁻⁴. The physical-scale correction analysis uses a different cohort. |
| <a id="r4-m3"></a>R4.m3 | Open | The archived minimum cosine near 0.73 does not establish the start, stationarity or cause of Channel 25. Trace the run or qualify the explanation. |
| <a id="r4-m4"></a>R4.m4 | Open | Perform a final numbering and cross-reference check against the supplied 14-page clean and marked PDFs, including the Table IV reference in Fig. 7. |
| <a id="e1"></a>E1 | Open | Proof files and interval witnesses are available. Resolve R1.2, R3.6 and the historical certificate wording in R4.4. |
| <a id="e2"></a>E2 | Open | Reconcile conditioning, selection and historical causes in R1.5–6 and R4.5. Treat current solver results separately. |
| <a id="e3"></a>E3 | Open | The cost tables and paired data are archived. Confirm the reply cites the matched subsets and avoids a universal speed claim. |
| <a id="e4"></a>E4 | Open | Verify the hardware description, record any unavailable metadata and state exactly which supplemental sensitivity runs can be replayed. |
| <a id="e5"></a>E5 | Open | Review the scope of necessity and generalization statements. The new empirical recovery procedure has a documented counterexample. |
| <a id="e6"></a>E6 | Open | Check each response against the clean PDF, marked PDF and evidence tables before submission. No editorial sign-off is implied by the archive. |
