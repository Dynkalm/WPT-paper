# WPT research pipeline and TCOM revision priorities

**TCOM-TPS-26-3198** · [Live reviewer checklist](https://github.com/Dynkalm/WPT-paper/issues/2) · [Experiment map](../docs/experiments.md) · [Revision workspace](README.md)

The paper asks whether an initializer must choose among several competitive solutions or can shorten the path to a common high-performing allocation. The submitted evidence is strongest for **conditional uniqueness on the sampled, phase-aligned model**. Extending the engineering claim depends on two findings from the archive. Row normalization changes which channels satisfy the theorem, and several solvers return MRT-like vectors without meeting the stationarity target.

This review records the evidence available on 13 December 2026. Update completion status in [issue #2](https://github.com/Dynkalm/WPT-paper/issues/2). Use the comment IDs there to connect a fix to the corresponding response.

## Order of work

| Rank | Priority | What to resolve | Main comments |
| --- | --- | --- | --- |
| 1 | P0 | [Identify the RF operating regime](#rf-scale-and-theorem-1) and establish what the VNA measured. | R4.1–2, R1.9, R2.1 |
| 2 | P0 | [Reconcile solver failures](#endpoint-quality) and [all candidate classes](#which-classes-were-replayed) before defending practical dominance. | E2, R1.4–6, R3.8, R4.5 |
| 3 | P0 | Publish all three certificate margins, test the boundary of Eq. (32) and [check grid dependence](#grid-resolution). | E1, R1.2–3, R2.2, R4.4 |
| 4 | P1 | Benchmark MRT against simple starts at matched accuracy. | E3, R1.7, R1.11, R2.4, R3.8–9 |
| 5 | P1 | Test DC output, phase errors, amplifier limits and channel diversity. Arrange circuit or lab access early. | E4, R2.1, R2.3, R2.5–6, R3.2–6, R4.3 |
| 6 | P1 | State the contribution relative to existing MRT and SCP work and limit claims to the model tested. | E5, R3.1, R3.10 |
| 7 | P2 | Report directional deviations and position-level results. Reconcile notation, figures and typography with the submitted PDF. | E6, R1.8, R1.10, R4 minor |

## How the paper evolved

[Moghadam, Zeng and Zhang](https://arxiv.org/abs/1703.04006) already studied frequency-domain maximum-ratio transmission (MRT) and sequential convex programming (SCP) under a nonlinear diode model. The present work fixes the transmit phases to cancel the channel phases and optimizes 16 nonnegative amplitudes under a sum-power constraint. This reduces the research question to the geometry of the amplitude problem and how different solvers traverse it.

| Evidence | Design | Inference and limit |
| --- | --- | --- |
| [Multistart pilot](../baseline/step1_multistart_solver_armijomodified.m) · Fig. 3 | 36 synthetic channels × 20 random starts. The plot mixes corrected PGA at Q = 10,000 with archived SCP-QCLP and SQP at Q = 100,000. | Directions concentrate around the per-channel mean. Of 720 PGA returns, 481 pass stationarity, 186 fail line search and 53 reach the limit. |
| [Adversarial starts](../baseline/step2_adversarial_basin_search.m) · Table III | 20 channels × 167 starts per solver, nine families, Q = 2,000. | Tests accessibility from deliberately hostile starts. The mix does not estimate how often a deployed initializer visits a class. |
| [Cross-solver replays](../baseline/step3_crosssolver_test.m) · Table IV | Restart other solvers from selected SQP candidates. | After the projected Armijo correction, both transfer solvers match the reference for the 28 retained classes. This supersedes an earlier interpretation involving 14 persistent alternatives. |
| [Correction factors](../baseline/phi%20correction%20analysis.m) · Table V | Separate 500-channel maximin Latin hypercube script, seed 1, 20 design iterations, gains 0.001–1, power budget 10, Q = 100,000. | The KKT direction is proportional to the channel times a tone-dependent correction. Small correction spread explains MRT proximity in this cohort. Verify the original table against the exact draw and report angles beyond six-decimal cosine precision. |
| Warm starts · Table VI | 20 paired synthetic channels. Mean iterations fall from 2.1 to 1.0 for SCP-QCLP and 46.5 to 1.9 for SQP. | These are within-solver termination counts. The archived perturbation timing study samples around a reference solution and cannot establish the paired speedup. |
| [VNA channels](../baseline/antenna_basin_analysis.m) · Table VII | 36 receiver positions × 23 starts, Q = 1,000. Each row is divided by its maximum. | The study tests optimization on measured channel shapes. Its receiver chain contains no rectifying diode or DC load. |

[Version 1](../baseline/WPT_hyunmin_dev%20ver1.pdf) emphasized a directional bound and a multiple-peak approximation. [Version 2](../baseline/WPT_hyunmin_dev%20ver2.pdf) introduced Theorem 1 on p. 5. [Version 3](../baseline/WPT_hyunmin_dev%20ver3.pdf) promoted conditional uniqueness to the abstract. The submitted title foregrounds the theorem, and the body retains the all-channel claim at $\vartheta=0.95$. The [version 2 source archive](../baseline/WPT_hyunmin_dev%20ver2.zip) contains the numerical revision notes. Git history records the archive import, so this sequence comes from the drafts and their notes.

## RF scale and Theorem 1

In the ideal model, Eq. (7) maps the exponential objective monotonically to DC voltage for a fixed load and negligible ripple. The log transform preserves maximizers. For active tones the KKT relation gives $2\lambda s_n=\alpha h_n\phi_n$. Positivity on active tones follows for positive gain, positive multiplier and positive amplitude. Theorem 1 separately bounds the corrections throughout a high-objective region and uses curvature in power variables to establish uniqueness.

With positive gains, a common alignment sample, and the three sufficient conditions in Eq. (32), the sampled problem has one full-power global maximizer with all tones active. No other KKT point has $L\geq\vartheta S$. Lower stationary points and convergence from arbitrary starts remain open questions.

### Certificate check

I evaluated Eqs. (23)–(32) on the archived channel matrices with $P_T=1$, $\vartheta=0.95$ and $\alpha=\sqrt{2\cdot50}/(1.05\cdot0.02586)$. Each channel must satisfy $S=\alpha\sqrt{P_T}\lVert h\rVert_2\geq20\log Q$, strictly positive correction lower bounds on every tone, and $\chi<1$. The table reports extrema across each cohort.

| Inputs | Q | Range of S | Smallest correction lower bound | Largest χ | Pass all |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Adversarial channels](../baseline/adversarial_endpoints_corrected.mat) | 2,000 | 296.2–557.3 | 0.99816 | 0.01764 | 20/20 |
| [Measured, normalized](../baseline/expt_basin_results_corrected.mat) | 1,000 | 655.4–1,031.6 | 0.99995 | 0.000274 | 36/36 |
| [Same rows, as stored](../baseline/H_fulldata_expt.xlsx) | 1,000 | 28.3–50.0 | 0.10738 | 2.4382 | 0/36 |

The 36 synthetic pilot cases and the separate 500-channel correction study still need their own certificate records. For an inconclusive certificate, the number of optima remains undetermined.

### Why scaling matters

The [measured script](../baseline/antenna_basin_analysis.m#L101-L111) preserves the MRT direction and dynamic range but rescales the exponent. Its saved matrix exactly matches the row-normalized workbook. If the stored values are linear transmission magnitudes they span −77.86 to −23.36 dB. Applying the two scales to the **same 2,484 saved allocations** changes the model’s median peak input voltage from 1.19 V as stored to 24.84 V normalized. Absolute calibration, reference planes and port mapping require lab records.

At Q = 1,000 the first condition requires $S\geq138.16$. The model’s aligned MRT peak is $S\eta V_T$, so this condition alone requires at least **3.75 V**. At the sub-1 V peak requested by R4, this particular certificate is inconclusive. A repeat study should report both received power and peak voltage for each waveform.

At high drive, the aligned peak favors maximizing the channel–amplitude inner product, which favors MRT. At weak drive, the leading nonconstant term for distinct orthogonal tones over the common period is proportional to $\sum_n h_n^2s_n^2$. With a unique strongest gain, that term favors a single tone. These limits motivate sweeping power on fixed channel shapes. The transition and the existence of competing local optima require separate tests.

### Grid resolution

I held the MRT allocation fixed and compared the archived periodic grids with Q = 800,000. The median increase in log objective on the coarser grid was 1.780 for the 20 adversarial channels and 3.148 for the 36 normalized measured channels. Median relative gradient differences were 0.260% and 0.122%, respectively. Q = 400,000 and 800,000 agreed within $10^{-10}$ in log objective on these inputs.

This is a fixed-vector numerical check. Repeat optimization under grid refinement before inferring endpoint or class stability. The [archived grid ablation](../baseline/Other%20ablations/Q%20variation%20ablation/README.md) studies separate examples.

## Endpoint quality

The adversarial study uses a fixed projected-gradient (PG) mapping step of 0.001 and a norm threshold of $10^{-6}$. The next table separates membership in the MRT-associated class from this independent first-order check. Native solver flags have different meanings.

| Solver | MRT class / all returns | PG pass / all returns | MRT class / PG passes |
| --- | ---: | ---: | ---: |
| SCP-QCLP | 2,926/3,340 (87.6%) | 3,216/3,340 | 2,926/3,216 (91.0%) |
| PGA | 3,036/3,340 (90.9%) | 2,365/3,340 | 2,062/2,365 (87.2%) |
| SQP | 3,175/3,340 (95.1%) | 2/3,340 | 2/2 (too few to infer a rate) |

- **SCP-QCLP.** The update normalizes the gradient and sets the return flag to 1 unconditionally. Of the saved vectors, 110 have a component below $-10^{-8}$, with minimum −0.5903. All 110 fall outside the MRT class and fail the PG test. [Update and exit flag](../baseline/step2_adversarial_basin_search.m#L554-L595)
- **PGA.** Of 975 unsuccessful runs, 974 still match the MRT class. There are 757 line-search failures and 218 iteration limits. [Raw records](../baseline/adversarial_raw_runs_multisolver_corrected.csv)
- **SQP.** The flags give 2,352 quadratic-subproblem failures, 972 iteration limits, 16 small-step exits and zero internal KKT-target exits. [SQP flags](../baseline/step2_adversarial_basin_search.m#L734-L825)

### Which classes were replayed

Section III describes unfiltered enumeration and transfer of every nonsparse alternative. After Eq. (44) clustering, [Step 2](../baseline/step2_adversarial_basin_search.m#L227-L265) skips classes whose best log objective is within 1% of the solver’s channel best. This test precedes sparse-family classification. It affects the class counts and replay pool, while the MRT percentages use all returns.

| Nonsparse non-MRT SQP classes | Classes | Runs | Channels | PG passes |
| --- | ---: | ---: | ---: | ---: |
| Gap ≤ 1%, omitted | 58 | 58 | 20 | 0 |
| Gap > 1%, retained | 28 | 35 | 17 | 0 |

I grouped the [raw runs](../baseline/adversarial_raw_runs_multisolver_corrected.csv) by solver, channel and basin ID, used the [channel best](../baseline/adversarial_solver_channel_summary_corrected.csv) and applied the six Step 2 sparse labels. All 58 omitted representatives are feasible and have $L/S$ between 0.971 and 0.986, inside the certified region. Their PG norms range from 3.0 to 40.6. They provide no first-order evidence of a second high-performing optimum. Reassess all 86 classes to support the completeness claim.

All [28 replay IDs](../baseline/sqp_basin_crosssolver_test_corrected.csv) match distinct retained classes. Both transfer solvers match the MRT reference in all 28 cases. The [saved replay vectors](../baseline/crosssolver_endpoints_corrected.mat) give 28/28 PG passes for SCP-QCLP and 19/28 for PGA. Five PGA runs hit the iteration cap and four failed line search. Before a fresh replay, reconcile the legacy CSV names expected by [Step 3](../baseline/step3_crosssolver_test.m#L55-L64) with the corrected exports.

### Measured positions

Across 828 returns per solver, SCP-QCLP, PGA and SQP passed the 0.99 cosine cutoff in 828, 828 and 826 cases. The corresponding PG pass counts were 828, 773 and 34. Two SQP misses at positions 19 and 29 account for 86.6% of the total SQP cosine deficit $\sum(1-\cos)$. Their dynamic ranges were 101.7× and 49.2×. Position 7 had the largest range, 489.8×, and a mean SQP cosine of 0.999998. Dynamic range alone does not explain these misses. [Measured results](../baseline/expt_basin_results_corrected.mat)

## What the revision should establish

- **Speed.** Pair MRT, uniform, strongest-tone and random starts on identical channels. Measure time and evaluations to the same feasibility and stationarity targets, retaining failures. Include PGA or restrict the claim to the solvers benchmarked.
- **Hardware.** Resolve whether the VNA columns index ports, frequencies or a virtual array. Match clipping, per-amplifier limits and back-off to the physical feed. Compare waveform rankings using a loaded rectenna or a nonideal circuit. R2 allows an explicitly narrower scope. R3 requests measured DC output.
- **Novelty.** Explain when the theorem is useful, where it is silent and how the observed landscape changes with power. The [archived angle bound](../baseline/Other%20ablations/proposition1_replacement.tex) can quantify directional error given positive bounded corrections on the relevant active set.
- **Presentation.** In the actual submission, Eq. (20) uses exp in both sums, Eq. (36) contains the expected outer product, and Table V agrees with its prose at 6.57 × 10⁻⁴. The [plot data](../baseline/step1_5_Plot%20for%20endpoint%20concentration.m) confirm the channel-25 minimum cosine of 0.72933. Its cause remains unresolved.

## Sources and limits

The submission of record is *Optimization Landscape in Rectenna-Aware Multisine WPT: Conditional Uniqueness and Measured-Channel Verification* (12 pages, SHA-256 `24b2cb7ba5c8cecc28cbd0d52f2602804f0c5891c42ea3baec20ad14e8ff0e98`). Page references use that PDF. The decision letter supplies E1–E6 and R1–R3. R4 comes from the separate three-page reviewer report.

The calculations use the [imported baseline](https://github.com/Dynkalm/WPT-paper/commit/cc8203ae73dcf3268e40cb80ff0ec99d6f1f9e2f) and [input hashes](../provenance/archive-manifest.tsv). The independent checks used Python 3.12.16, NumPy 2.3.5 and openpyxl 3.1.5. They evaluate the stored vectors and fixed MRT on 16 tones from 910.625 to 920 MHz, spaced by 625 kHz, with aligned phases, uniform periodic sampling and log-sum-exp evaluation. The results are an archive audit. Optimizer reruns, calibration and DC validation remain separate work.
