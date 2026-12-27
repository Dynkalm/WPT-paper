# When does initialization change the harvested power?

Research brief for the TCOM revision · 21 December 2026

## The question to keep in the introduction

For a given channel and power budget, can one inexpensive local solve recover the globally best phase-aligned multisine waveform, or come within a stated DC loss? When do different starts merely change the time to that answer, and when do they select different solutions? If the choice matters, how can the transmitter detect or bound the loss and recover a better waveform?

This connects the original global optimization goal to the question on page 2 of the submitted paper. MRT is the channel-informed reference. Uniform is the simplest comparator. Both test the same hypothesis about the optimization problem.

## The paper in four moves

1. **Start with the cost of uncertainty.** A local solver can satisfy its stationarity test while wasting harvested power. A transmitter needs to know whether paying for more searches is worthwhile.
2. **Explain the original observation.** Ordinary starts clustered, adversarial searches exposed exceptions, and selected alternatives failed to persist across solvers. The channel-dependent KKT corrections explained alignment at high drive. The original theorem excluded competing stationary points above a threshold. It left accessibility from other starts to the experiments.
3. **Show what physical power changes.** The old threshold is unreachable in the continuous physical range. A new attainable threshold can still exclude every other stationary candidate above it. On other links even two distributed strict local maxima can differ appreciably in modeled DC. Power and frequency placement help explain why.
4. **Return to the transmitter.** When a start enters the certified region, the exact normalized-gradient iteration converges to the unique global solution. Outside the certificate, compare feasible rivals and bound the gap to global. Report a remaining gap explicitly. Use matched-quality timing to assess the cost of each decision.

## The most revealing comparison in the existing data

Case B is a constructed three-path link with a maximum attainable average input of −15.303 dBm. It has two verified attracting multitone maxima. Both beat every final waveform restricted to one or two tones. The following counts come from the saved numerical runs under the same update, on the same link.

| Starting family | Lower endpoint, 52.40902 nW | Higher endpoint, 53.05648 nW |
| --- | ---: | ---: |
| MRT and uniform | 2 | 0 |
| Ordinary random directions | 16 | 0 |
| Concentrated random directions | 8 | 8 |
| Equal pairs with a small positive floor on all tones | 36 | 84 |

The first two rows alone reproduce the appearance of a single dominant solution. Every one of those runs misses at least 1.2203% of globally attainable modeled DC. Even if the higher endpoint were itself suboptimal, that lower bound on the loss would still hold. The higher endpoint's absolute global status is open.

The counts depend on the chosen starting families. The original distinction between a sparse start and a sparse final solution matters here. The concentrated random starts have positive amplitudes on all tones, and a restart near a pair can end with four substantial tones. The family counts cannot be pooled into a deployment probability.

**Reconstruction.** I reapplied the submitted Eq. (44) to [the saved directions](mrt_framework/study/outcomes.csv) for case B, using the MRT endpoint and the dense (0,5) endpoint as representatives. Normalized direction distance was 0.40171 and relative log-objective separation was 0.004870, exceeding the original cutoffs 0.01 and 0.0001. The log objective was recovered from the nominal DC equation. In [the start definitions](mrt_framework/study/search.py), random indices 0–15 use absolute Gaussian draws and 16–31 use independent draws raised to the fifth power. The table is a retrospective classification. It adds no new optimization runs.

## The complementary positive result

The [continuous-time theorem](mrt_framework/study/uniqueness/THEORY.md) concerns every stationary candidate above a verified score floor. The theorem's uniqueness conclusion is a property of the objective. The convergence argument concerns a specified iteration. The [entry checks](mrt_framework/study/uniqueness/entry.csv) cover 48 simulated shapes and ten pilot shapes at each of −5, −3 and 0 dBm. Both MRT and uniform enter the certified region within one update on all 174 inputs. This result explains when the two starts can differ only in convergence cost. It gives no universal power cutoff or guarantee for arbitrary starting points.

## What belongs in the next revision

| Question | Evidence to emphasize |
| --- | --- |
| Can the best solution be certified? | The attainable threshold theorem and the global DC loss bound. Distinguish the exact limit from a finite output. |
| Can a solver actually encounter a costly alternative? | Matched ordinary and adversarial starts, verified local maxima, the power reversal and the gain permutation. |
| Is the alternative robust across algorithms? | Repeat the submission's transfer test on the physical competitors with SCP-QCLP, PGA and SQP. Separate nonstationary returns and assess nearby starting points as well as exact representatives. |
| What should the transmitter do? | Compare one solve, additional starts and global verification by DC recovered, residual, evaluations and time. |

The priority is to establish **when the choice of basin changes the engineering decision** on physically scaled links. The pair rankings and support-counting arguments belong in supporting material unless they change that decision. No tested restart list yet guarantees universal global recovery. The measured-channel claims still depend on the measurement mapping and calibration. All reported DC values are model predictions.

## Reading order

Start with the submitted TCOM manuscript, pp. 2, 6–8 and 11, then the [original research review](../WPT-paper/revision/research-review.md), the [synthesis](pdf/WPT_global_optimality_and_MRT.pdf) and the [new physical-regime results](mrt_framework/study/WPT_distributed_basins.pdf), pp. 3–6. Treat the later results as updates to the earlier evidence counts.
