# Why these results are in the appendices

*Editorial note for the coauthors of The Optimization Landscape of Rectenna-Aware Multisine Wireless Power Transfer*

The central question is whether a transmitter can rely on conventional optimization to maximize harvested DC, why the answer changes across operating conditions, and what to do when a result is inadequate. I used one test for the main text. **Would removing the result change what the reader believes about the best waveform, the reliability of finding it, or the power that could still be recovered?** If yes, the result and its limits belong in the main argument.

That test led me to bring several results forward from the earlier briefing. A proof may be indispensable to the paper even when the reader can understand its engineering consequences before reading it. The distinction matters especially for A and B. Those contain central theory. C and D also contain narrower claims that would change the apparent scope of the paper if given equal prominence.

## The argument that the main text must sustain

1. **What is being maximized?** Figures 1 and 2 show that average RF power, aligned peak voltage and harvested DC can rank the same allocations differently. A12 establishes the cost of confusing them.
2. **Can the answer be known before solving?** Section III gives a sufficient finite-power condition for the strongest tone. The first quadratic term alone leaves open a tiny but profitable reallocation.
3. **Why might a converged optimizer miss a better waveform?** Section IV separates the appearance of a competitor, a change of global winner and the loss of local stability. It also shows how frequency order changes the answer. The strongest tone is only one of the possible competitors.
4. **Why might one search suffice?** Section V explains what became inaccessible in the submitted theorem and how a feasible score recovers a conditional uniqueness argument. It states the result for the exact update and the particular starts covered.
5. **How much is at stake?** Sections VI–VIII separate sampled shortfalls, provable failures and upper bounds on remaining DC loss. For an engineer, a tolerable second maximum may be immaterial. An undetected loss at just one power can matter if the transmitter operates there.

## A. Uniqueness above a feasible score and bounds on the optimum

**Central research result, with the proof on page 10.** The earlier briefing placed most of the common-limit argument in the appendix. I moved the stationary correction factors, the Bessel obstruction, the update, the actual curvature inequality, the entry requirement and the 68-profile coverage into Section V. Omitting any of those would leave the reader unable to tell when the original thesis survives.

The appendix establishes why the comparison works. It derives the sign of a covariance, bounds the Hessian on the chord between candidate solutions and explains how an interval of powers can be enclosed. Those steps verify the premises of the same decision. Making the reader work through them before seeing the coverage would interrupt the comparison between the old and new guarantees.

I kept the meaning and limitations of global subdivision in Section VII. Its technical completeness argument goes here because a transmitter can use the DC stopping inequality with any valid upper bound. The subdivision procedure is one way to obtain such a bound. Its computational cost prevents us from claiming general real-time recovery.

## B. Single-tone optimality, local escape and global exchange

**Central research result, with the derivations on page 11.** The finite-drive guarantee, the one-way loss of first place by a unique strongest tone within the stated drive range, the reflected-pair stability test and the three Triplet events all appear in Sections III–IV. The gap of 0.644 dB is the reason a transmitter tracking yesterday's optimum can make the wrong choice today.

The lag matrices, the RF remainder proportional to the displaced energy, the Hessian blocks and the interval reduction establish those claims. They do not supply four additional operating rules. I placed them together so a skeptical reader can check the entire chain, particularly the step from an asymptotic expansion to a strict result for all competing waveforms.

The 13.02% jump is a change in **transmit power allocation**. At the global tie the DC difference is zero. Keeping that distinction in the main text prevents a serious misreading of the result.

## C. Counting competing solutions

**One central counterexample and some more specialized mathematics, on page 12.** The existence of three attracting solutions belongs in Section IV. It rules out a universal picture with only the strongest tone and a single useful distributed solution. We also keep the example with two fully supported maxima because counting active frequencies alone cannot identify the winner.

The precise channel construction, 18- versus 22-stationary-point examples and restricted two-maximum family stay in the appendix for three reasons.

- Stationary points include saddles and constrained minima. Their number does not specify how many competitive maxima exist.
- A basin is defined by an iteration. Even knowing the maxima does not tell us how often a deployed solver reaches each one.
- The count provides no bound on DC left uncollected. Two distributed maxima in Table VI are separated by roughly 0.015%, whereas a locally stable tone on W13 sacrifices at least 22.57%. The example with more attractors need not present the greater engineering risk.

The limiting argument also has a narrower verification status. Its signs and constants were checked, while the full asymptotic continuation was not independently reproved. The finite three-attractor result has a separate certificate. Table VII records the checked Triplet endpoints behind the comparison in Section IV. It does not establish a count of every stationary branch.

## D. What pair comparisons establish

**Mechanism in the main text, detailed comparisons on page 12.** The equal-spacing interaction in (9), the W23 example, the two distributed maxima on B and the seven-path failure are essential. They explain why a two-tone starting waveform can reveal a superior multitone solution and why even a fully converged leading-pair restart is insufficient in general.

The split formula and the greatest-common-divisor support rule describe how one particular search explores the feasible set. Knowing which frequencies it can activate does not rank the final solutions. For that reason the arithmetic count of 82 pairs out of 120 and the additional pair-selection strategies belong with the search details.

The six verified failures deserve preservation. A12, W23 and the seven-path example already establish the distinct mechanisms used in the main text. The remaining rows supply further checks on their scope. A perfect match on 100 deliberately selected inputs cannot establish a universal algorithm or a probability of success on new links. Making the ranking of restarts a headline would shift the paper toward an algorithm benchmark.

## E. Numerical protocol and pilot

**Scope in the main text, diagnostics on page 13.** Sections III and VI retain the pilot design, the 198 inferior stationary returns, the agreement of 912 ordinary trials and the failure of coarse power sampling. These observations change how the apparent success of conventional optimization should be interpreted.

The complete per-start table, residual tolerances, zero-output exceptions and class counts let the reader check whether those observations depend on a stopping rule. A numerical endpoint class depends on the clustering tolerance. It cannot be used as a count of physical maxima. Reporting every solver row in the main narrative would give implementation behavior the same status as a property of the objective.

## F. Verification and limits of the evidence

**The qualifications travel with the claims. The audit trail is on page 13.** The original change of voltage scale, conditional nature of the old theorem, lack of measured DC, open global gaps and limits of the simulated population are all stated in the main text. A reader who stops at the conclusion should know each of them.

The historical feasibility failures, filtered transfers, repeated-grid counts, RF integration errors and interval replay totals belong together because they describe how the evidence was obtained. They matter for evaluating the earlier study and reproducing the reconstruction. They do not establish additional operating regimes. In particular, an old solver flag cannot be used as a new observation about the number of maxima.

## What I would keep if the paper had to be shorter

Keep the physical comparison, the single-tone bound, the local versus global switch, a distributed counterexample, the attainable-score theorem, the fine-grid comparison and the global DC inequality. Preserve proof access for A and B. Reduce the exact counts in C and strategy rankings in D first, then move the detailed replay records to a reproducibility supplement. Keep all qualifications that affect the interpretation of an engineering claim beside that claim.

The manuscript is intended for coauthor review. It reuses the earlier research and verification. It does not add a new population, a hardware experiment or an independent reproof of every earlier asymptotic result.
