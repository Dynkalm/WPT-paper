# Reading the regime tests

Start with one row of [cases.csv](../results/cases.csv). Its effective gains already include the link scale. Multiplying the row by the transmit amplitude and the diode coefficient gives b. Every test below asks a different question about that same b. R4.1 concerns physical scale. R4.4 concerns what the submitted theorem actually certifies.

| Question | Read | Interpretation |
|---|---|---|
| Does the **sampled** high-objective theorem apply? | [run_theory.m](run_theory.m), [theory.csv](../results/theory.csv), [historical.csv](../results/historical.csv) | Check drivePass, phiPass and curvaturePass together. When the correction lower bound is nonpositive, chi is undefined. Never count that as zero. |
| Does lowering the cap help? | thetaInc, minPhiInc, chiInc, passInc | Use the better of exact-grid MRT and single-tone values. The candidate itself establishes attainment. Curvature and positivity must still hold. |
| Can one escape the strongest tone? | [single_tone_checks.m](single_tone_checks.m), margin, local, [probes.csv](../results/probes.csv) | Positive margin means strict local maximum. Negative margin gives a feasible direction of increase. Values within the numerical guard are unresolved. |
| Where does the sign change? | [run_transitions.m](run_transitions.m), [transitions.csv](../results/transitions.csv) | For fixed channel ratios, compare the RF **ceiling** with criticalDbm. A tie has no positive crossing. An extrapolated crossing can lie far outside the credible model. |
| Is this vertex globally unique? | closedRatio, intervalRatio, closedPass, intervalPass | Sufficient upper bounds on the remainder divided by the loss. Require a unique strongest and a ratio below 1 with margin. A failed test has no converse. |

## Derivation in working terms

Let i be a strongest index and x its exponent. The single-tone exponential weight contains only harmonics of that carrier. Unused tones have zero tilted mean. Products couple only reflections j+k=2i. The constrained Hessian on unused amplitudes equals a nonnegative moment matrix minus x I1(x)/I0(x) times the identity. The absolute value of a top eigenvector stays feasible and preserves the maximum Rayleigh quotient. Probe along a sphere arc, using the exact second-order coefficient and independent RF samples.

For a unique leader divide the margin by x squared. Write f=I1(x)/(x I0(x)). Each unpaired squared gain ratio a requires f>a/2. Each reflected pair a,c requires f>(a+c−2ac)/(2(1−ac)) by the 2-by-2 determinant. The maximum of these shape constants is fixed. Positive Bessel series express f as an average of 1/(2m+2) with weights proportional to (x/2)^(2m)/(m!)². Increasing x shifts weight to larger m, so f decreases strictly. The one crossing is a local stability threshold. Check the full matrix again at each root.

For global sufficiency, fix the leading amplitude t, leave a residual budget 1−t² and bound the residual exponential after its linear term integrates to zero. The closed test uses worst-case curvature and minimum loss over all t. The interval test repeats with monotone endpoints on 256 cells. The inequalities cover whole cells. Floating-point evaluations use a 1e−10 guard and are not outward-rounded enclosures. See the technical report for the proof and the direct checks in [validation](../validation/).

## Reproduce a counterexample

Filter id 92 in theory.csv, controlled W13 at −15 dBm. Its margin is positive and Lmrt exceeds Ltone. The first number proves local stability within the model, the second refutes global optimality of this vertex. Compare the three starts in [witness.csv](../results/witness.csv). The position was found after screening, so it is outside the prespecified pilot. Do not infer prevalence from this example.

Run from the parent MATLAB folder in an empty destination.

~~~matlab
cfg = physical_config;
addpath('theory')
cases = physical_cases(cfg);
run_theory(cases,'scratchTheory')
witness(cases,'scratchTheory');
~~~

Changing the tone grid requires rederiving harmonic orthogonality, the reflected pairs, the Taylor bound and the direct RF reference. Changing phase alignment also changes the tangent test. Retain the historical regression checks rather than tuning them to new physical outcomes.
