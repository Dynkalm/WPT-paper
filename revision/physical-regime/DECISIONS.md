# Why the pilot was designed this way

The reference is the actual TCOM submission, SHA-256 24b2cb7ba5c8cecc28cbd0d52f2602804f0c5891c42ea3baec20ad14e8ff0e98. The [research review](../research-review.md) explains how it differs from version 3. The baseline import is cc8203ae73dcf3268e40cb80ff0ec99d6f1f9e2f. This work branches from merge 2dd5b8558b8c74635b8b1299e27bc8fb83b956b8. The original workbook and archived solver files remain unchanged.

| Decision | Why it matters | What could change it |
|---|---|---|
| Preserve the [original audit](../physical-parameter-audit.md) before simulation | Applying the same archived allocations to normalized and as-stored rows isolates the scale effect. It does not predict reoptimized performance. | Calibrated linear gains and transmit reference planes would replace the conditional workbook convention. |
| Use a fixed RF ceiling per channel with a 1 W bookkeeping budget | Equal budgets in the optimizer isolate channel shape while keeping the input law fixed as the waveform changes. Per-iterate normalization would change the optimization problem. | A physical link study instead fixes transmit power and uses unscaled rows. Both designs are supplied. |
| Use A01, A08, A17 and W07, W19, W29, W33 | Take ranks 1, 10 and 20 of the top-two ratio, plus minimum and maximum workbook dynamic range and the two archived SQP outliers. The lower median is an explicit convention. | The full study uses the populations. This pilot cannot estimate population prevalence. |
| Include flat, near and dominant controls | Test a tie, a 0.995 runner-up with a 0.35 background, and a 0.05 background. They stress support changes and conservative certificates. | Report controls separately whenever making claims about archived channels. |
| Use a carrier-averaged evaluator and independent RF checks | The sampled grid in Theorem 1 has a different role from envelope quadrature. Direct carrier grids test scaling, sampling and derivatives. | If the harmonic or exponent bounds fail, use a refined direct reference before reusing the accelerator. |
| Replace the archived custom SQP with fmincon and fix the nonnegativity update | The audit found 110 infeasible archived returns. Common feasibility, PG and quality checks expose failures even if a solver reports success. | A custom SQP comparison requires a separate implementation label and identical inputs. |
| Keep exact and perturbed single-tone starts | First-order stationarity can persist even in a direction with positive second derivative. This directly affects claims of one dominant basin. | New starts must preserve pairing by case and solver. |
| Screen for a strict nonglobal maximum after the diagnostic scan | W13 was selected because its strongest vertex was locally stable but lost to a known feasible point. Nine extra solves test the mechanism separately. | Validate on a prespecified cohort before estimating frequency. |
| Keep R4.1 open | The pilot is evidence for the paper redesign. It supplies neither calibration nor a full campaign nor experimental DC measurements. | Update [Issue #2](https://github.com/Dynkalm/WPT-paper/issues/2) with linked results, manuscript locations and remaining caveats. |

## What the initial aggregation failure revealed

The first complete solver pass could not combine per-case tables. SQP had returned two infeasible signed vectors with no positive support and a zero waveform. An empty active set makes the correction range undefined. The code now uses NaN for empty-support statistics, saves per-case checkpoints and preserves raw output. The complete published run started again from the same deterministic design. No failed vector was clipped into a success.

The independent verifier initially assumed every direction had positive norm and every component was nonnegative. The zero run requires −Inf dBm and undefined cosines. The two signed failures require the maximum of the squared amplitudes when checking concentration. The verifier now checks these exceptional values explicitly. The direct RF pass includes all failures. The physical interpretation of a signed failure's aligned sum remains invalid.

## Laboratory handoff

Ask for the original complex trace exports, port definitions, instrument calibration and de-embedding files, sweep frequencies, units and any amplitude conversions. Match each column to its antenna, frequency and switch state. Record inactive-port terminations, cables, geometry, spacing and distances. Document the transmit power plane, matching network, load, phase alignment method and drift. Compare computed RF and peak values with measured input power and voltage, then compare the model DC prediction with a rectifier or circuit sweep. Treat the 1 V split as a reporting convention. The diode model alone cannot establish a hardware limit.

When changing a method, append the reason, relevant issue IDs, exact settings, affected CSVs and the result that would reverse the decision. Preserve earlier outputs under a commit or a new run directory.
