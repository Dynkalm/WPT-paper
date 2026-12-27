# Numerical revision — 4 October 2026

- IEEE journal class/front matter aligned with the supplied IEEE PDF; the uploaded source had retained the Elsevier class.
- Projected Armijo, fixed-step stationarity, and separate endpoint/termination reporting documented.
- Adversarial PGA MRT rate updated to 90.9% and sparse class count to 284.
- All 28 SQP transfers now agree under both SCP-QCLP and PGA; old 14-case persistence/absorption explanation removed.
- Measured endpoint rates updated to SCP/PGA 828/828 and SQP 826/828; common projected-gradient checks reported separately.
- Figure 3 updated using archived SCP/SQP values and corrected PGA cosine precision; sample counts are disclosed in the caption.
- Figure 7 regenerated from the corrected measured-channel MAT file; undefined PGA rank correlation is not interpreted.
- Historical PGA iteration rows removed pending a corrected paired warm-start rerun. Retained historical rows describe solver termination, not matched-accuracy convergence.
- Clustering description changed from raw exponential values to the log-objective comparison actually implemented; measured cosine threshold disclosed.
- Numerical channel upper bound corrected to 0.5; the power budget corrected to 1 and the implemented tone grid specified. Measured per-row normalization and its change to the absolute received-power scale disclosed.
- SQP description and algorithm table use the log-objective actually implemented.
- The numerical revision left the theoretical approximation and correction-factor statistics for the theory assessment documented below.

Compile with: latexmk -pdf -interaction=nonstopmode main.tex
IEEEtran.cls is the unmodified official class, distributed under its embedded LPPL notice; source: https://ctan.org/pkg/ieeetran.


## Theory revision — point 4

- Replaced the single-carrier-peak approximation by a quadratic approximation retaining neighboring carrier cycles on the adopted grid.
- Added an exact, sharp correction-ratio bound on the angle to the channel-proportional direction, with its proof and active-set conditions.
- Checked the approximation on 32 independent SciPy LHS channels at the original correction-study settings; these do not replace or reproduce the archived MATLAB 500-channel ensemble.
- The comparison gives at most 0.081% relative correction-range error for the multiple-peak formula, versus 83–301-fold underestimation by the old formula.
- Kept the original 500-channel table and figure, and disclosed their distinct P_T=10 and h_max=1 settings separately from the P_T=1, h_max=0.5 basin tests.
- No quadrature-resolution sweep, sparse perturbation study, or contraction theorem was added.
- Added the comparison figure and reproducible inputs/results under theory_validation/.
