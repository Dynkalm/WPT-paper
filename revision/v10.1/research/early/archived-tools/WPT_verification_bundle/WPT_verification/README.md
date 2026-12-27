# WPT audit verification files

These are independent checks of the mathematical objective. They are **not**
reruns of the manuscript's basin searches, solver counts, or measured channels.

## Files

- `original_audit_math.py`: unchanged copy of the script recovered from the
  previous audit. Its original output log was not retained.
- `original_audit_rerun.txt`: fresh execution of that unchanged script,
  reproducing the quoted grid and 32-channel approximation checks.
- `verify_grid.py`: standalone grid check with explicit configurations and
  CSV exports, including allocation angles and half-sample grid shifts.
- `verify_grid.m`: MATLAB counterpart; no toolboxes required. MATLAB was
  unavailable here, so this port has **not** been executed.
- `results/`: fresh Python results, allocations, correction factors, channels,
  and environment metadata. `results_console.txt` is its console output.
- `proposition1_replacement.tex` and `proposition1_reference.bib`: an insertion
  patch for the development draft. These do not constitute an edited complete
  manuscript. The patch preserves the bound and short proof, attributes the
  classical inequality, and makes the active-set comparison explicit.

## Run yourself

Python (NumPy and SciPy required):

```sh
python3 -m pip install numpy scipy
OPENBLAS_NUM_THREADS=1 python3 verify_grid.py --out my_results
OPENBLAS_NUM_THREADS=1 python3 original_audit_math.py > my_original_rerun.txt
```

On Windows, omit the `OPENBLAS_NUM_THREADS=1` prefix or set that environment
variable separately. This controls performance, not the objective.

MATLAB, from the extracted directory:

```matlab
verify_grid('my_matlab_results')
```

Compare the resulting `grid_results.csv`, `allocations.csv`, and
`corrections.csv` with the supplied Python exports. Tiny differences from
floating-point arithmetic and library versions are expected.

## Model and interpretation

Both scripts use 16 frequencies `910e6 + 625e3*(1:16)`, the common period
`T=1/625e3`, and `alpha=sqrt(2*50)/(1.05*0.02586)`. The objective is
`log(mean(exp(alpha*sum_n(h_n*s_n*cos(2*pi*f_n*t)))))`, evaluated stably.
The constraint is `s>=0` and `sum(s.^2)<=P`.

The signed periodic grid is equivalent to the archived phase-aligned grid
for these commensurate frequencies. A shift of `0.5` means half a sample.
Quadrature is the equal-weight periodic rectangle rule; it is not `trapz`.
The endpoint iteration starts at MRT and stops at step norm below `1e-13`
or 40 iterations. It does not certify uniqueness or exhaust possible basins.

The 10 W check uses `h=linspace(0.1,1,16)`. Its Q=100000 and Q=400000
endpoints differ by **0.0075409731 degrees**. Their respective angles to
MRT are **0.0169315152 degrees** and **0.0144238237 degrees**. At Q=800000,
the angle is **0.0144238236 degrees**. Thus this check supports persistent
MRT proximity, despite the sampled correction range changing by about 3.4%
from Q=100000 to Q=400000. It does not test attraction from multiple starts.

The absolute exponential objective is more grid-sensitive: in the same
optimized-endpoint comparison, logF changes by about 0.4711 (roughly a 60%
difference in F). Calling the **endpoint rotation** tiny is appropriate;
calling every numerical difference tiny is not. No basin conclusion is
overturned by this one-channel check.

`reference_Q` identifies the finest zero-shift grid actually used within
each case/allocation group. It is a numerical comparison, not an analytic
continuous-time reference. A residual is evaluated on that row's own grid.
In `fixed_MRT` rows, the SCP iteration fields are inapplicable (0/False).

The original script's independent 32-channel ensemble uses SciPy LHS with
seed 10426. It is not the draft's exact MATLAB LHS ensemble. The fresh replay
matches the quoted maximum approximation error `4.6050058966e-7`, median
relative range error `0.0090123%`, and maximum relative range error
`0.0740566%`.

## Proposition reference

K. Gustafson, "The angle of an operator and positive operator products,"
*Bull. Amer. Math. Soc.*, vol. 74, no. 3, pp. 488-492, 1968.
https://doi.org/10.1090/S0002-9904-1968-11974-3

The positive-operator formula is also displayed by Gustafson in
"An extended operator trigonometry," *Linear Algebra and its Applications*,
vol. 319, pp. 117-135, 2000, Eq. (2.7).
The new patch applies this classical bound to the WPT correction factors;
it does not claim a new general inequality or an attraction theorem.
