"""Can RF ceiling and the runner-up ratio classify the optimal waveform?

Run python -B check_phase_coordinates.py alongside the phase_map directory.
Only the Python standard library and existing phase-map tests are used.
The two synthetic inputs exchange offsets 6 and 10. They preserve every
ordered-by-size gain statistic. This checks the optimum type, not the number
of basins or the convergence of MRT. All comparisons use rational endpoints.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import sqrt
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "phase_map"))
from channel_map import D, conv, db, moments, stability
from onset.onset import low_squared

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

def shape(second):
    return [Q(1) if j == 7 else Q("0.8")**2 if j in (8,second)
            else Q("0.36")**2 for j in range(16)]

paired, separated = shape(6), shape(10)
assert sorted(paired) == sorted(separated)
x = Q("1.65")
_, certified, _, _ = low_squared(separated)
_, escape = stability(paired, 7)
assert escape < x < certified
print("RF ceiling at x=1.65 (dBm)", db(x))
print("Largest feasible peak (V)", .027153 * float(x) * sqrt(float(sum(paired))))
print("6,7,8: leader is locally unstable above x =", float(escape), "dBm", db(escape))
print("7,8,10: unique leader through x =", float(certified), "dBm", db(certified))

# A direct witness for the first arrangement, independent of the Hessian.
# Transmitted amplitudes on 6,7,8 proportional to (0.15,1,0.15).
# Through order 24 retain the balanced constant Fourier terms. Omissions
# are nonnegative. Compare this lower bound with an upper bound for I0(x).
t = Q("0.15")
wave = [Q("0.8") * t, Q(1), Q("0.8") * t]
norm2 = 1 + 2*t*t
v, w, score = [Q(1)], Q(1), Q(1)
for n in range(1, 13):
    v = conv(v, wave)
    w *= x*x / (4*n*n*norm2)
    score += w * sum(b*b for b in v)
gap = score - Q(moments(x)[1], D)
assert gap > Q("0.00075")
print("Strict advantage in the exponential objective above 0.00075")
print("PASS. Identical map coordinates give different global waveform types.")
