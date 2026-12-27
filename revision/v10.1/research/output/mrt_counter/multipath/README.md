# A 12-path physical model counterexample candidate

Use witness.json for the exact tapped model, its squared coefficients as rational strings, and the integer challenger ray. For each row (m,n,c,d) of the tap table, use effective complex coefficient c + i d at the first tone and delay 1600 atan2(n,m) / pi ns. Each 625 kHz step multiplies the tap by (m−i n)/(m+i n). The longest delay is 739.914 ns. Normalize the response magnitudes by their maximum and multiply by 1.307 to obtain b. The ceiling is −18.99813 dBm. This is a simulated link.

Run python -B witness.py from this directory with the report 4 library built. The numerical solver uses 256 envelope points and a 50,000-iteration limit. Reported DC and residuals use independent half-shifted 400,000-sample RF scoring. Labels M, P, S and 13 stand for MRT, a dense restart from the leading pair (1,10), a single tone and a dense restart on the first and third ranked gains (1,7). Offsets are zero-based. Both restarts add 0.001 to every component of the unit pair before normalization.

| Start or feasible ray | Modeled DC in nW |
| --- | ---: |
| MRT | 4.64209759217042 |
| Leading pair | 4.65294404357375 |
| Strongest tone | 4.51331620097184 |
| Integer challenger | 4.65310519585221 |
| First and third ranked gains | 4.65310575280237 |

The small difference (about 0.00346 percent) is numerically resolved. A separate enclosure is needed to prove convergence of the exact trajectories. The leading pair converges slowly, taking 13,672 updates to a step below 1e−13. A short capped optimization can overstate apparent losses.

The rough search source is search.cpp, run as search.exe 80000 4102 using GCC 16.1 on Windows. The search intentionally filters the generated profiles and power levels. These are existence tests. The initial hit is row 41927 of the first stream, stored in finds4102_0.txt. The 12-path hit was converted to rational squared gains with tapcheck.simplify(taps,10000), then checked at x=1.307. The frozen tap table overrides all random generator details.
