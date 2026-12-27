## Equal-power and MRT comparison for Sections V-A and VI-A

The companion file `uniform.csv` records 9,696 paired solves. Join with `sweep.csv` on `link` (0–95) and `dbm` (the received RF ceiling, not the actual received power). Both initializations use the same channel and ceiling. The equal-power start has identical amplitudes on all 16 tones. This is a separate replay using 256 envelope samples, tolerance 2 × 10⁻¹¹ and a 60,000-step limit.

* `MRT` and `uniform` are modeled DC outputs in nW after optimization. The suffixes `_steps` and `_res` give update counts and residuals.
* `best` is the largest of the two returned powers and the earlier best feasible candidate in `sweep.csv`. The two reference columns agree to within 10⁻⁸ nW. Separate replays can give slightly different last digits.
* `M_loss` and `U_loss` are 100 × (1 − returned power / best). `MU_loss` uses the better of the two and `bank_change` measures the same relative shortfall for the earlier reference.
* Filter each loss column at strictly greater than one percent and compare the two sets of keys. Both sets contain the same 39 points on 22 links. Neither start misses by more than one percent at −20, −15 or −10 dBm. The comparison uses a feasible reference and cannot establish global optimality at all points.

This file adds the paired records to the earlier numerical supplement. All other data files and programs are unchanged.
