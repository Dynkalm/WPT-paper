# When can both local searches stop competing?

The upper-band certificate checks every power in a closed interval. It answers whether two standard starts can finish at different limiting waveforms under exact normalized-gradient iteration on the phase-aligned 16-tone model. A successful cell proves a unique global optimum and convergence to it from both specified starts. Lower-scoring local maxima can still exist.

## Results first

Use **uniform_summary.csv** for the joint guarantee on MRT and uniform initialization. Use **summary.csv** for a slightly stronger result from MRT alone. Each row fixes an ordered shape r=h/max(h), then varies x=max(b). The modeled diode coefficients are b=x r. The table reports contiguous sufficient intervals [lower,12], each in units of x. No conclusion follows from a failed check immediately to the left. In particular a lower endpoint is not a bifurcation estimate. The 20 mV-scale diode parameters are held fixed.

| Shape group | Number | Continuous joint coverage in the requested range | Entire interval below 1 V at all feasible allocations |
|---|---:|---|---:|
| Simulated profiles H01 to H48 | 48 | −6 to 0 dBm | 39 |
| Archived decimal profiles, including the ten pilot shapes | 14 | −5 to 0 dBm | 13 |
| Constructed A through E and Triplet | 6 | −3 to 0 dBm | 6 |

The coverage is over continuous power on these shapes only. It does not describe a distribution of channels. The physical eligibility screen is distinct from the mathematical proof. All 68 shapes pass the joint proof over the full −3 to 0 dBm interval, and all are under 1 V for at least the part below −2.0412 dBm. The 10 remaining above-limit cases at 0 dBm require individual truncation if the peak criterion is enforced.

## Units and files

- The RF ceiling is 10(0.027153 x)² mW. Multiply its base-ten logarithm by 10 for dBm. The upper endpoint of the requested 0 dBm range is x=11.646144662… . The proof extends to 12 to simplify dyadic subdivision.
- S=x‖r‖. The largest feasible peak in volts is 0.027153 S. For every allocation to be below 1 V use x<1/(0.027153‖r‖). For example, the flat shape has ‖r‖=4. Its joint cell coverage begins at x=4.390625 and S=17.5625. Restrict to x<9.20708577… for the peak criterion.
- In shapes.csv, columns r2_0 through r2_15 are exact rational squared gain ratios in frequency order. The archived inputs use the original raw decimals. Simulated profiles use the saved coefficients at ceiling 0 dBm divided by their maxima. The constructed profiles are the nominal rationals. Triplet uses ratios 1 at index 1, √(3/4) at 7 and 13 and 0.08 elsewhere. If using the old archive in its original layout, prepare.py recreates these inputs. Replay needs only shapes.csv.
- In each summary, lower and upper are the authoritative dyadic drive limits. The fields ceiling_dbm, S_lower and peak_at_start give approximate conversions of the lower endpoint. The fields cells and calls count successful covering intervals and attempted intervals. Each cell ledger gives exact dyadic endpoints, accepted iteration it, final upper test ratio, coarse upper bound ipr on the sum of fourth powers from the candidate box, and lower coordinate bound min_amplitude. A ratio below one is decisive even if the coordinate bounds are loose.
- THEORY.md proves both the physical interval method and a separate analytic eventual threshold. Their proofs do not assert coverage of a gap between x=12 and the eventual bound.

## Reproduce

Use a writable copy of this directory. No earlier solver binary, workbook or Python package beyond the standard library is required. Keep arithmetic strict and assertions enabled. Run the first command to check the frozen coverage, rounding constants and tails. The next commands reproduce the saved cells using the adaptive truncation and up to 24 tightening rounds.

    python -B audit.py
    g++ -std=c++17 -static -O3 -ffp-contract=off -fno-fast-math -march=native band.cpp -o band.exe
    g++ -std=c++17 -static -O3 -ffp-contract=off -fno-fast-math -march=native -DUNIFORM band.cpp -o uniform.exe
    python -B band.py
    python -B band.py --uniform

For a fresh proof check at all saved intervals using full degree 196, compile the next two variants. These also test the adaptive truncation independently of its cutoff schedule. On Linux omit -static and the executable suffix .exe in compile commands.

    g++ -std=c++17 -static -O2 -ffp-contract=off -fno-fast-math -DFULL band.cpp -o full.exe
    g++ -std=c++17 -static -O2 -ffp-contract=off -fno-fast-math -DFULL -DUNIFORM band.cpp -o full_uniform.exe
    python -B -u audit.py --full

The main loop works downwards from x=12 and refines failed intervals to a minimum width of 1/64. It stops at the first failure of that resolution or at x=1. This search order is a convenience. Each cell is proved independently. For rapid exploratory changes one can pass shape names to band.py after the optional --uniform flag. This writes reduced ledgers in place, so use a separate working copy. The audit expects the 68 supplied shapes.
