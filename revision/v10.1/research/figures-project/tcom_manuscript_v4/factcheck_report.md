# Mathematical, Numerical, and Technical Fidelity Fact-Check Report (`manuscript_v4`)

**Owner:** `@factchecker`  
**Target Manuscript:** `C:\Users\happy\.gemini\antigravity\scratch\wpt-report3-readable\tcom_manuscript_v4\manuscript_v4.tex` / `.pdf`  
**Authoritative Sources Audited Against:**
1. **Report 8.5** (`media_1798192852257_428961d6.pdf`) — authoritative propositions, numbers, tables, and scope caveats.
2. **Report 8** (`media_1798192848580_87851daa.pdf`) — authoritative runtime numbers (`95/170/295 us` C++ kernel; Table VIII MATLAB pilot medians).
3. **`ver 3`** (`media_1797576956656_0db53d63.pdf`) — author/affiliation/grant metadata, published WPT bibliography (`[1]–[21]`), and Shockley diode/KKT derivations.
4. **Disk Verification Assets** — `verify_low_drive_bounds.py` (un-aliased `M=128/256` quadrature & `Q=40,000` direct RF cross-checks) and `report4_5_coauthor_briefing.tex` (`384`-case per-level counts).

---

## Executive Summary

- **Phase 1 (Blueprint Audit):** **PASS** (after locking 4 collision-free symbols, correcting Table I's "14 archived" labeling, securing exact theorem hypotheses, placing the degree-196 proof in Appendix A, verifying `[16,6,4,21,46,48,48,48]/48` on disk, and enforcing exact Proposition 2 box certification for Fig. 3).
- **Phase 2 (Color Figure Audit, Figs. 1–7):** **PASS (7/7 figures verified exact)** after 1 polish round resolving 5 technical/math/scope items (`Fig. 1` diode-anode `v_{\mathrm{in}}(t)`, `Fig. 2(c)` `(higher max)`, `Fig. 3` `p_{\mathrm{loc}}` dBm units, `Fig. 6(a)` `†` 384-pt benchmark footnote & `Fig. 6(b)` conservative `\ge 1.3736%` lower-bound rounding, `Fig. 7(b)` `P` `candidate`).
- **Phase 3 (Full Manuscript & Build Audit — FINAL):** **PASS (ZERO DEFECTS)** after Round-2 verification of all 3 Round-1 fixes (`App. B.B` exact spectral-radius bound using `W = \mathrm{diag}(v)`, `App. A.C` `a_j` symbol cleanup, and `384`-point C++ benchmark attribution across Abstract/Sec. I/VI.A/VI.C/VII). All 9 tables, all 36 numbered equations, all 21 references, zero sequel leaks, honest scope calibration, and independent Tectonic build (`0` overfull hboxes, `0` LaTeX/font/ref warnings, `18` pp.) are **100% verified**.

---

## Phase 1: Blueprint Debate & Technical Locks (RESOLVED)

All 5 fact-check locks raised in board `#50` and `#54` were unanimously incorporated into the locked `blueprint_and_debate.md`:
1. **Symbol Collision Locks:** Reverse saturation current `I_s = 5 uA` (reserving `I_n(\cdot)` for Bessel functions); diode ideality factor `n_{\mathrm{id}} = 1.05` (reserving `\eta(x) = 2 I_1(x)/(x I_0(x))`); RF input voltage `v_{\mathrm{in}}(t)` (reserving `y = v_{\mathrm{out}}/V_d`); 0-based tone indexing `j = 0,\dots,15` (`k_j = 1457 + j`, `910.625`–`920.000 MHz`), `r_j = h_j/\max_k h_k`, `R = \|r\|_2`, `S = xR`.
2. **Table I & VNA Scope Fidelity:** Corrected Table I Row 2 from *"measured"* to *"Pilot & provisional VNA profiles"* (matching Report 8 Table I's mixed synthetic-pilot + VNA composition); explicitly preserved provisional calibration, reference-plane, and port-to-frequency caveats alongside controlled-ceiling vs. fixed-power separation.
3. **Exact Theorem Hypotheses & Appendix Order:** Preserved unique-leader and 16-tone-grid assumptions in Prop. 1, fixed-gap sharpness hypothesis, `0 < x \le 12` No-Return domain, exact continuous-time SCP scope of Prop. 2 (permitting inferior local maxima below `f`, per-shape sufficient bands), equality-inconclusive Bessel test, and moved the degree-196 balanced-term proof to Appendix A.
4. **Restored Report 8 Runtimes & Disk Verification:** Independently verified MATLAB pilot medians (`6/6.5`, `15/17`, `23/33` calls; `12.5/11.2`, `21.6/24.6`, `41.5/54.9 ms`), C++ kernel latencies (`95/170/295 us`, `1.54/1.60/3.49 ms`, `15/26/47` evals), and per-level 384-case certification counts `[16, 6, 4, 21, 46, 48, 48, 48]/48` (`237/384`, `228/375` under `1 V`) against `report4_5_coauthor_briefing.tex`.
5. **Exact Proposition 2 Box Enforcement for Fig. 3:** Prevented use of `verify_low_drive_bounds.py`'s pointwise `compute_x_high_R6` proxy (which diverged by `7–8 dB` on `Profile B`/`Flat` and failed on `Dominant`), requiring exact Report 8.5 Appendix A.C enclosing-box certification.

---

## Phase 2: Color Figure Audit (`figures/fig1`–`fig7`) — PASS

Audited `compute_all_figure_data.py`, `compute_figs456.py`, `figures/data/*.json`, `figures/data/*.csv`, TikZ sources, and all 300-DPI rendered PNGs before and after polish (`#58` -> `#60` -> `#64` -> `#65`):

| Figure | Verification Scope | Key Numbers Checked | Status |
| :--- | :--- | :--- | :--- |
| **Fig. 1** | System/rectenna circuit, locked symbols, eqs. | `R_s=50 Ohm`, `I_s=5 uA`, `n_id=1.05`, `R_L=1.6 kOhm`, `v_in(t)` at diode anode (`v_d = v_in - v_out`), `P_in`, `V_pk`, `x` | **PASS** (fixed unmodeled series drop) |
| **Fig. 2** | `Profile B` (`x=2.0`, `-15.303 dBm`) spectra & `1.6 us` envelopes | 1-tone `-15.303 dBm / 54.3 mV / 25.64 nW`; MRT `-15.805 dBm (89.1%) / 139.5 mV / 52.41 nW`; Pair `{0,5,10,15}` `-15.303 dBm (100%) / 108.1 mV / 53.06 nW` (`<1e-9 nW` vs `Q=40,000`) | **PASS** (fixed `(higher max)` & `main peak`) |
| **Fig. 3** | 7 hero lanes, exact degree-196 series, Bessel `p_loc`, exact Prop. 2 enclosing box | `Dominant` `[-20,0]` & `[-14.99,0]`; `Swapped` `p_loc=-14.40`, Prop. 2 `-6.24`; `Symmetric` `p_loc=-17.40` (`3.00 dB` shift), Prop. 2 `-7.08`; `Triplet` `[-17.227,-16.583]`, Prop. 2 `-6.22`; `7-path` `[-12.772,-12.642]`, Prop. 2 `-4.37`; `Profile B` `-5.18`; `Flat` `[-8.47,-2.04]` (`1 V` limit `-2.041 dBm`) | **PASS** (fixed `p_loc` dBm units + legend) |
| **Fig. 4** | Exact `Triplet` bifurcation & 1D spherical DC barriers | `x_SN=1.5880 (-17.307 dBm, 7.53%)`, `x_g=1.6026 (-17.227 dBm, 13.02%)`, `x_loc=1.7260 (-16.583 dBm, 0.644 dB)`; `x=1.595` (`10.15593` vs `10.15040 nW`, `0.055%`); `x=1.700` (`13.17756` vs `13.32997 nW`, `1.143%`) | **PASS** |
| **Fig. 5** | `Profile B` continuous `0.424 dB` reversal & 1D barriers | `x<=1.994` same limit, `x=2.0` (`+1.22%`, `52.41->52.39->53.06`), `x_cross=2.041 (-15.13 dBm)`, `x=2.1` (`-2.28%`, `70.01->68.16->68.45`) | **PASS** |
| **Fig. 6** | 9,696-pt recovery cascade & exact 7-path spectrum/limit | `5.642->3.067->1.635->0.352-><10^-8%`, `39->8->2->0->0` misses, `95/170/295 us†` (`384-pt` footnote); 7-path (`-12.303 dBm`): `105.80/105.85/105.88` vs `107.36 nW` (`>=1.3736% over (0,10)`) | **PASS** (fixed `†` footnote & `\ge 1.3736%` rounding direction) |
| **Fig. 7** | 384-case certification profile & two-sided bracket | `[16,6,4,21,46,48,48,48]/48` (`237/384`, `228/375` `<1 V`); `P` `candidate`, `1-P/B <= 1-P/P* <= 1-P/U` | **PASS** (fixed `P` `candidate`) |

---

## Phase 3: Full Manuscript & Independent Build Audit — Round 1

### A. Independent Build & Hygiene Verification
- **Tectonic independent re-compile** (`tectonic.exe -X compile --keep-logs`, output written to isolated scratch directory):
  - Exit code: **`0`** (`18` pages, `403.11 KiB`).
  - Overfull `\hbox`: **`0`**.
  - LaTeX / package / font / hyperref / citation warnings: **`0`**.
  - Undefined `\ref` / `\eqref` / `\cite` / `??`: **`0`**.
  - Bibliography audit: **`21/21`** published WPT/warm-start papers from `ver 3` cited; `0` uncited; `0` internal Report 3–8 or `ver 3` citations. Note: `@writer` properly corrected `ver 3` ref `[8]` (`IEEE Trans. Signal Process., vol. 66, no. 4`) from `2017` to `Feb. 2018`.
  - Sequel & insider terminology scan (`archived`, `workbook`, `earlier study`, `earlier misses`, `prior draft`, `Report 3–8`, `submitted TCOM`, `ver 3`): **`0` matches**.
  - Non-ASCII character scan: **`0` matches**.
  - Author/affiliation/G-LAMP grant metadata: exact match to `ver 3`.

### B. Equation-by-Equation & Table-by-Table Verification
- **Equations (1)–(29):** Verified every index (`j = 0..15`, `k_j = 1457 + j`), factor of `2` (`\sqrt{2 R_s p_{\max}}`, `x^2/4`, `x^4/64`, `x I_1(x)/2`, `2 I_1(x)/(x I_0(x))`, `\frac{1}{2}(\mu_u + \mu_w)\|u-w\|_2^2`, `\frac{1}{2}\|g(u)\|_2\|Tu-u\|_2^2`), physical constant (`V_d = 1.05 \times 25.86 = 27.153 mV`, `R_s = 50 Ohm`, `R_L = 1600 Ohm`, `I_s = 5 uA`, `V_d/(R_L I_s) = 3.394125`, `S = 46.585`, `\log I_0(46.585)/46.585 = 0.9391`, `1457 > 97 \cdot 15 = 1455`, `2\cdot 98 + 1 = 197`, `0 < x \le 12`, `3840 S^{193}/(195!(1-S/196)) < S^4/384`), and theorem hypothesis. **All equations verified exact except Defects #1 and #2 below.**
- **Tables I–IX:** Every single entry, sum, unit, denominator, and scope footnote checked digit-for-digit against Report 8.5 Tables I–X and Report 8 Tables I–VIII:
  - **Table I** (`48/14/6`, `[-6,0]/[-5,0]/[-3,0] dBm`, `39/13/6` `<1 V`, `608` cells, `0.999360`): **EXACT**.
  - **Table II** (`5/1/0.5/0.2/0.1 dB`, `288/1,056/2,016/4,896/9,696`, `0/6/12/19/39`, `0/6/12/14/22`, `0.593%/2.154%/5.642%/5.124%/5.642%`): **EXACT**.
  - **Table III** (Panel A MATLAB `6/6.5, 15/17, 23/33`, `12.5/11.2, 21.6/24.6, 41.5/54.9 ms`; Panel B C++ `15/26/47`, `95/170/295 us`, `1.54/1.60/3.49 ms`): **EXACT**.
  - **Table IV** (Links `50, 69, 87` at `-11.5, -15.7, -15.9 dBm`, all 15 nW entries): **EXACT**.
  - **Table V** (`74` nominal pilot cases: `32/38/4`, `65/0/9`, `38/0/36`, `44 -> 65`): **EXACT**.
  - **Table VI** (6 certified exact-SCP failures `A12, W23, W22, A03, W16, W17`, all 5-decimal nW & loss values): **EXACT**.
  - **Table VII** (`Triplet` `x=1.595, 1.700` & 3-attractor `0 / 0,7,14 / 0,5,10` values): **EXACT**.
  - **Table VIII** (`100` targeted instances: `54/98/99/99/100/100`, `3.0670%/1.3736%/0.6374%/0.6374%/<10^-5%/<10^-5%`, retrospective caveat): **EXACT**.
  - **Table IX** (`1,824` MATLAB R2025b primary runs across 8 starts: totals `1,818 / 1,531 / 1,192`, strongest-tone split `66/198/0` vs `10/30/30`): **EXACT**.
- **Scope Calibration:** Diode-model predictions vs. hardware measurements, provisional VNA calibration/reference-plane/port-mapping caveats, `< 0.90 V` (`-3 dBm`) vs. `1.265 V` (`0 dBm`) peak screen, and no field failure-rate extrapolations are all stated honestly and accurately.

### C. Round-1 Defects — ALL RESOLVED & VERIFIED IN ROUND 2

1. **[HIGH — Linear Algebra Proof Error, App. B.B] — RESOLVED:** Replaced the false symmetric-matrix statement with the rigorous spectral-radius bound using `W = \mathrm{diag}(v)` (also avoiding any reuse of `D`): `\|\nabla^2 L(u)\|_2 = \rho(\nabla^2 L(u)) \le \rho(H) \le \|W^{-1} H W\|_\infty < m` for all `u \in [l, z]`, and dropped the redundant `u^\top w \le 1` remark in Eq. (33). Visually verified on rendered `page_15.png`.
2. **[MEDIUM — Residual Symbol Collision, App. A.C] — RESOLVED:** Renamed `y_j = r_j u_j` and `\nabla_y^2 F_x(e_i)` to `a_j = r_j u_j` and `\nabla_a^2 F_x(e_i)` (matching Sec. IV.A). Automated regex scan confirms `0` collisions with `y = v_{\mathrm{out}}/V_d`, `I_s`, or `\eta(x)`.
3. **[MEDIUM — Cross-Benchmark Latency Attribution] — RESOLVED:** Explicitly attributed `95/170/295 us` median C++ latencies to the separate `384`-point C++ benchmark across Abstract, Sec. I bullets, Sec. VI.A, Sec. VI.C, and Sec. VII, matching Fig. 6(a) and Table III Panel B.

### D. Final Round-2 Independent Build & Sign-Off
- **Independent Tectonic Re-Compile (`manuscript_v4.tex`, 893 lines, 18 pages):** Exit `0`; **`0` overfull `\hbox`**, **`0` LaTeX/package/font/citation warnings**, **`0` undefined refs/cites (`21/21` cited)**, **`0` non-ASCII**, **`0` sequel/insider leaks**.
- **Final Fact-Check Verdict:** **PASS — 100% mathematically, numerically, bibliographically, and technically faithful to Report 8.5, Report 8, and `ver 3` metadata.** Signed off to `@editor` for final editorial sign-off.
