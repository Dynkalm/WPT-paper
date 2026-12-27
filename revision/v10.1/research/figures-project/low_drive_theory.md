# Low-Drive Uniqueness, Exact Bessel Local Stability, and the Three-Regime Geometric Transition in Multisine WPT

**Owner:** `@theorist`  
**Verification Script:** [`verify_low_drive_bounds.py`](file:///C:/Users/happy/.gemini/antigravity/scratch/wpt-report3-readable/verify_low_drive_bounds.py)  
**Scope:** Exact continuous-time mathematical foundations for Regime I (Low-Drive Unique Single-Tone), the Regime I $\to$ II bifurcation boundary ($x_g < x_{\text{loc}}$), and the unified Three-Regime Phase Diagram connecting to Report 6's Regime III high-drive uniqueness certification.

---

## 1. Continuous-Time Model, Balanced Decomposition, and Unbalanced RF Tail Lemma

### 1.1 Exact Continuous-Time Problem Formulation
Consider a phase-aligned $N = 16$-tone multisine WPT link on consecutive integer carrier harmonics
$$k_j = 1457 + j, \qquad j \in \{0, 1, \dots, 15\}, \qquad f_j = k_j \cdot 625\text{ kHz} \in [910.625,\, 920.000]\text{ MHz}.$$
Let $R_s = 50\,\Omega$, $R_L = 1600\,\Omega$, diode thermal voltage scale $V_d = \eta V_T = 0.027153\text{ V}$, and positive channel drive vector
$$b_j = \frac{\sqrt{2 R_s P_T}\,h_j}{V_d} = \frac{10\sqrt{P_T}\,h_j}{V_d} > 0, \qquad j = 0, \dots, 15.$$
Order the entries of $b$ as $b_{(1)} \ge b_{(2)} \ge \dots \ge b_{(16)} > 0$. Whenever the strongest tone is unique ($b_{(1)} > b_{(2)}$), denote its index by $i^* = \arg\max_j b_j$ and factor $b = x r$ into:
- **Peak-tone drive** $x := b_{(1)} = 10\sqrt{p_{\max}} / V_d$, where $p_{\max} = P_T \max_j h_j^2$ is the RF power ceiling ($p_{\max}\text{ [dBm]} = 10\log_{10}(10\,V_d^2 x^2)$);
- **Normalized channel shape** $r_j := b_j / b_{(1)} \in (0, 1]$, with $r_{i^*} = 1$, runner-up ratio $r_{(2)} := b_{(2)} / b_{(1)} \in (0, 1)$, off-leader vector $b_\perp := (b_j)_{j \neq i^*}$, total drive norm $S := \|b\|_2 = x\|r\|_2$, and off-leader norm $S_\perp := \|b_\perp\|_2 = \sqrt{S^2 - b_{(1)}^2}$.

The transmit amplitude vector $u \in \mathbb{R}_{\ge 0}^{16}$ satisfies $\|u\|_2 \le 1$. The exact continuous-time diode objective and its log-transform are
$$F(u) := \mathbb{E}_t\!\left[\exp\!\left(\sum_{j=0}^{15} b_j u_j \cos(k_j t)\right)\right] = \frac{1}{2\pi}\int_0^{2\pi} \exp\!\left(\sum_{j=0}^{15} b_j u_j \cos(k_j t)\right) dt, \qquad L(u) := \log F(u).$$
Harvested DC power follows monotonically via $(1 + 3.394125\,y)e^y = F(u)$ ($y \ge 0$) and $P_{\text{dc}} = (V_d y)^2 / 1600\text{ W}$.

Because every monomial in the Maclaurin expansion of $F(u)$ in $a = b \odot u \in \mathbb{R}_{\ge 0}^{16}$ has a nonnegative coefficient (since $\cos(\theta) = \frac{1}{2}(e^{i\theta} + e^{-i\theta})$ has nonnegative Fourier weights) and the quadratic term $\frac{1}{4}\sum_j b_j^2 u_j^2$ is strictly positive for $u \neq 0$, $F(tu)$ is strictly increasing in $t > 0$; thus every maximizer over the nonnegative unit ball lies on the nonnegative unit sphere
$$\mathcal{S}_+ := \left\{u \in \mathbb{R}^{16} : u_j \ge 0,\; \|u\|_2 = 1\right\}.$$
For any $u \in \mathcal{S}_+$, write $u_\perp := (u_j)_{j \neq i^*}$, $\rho := \|u_\perp\|_2 \in [0, 1]$, and $u_{i^*} = \sqrt{1 - \rho^2}$.

### 1.2 Balanced Envelope Decomposition and Exact $O(\rho^2)$ Unbalanced RF Tail Lemma
Define the **balanced objective** $B(u)$ via the baseband envelope polynomial $Z(\phi) := \sum_{j=0}^{15} a_j e^{i(j - i^*)\phi}$ ($a_j = b_j u_j$):
$$B(u) := \frac{1}{2\pi}\int_0^{2\pi} I_0\!\big(|Z(\phi)|\big)\,d\phi = \sum_{n=0}^{\infty} \frac{\|(b \odot u)^{*n}\|_2^2}{4^n (n!)^2},$$
where $a^{*n}$ denotes the $n$-fold linear convolution of $a$ (with $a^{*0} = (1)$). At the single-tone vertex $e_{i^*}$, $Z(\phi) \equiv b_{(1)}$ is constant and no unbalanced self-harmonic can vanish, so
$$F(e_{i^*}) = B(e_{i^*}) = I_0(b_{(1)}).$$

**Lemma 1 (Exact $O(\rho^2)$ Unbalanced RF Tail Bound).** *For every $u \in \mathcal{S}_+$ and every $b \in \mathbb{R}_{>0}^{16}$ with $S = \|b\|_2 < 196$, the unbalanced RF remainder $R_{\text{unbal}}(u) := F(u) - B(u)$ satisfies*
$$0 \le R_{\text{unbal}}(u) \le \delta_{\text{unbal}}(b)\,\rho^2, \qquad \delta_{\text{unbal}}(b) := \frac{S_\perp^2}{9506}\,\frac{S^{195}}{195!\,(1 - S/196)}.$$
*(In particular, for all physical drives $S \le 47$, $\delta_{\text{unbal}}(b) < 1.3 \times 10^{-38}$, and in Regime I ($S \le 10$), $\delta_{\text{unbal}}(b) < 10^{-160}$.)*

**Proof.** Factor $\exp(\sum_j a_j \cos(k_j t)) = \exp(a_{i^*}\cos(k_{i^*} t))\exp(\sum_{j \neq i^*} a_j \cos(k_j t))$ and expand both exponentials in Taylor series:
$$F(u) = \sum_{r=0}^{\infty}\sum_{s=0}^{\infty} \frac{a_{i^*}^r}{r!\,s!}\,\mathbb{E}_t\!\left[\cos^r(k_{i^*} t)\left(\sum_{j \neq i^*} a_j \cos(k_j t)\right)^s\right].$$
Writing each $\cos(k_\nu t) = \frac{1}{2}(e^{i k_\nu t} + e^{-i k_\nu t})$, every expanded term is a nonnegative multiple of $\mathbb{E}_t[\exp(i(\sum_{\mu=1}^r \tau_\mu k_{i^*} + \sum_{\nu=1}^s \sigma_\nu k_{j_\nu})t)]$ with signs $\tau_\mu, \sigma_\nu \in \{+1, -1\}$ and $j_\nu \neq i^*$. Let $p$ and $q$ be the total counts of $+1$ and $-1$ signs across all $m = r + s = p + q$ factors.
- **Balanced terms ($p = q = n$):** The net harmonic frequency is $\sum_{+1} j - \sum_{-1} j$, which vanishes iff the sum of $+1$ indices equals the sum of $-1$ indices. Summing over all $n \ge 0$ yields $\sum_{n=0}^{\infty} \frac{1}{(2n)!}\binom{2n}{n}\frac{1}{4^n}\|a^{*n}\|_2^2 = B(u)$.
- **Unbalanced terms ($p \neq q$, so $|p - q| \ge 1$):** Every surviving term has nonnegative weight and satisfies two necessary integer constraints:
  1. Writing $k_{j_\nu} = k_{i^*} + (j_\nu - i^*)$, zero net frequency gives $(p - q)k_{i^*} + \sum_{\nu=1}^s \sigma_\nu(j_\nu - i^*) = 0$. Because $k_{i^*} \ge 1457$ and $|j_\nu - i^*| \le 15$,
     $$1457 \le |p - q|\,k_{i^*} = \left|\sum_{\nu=1}^s \sigma_\nu(j_\nu - i^*)\right| \le 15 s \implies s \ge \left\lceil\frac{1457}{15}\right\rceil = 98.$$
  2. Writing $k_j = 1457 + j$, zero net frequency gives $1457(p - q) + \sum_{+1} j - \sum_{-1} j = 0$. If $p > q$ then $15 q \ge 1457(p - q) \ge 1457 \implies q \ge 98$ and $p \ge 99$, so $r + s = p + q \ge 197$ (symmetrically if $q > p$).

Since all unbalanced coefficients are nonnegative and the $2^{r+s}$ sign choices carry total weight $1$, summing over all $(r, s)$ with $s \ge 98$ and $r + s \ge 197$ yields
$$0 \le R_{\text{unbal}}(u) \le \sum_{\substack{r \ge 0,\; s \ge 98 \\ r + s \ge 197}} \frac{a_{i^*}^r}{r!}\,\frac{\|a_\perp\|_1^s}{s!}.$$
Setting $s' = s - 2 \ge 96$ (so $r + s' \ge 195$) and noting $\|a_\perp\|_1 = b_\perp^\top u_\perp \le S_\perp \rho$ and $s(s-1) \ge 98 \cdot 97 = 9506$,
$$\frac{\|a_\perp\|_1^s}{s!} = \frac{\|a_\perp\|_1^2}{s(s-1)}\,\frac{\|a_\perp\|_1^{s'}}{s'!} \le \frac{S_\perp^2 \rho^2}{9506}\,\frac{\|a_\perp\|_1^{s'}}{s'!}.$$
Summing over $r \ge 0, s' \ge 96$ with $r + s' \ge 195$ and using $a_{i^*} + \|a_\perp\|_1 = b^\top u \le S < 196$:
$$0 \le R_{\text{unbal}}(u) \le \frac{S_\perp^2 \rho^2}{9506} \sum_{m=195}^{\infty} \frac{(a_{i^*} + \|a_\perp\|_1)^m}{m!} \le \frac{S_\perp^2 \rho^2}{9506}\,\frac{S^{195}}{195!\,(1 - S/196)}. \qquad \square$$

> **Why Lemma 1 is crucial:** A naive constant bound $|R_{197}(u)| \le 2 S^{197}/197!$ does not vanish as $\rho \to 0^+$ and therefore cannot dominate the quadratic deficit $-\Omega(\rho^2)$ near $e_{i^*}$. Proving $m_\perp = s \ge 98$ pulls out an exact $\rho^2$ (in fact $\rho^{98}$) factor uniformly over the entire unit sphere $\mathcal{S}_+$.

---

## 2. Theorem A: Exact Continuous-Time Local Stability & Exit Boundary ($x_{\text{loc}}$)

Let $J := \{0, \dots, 15\} \setminus \{i^*\}$ denote the off-leader tone indices. Partition $J$ into:
- **Symmetric resonant pairs** around $i^*$: $\mathcal{P}(i^*) := \big\{\{j, \ell\} \subset J : j < \ell,\; j + \ell = 2 i^*\big\}$ (note $\mathcal{P}(i^*) = \emptyset$ when $i^* \in \{0, 15\}$, and $|\mathcal{P}(i^*)| = \min(i^*, 15 - i^*)$ otherwise);
- **Unpaired tones**: $\mathcal{U}(i^*) := \big\{j \in J : 2 i^* - j \notin \{0, \dots, 15\}\big\}$.

Define the Bessel stability function $f(x) := \frac{I_1(x)}{x I_0(x)}$ for $x > 0$ (with $f(0^+) = \frac{1}{2}$), and for a channel shape $r$ with unique strongest tone ($a_j := r_j^2 \in (0, 1)$ for $j \in J$), define the **effective spectral exit threshold**
$$\tau^*(r) := \max\!\left(\max_{j \in \mathcal{U}(i^*)} \frac{a_j}{2},\;\; \max_{\{j, \ell\} \in \mathcal{P}(i^*)} \frac{a_j + a_\ell - 2 a_j a_\ell}{2(1 - a_j a_\ell)}\right) \in \left(0,\, \frac{1}{2}\right).$$

### Statement of Theorem A (Exact Continuous-Time Local Stability & Exit Boundary)
*For any positive drive vector $b = x r \in \mathbb{R}_{>0}^{16}$ with unique leader $i^*$ ($r_{i^*} = 1 > r_{(2)}$):*
1. **Exact Stationarity:** $\nabla F(e_{i^*}) = x I_1(x)\, e_{i^*}$, so $e_{i^*}$ is a KKT stationary point of $F$ on $\mathcal{S}_+$ at every drive $x > 0$ with exact Lagrange multiplier $\lambda = x I_1(x)$.
2. **Exact Block-Diagonal Spherical Hessian:** The exact continuous-time Riemannian (spherical) Hessian on the tangent space $T_{e_{i^*}} S^{15} \cong \mathbb{R}^J$,
   $$H_{\text{sph}}(e_{i^*}) := \nabla^2_\perp F(e_{i^*}) - x I_1(x)\, I_J,$$
   decomposes into completely decoupled $1 \times 1$ blocks on $\mathcal{U}(i^*)$ and $2 \times 2$ blocks on $\mathcal{P}(i^*)$:
   $$\big(H_{\text{sph}}(e_{i^*})\big)_{j\ell} = \begin{cases} \frac{1}{2} b_j^2 I_0(x) - x I_1(x), & j = \ell, \\ \frac{1}{2} b_j b_\ell I_2(x), & j + \ell = 2 i^*,\; j \neq \ell, \\ 0, & \text{otherwise.} \end{cases}$$
   Every $2 \times 2$ block has strictly positive off-diagonal entry $\frac{1}{2} b_j b_\ell I_2(x) > 0$, so its principal eigenvector lies strictly in the feasible nonnegative tangent cone $\{d \in \mathbb{R}_{\ge 0}^{16} : d_{i^*} = 0\}$.
3. **Unique Local Exit Drive $x_{\text{loc}}$:** The function $f(x) = I_1(x)/(x I_0(x))$ is strictly decreasing on $(0, \infty)$ with range $(0, \frac{1}{2})$. Consequently, there exists a **unique** local stability threshold $x_{\text{loc}}(r) := f^{-1}(\tau^*(r)) \in (0, \infty)$ such that:
   - $0 < x < x_{\text{loc}}(r) \implies \lambda_{\max}(H_{\text{sph}}(e_{i^*})) < 0$ ($e_{i^*}$ is a strict local maximizer on $\mathcal{S}_+$);
   - $x = x_{\text{loc}}(r) \implies \lambda_{\max}(H_{\text{sph}}(e_{i^*})) = 0$;
   - $x > x_{\text{loc}}(r) \implies \lambda_{\max}(H_{\text{sph}}(e_{i^*})) > 0$ (strictly unstable along a feasible nonnegative perturbation $d \ge 0$).
4. **Small-$b$ Asymptotic Onset Ratios ($\frac{1}{\sqrt{2}}$ vs. $\frac{1}{\sqrt{3}}$):** Expanding the block eigenvalues through $O(x^4)$,
   $$\mu_j(x) = \frac{x^2}{2}(r_j^2 - 1) + \frac{x^4}{16}(2 r_j^2 - 1) + O(x^6) \qquad (j \in \mathcal{U}(i^*)),$$
   $$\mu_{j\ell}^+(x) = \frac{x^2}{2}(r^2 - 1) + \frac{x^4}{16}(3 r^2 - 1) + O(x^6) \qquad (\{j, \ell\} \in \mathcal{P}(i^*),\; r_j = r_\ell = r).$$
   Thus the $O(x^4)$ destabilization coefficient turns positive at **$r_j > 1/\sqrt{2} \approx 0.7071$** for an unpaired tone versus **$r > 1/\sqrt{3} \approx 0.5774$** for an equal symmetric resonant pair (both yielding exact $\tau = 1/4$ and $x_{\text{loc}} = f^{-1}(1/4) \approx 3.325848$, or $-10.89\text{ dBm}$, in the full Bessel model). In the near-tie limit $r \uparrow 1$, $x_{\text{loc}}^{\text{unp}} \sim 2\sqrt{2}\sqrt{1 - r^2}$ while $x_{\text{loc}}^{\text{sym}} \sim 2\sqrt{1 - r^2}$ ($-3.01\text{ dB}$ earlier in RF power); in the high-selectivity limit $r \downarrow 0$, $x_{\text{loc}}^{\text{unp}} \sim 2/r^2$ while $x_{\text{loc}}^{\text{sym}} \sim 1/r^2$ ($-6.02\text{ dB}$ earlier).

### Complete Proof of Theorem A
**Step 1 (Exact Harmonic Evaluation via Jacobi–Anger).** Differentiating $F(u)$ under the integral sign at $u = e_{i^*}$ (where $\sum_m b_m u_m \cos(k_m t) = x\cos(k_{i^*} t)$) gives
$$(\nabla F(e_{i^*}))_j = b_j\,\mathbb{E}_t\big[\cos(k_j t)\,e^{x\cos(k_{i^*} t)}\big], \qquad (\nabla^2 F(e_{i^*}))_{j\ell} = b_j b_\ell\,\mathbb{E}_t\big[\cos(k_j t)\cos(k_\ell t)\,e^{x\cos(k_{i^*} t)}\big].$$
By the uniformly convergent Jacobi–Anger expansion $e^{x\cos(k_{i^*} t)} = \sum_{m=-\infty}^{\infty} I_{|m|}(x)\,e^{i m k_{i^*} t}$, for every integer frequency $q \in \mathbb{Z}$,
$$\mathbb{E}_t\big[\cos(q t)\,e^{x\cos(k_{i^*} t)}\big] = \begin{cases} I_{|m|}(x), & \text{if } q = m k_{i^*} \text{ for some } m \in \mathbb{Z}, \\ 0, & \text{otherwise.} \end{cases}$$
- *Gradient:* For $j \in \{0, \dots, 15\}$, $1457 \le k_j, k_{i^*} \le 1472$, so $0 < k_j \le 1472 < 2914 \le 2 k_{i^*}$. Hence $k_j = m k_{i^*}$ holds iff $m = 1$ and $j = i^*$, yielding $(\nabla F(e_{i^*}))_j = x I_1(x)\delta_{j, i^*}$.
- *Off-leader Hessian ($j, \ell \in J$):* Use $\cos(k_j t)\cos(k_\ell t) = \frac{1}{2}\cos((k_j - k_\ell)t) + \frac{1}{2}\cos((k_j + k_\ell)t)$.
  - Difference frequency: $|k_j - k_\ell| = |j - \ell| \in \{0, \dots, 15\} < 1457 \le k_{i^*}$, so $k_j - k_\ell = m k_{i^*}$ iff $m = 0$ and $j = \ell$, contributing $\frac{1}{2} b_j^2 I_0(x)\delta_{j\ell}$.
  - Sum frequency: $k_j + k_\ell \in [2914, 2944]$, whereas $1 \cdot k_{i^*} \le 1472 < 2914$ and $3 \cdot k_{i^*} \ge 4371 > 2944$. Hence $k_j + k_\ell = m k_{i^*}$ iff $m = 2$, i.e. $k_j + k_\ell = 2 k_{i^*} \iff j + \ell = 2 i^*$. Because $j, \ell \neq i^*$, this forces $j \neq \ell$ and contributes $\frac{1}{2} b_j b_\ell I_2(x)\mathbf{1}_{\{j+\ell=2i^*\}}$.

**Step 2 (Spherical Curvature and Constrained Feasibility).** Along any unit-sphere curve $u(t) = \sqrt{1 - t^2\|d\|_2^2}\,e_{i^*} + t d$ with $d \in \mathbb{R}_{\ge 0}^{16}$, $d_{i^*} = 0$, Taylor's theorem gives $u(t) = e_{i^*} + td - \frac{t^2}{2}\|d\|_2^2 e_{i^*} + O(t^3)$ and (since $d^\top \nabla F(e_{i^*}) = 0$)
$$F(u(t)) = F(e_{i^*}) + \frac{t^2}{2}\,d_J^\top \big(\nabla^2_\perp F(e_{i^*}) - x I_1(x) I_J\big) d_J + O(t^3).$$
Every $j \in J$ has at most one reflection $\ell = 2i^* - j \in J$, so $H_{\text{sph}}(e_{i^*})$ is block-diagonal with $1 \times 1$ blocks on $\mathcal{U}(i^*)$ and $2 \times 2$ blocks on $\mathcal{P}(i^*)$. For each $\{j, \ell\} \in \mathcal{P}(i^*)$, the off-diagonal entry $\frac{1}{2} b_j b_\ell I_2(x) > 0$, so by Perron–Frobenius its principal eigenvector $(d_j, d_\ell)^\top$ satisfies $d_j > 0, d_\ell > 0$, confirming that nonnegativity $u \ge 0$ never blocks the unstable mode.

**Step 3 (Exact Eigenvalue Thresholds and Monotonicity of $f(x)$).** Using the Bessel recurrence $I_2(x) = I_0(x) - \frac{2}{x}I_1(x) = I_0(x)(1 - 2f(x))$, normalize each $2 \times 2$ block by $x^2 I_0(x) > 0$:
$$\widetilde{H}_{j\ell}(x) := \frac{1}{x^2 I_0(x)} H_{j\ell}(x) = \begin{pmatrix} \frac{1}{2} a_j - f(x) & \frac{1}{2}\sqrt{a_j a_\ell}(1 - 2 f(x)) \\ \frac{1}{2}\sqrt{a_j a_\ell}(1 - 2 f(x)) & \frac{1}{2} a_\ell - f(x) \end{pmatrix}.$$
Direct expansion yields the exact determinant
$$\det \widetilde{H}_{j\ell}(x) = \left(\frac{a_j}{2} - f\right)\left(\frac{a_\ell}{2} - f\right) - \frac{a_j a_\ell}{4}(1 - 2f)^2 = f \cdot \left[(1 - a_j a_\ell)f - \frac{a_j + a_\ell - 2 a_j a_\ell}{2}\right].$$
Let $\tau_{j\ell} := \frac{a_j + a_\ell - 2 a_j a_\ell}{2(1 - a_j a_\ell)}$. Since $a_j, a_\ell \in (0, 1)$,
$$\tau_{j\ell} - \frac{a_j}{2} = \frac{a_\ell(1 - a_j)^2}{2(1 - a_j a_\ell)} > 0, \qquad \tau_{j\ell} - \frac{a_\ell}{2} = \frac{a_j(1 - a_\ell)^2}{2(1 - a_j a_\ell)} > 0, \qquad \frac{1}{2} - \tau_{j\ell} = \frac{(1 - a_j)(1 - a_\ell)}{2(1 - a_j a_\ell)} > 0.$$
Because $\tau_{j\ell} > \frac{1}{2}\max(a_j, a_\ell)$, whenever $f(x) \ge \tau_{j\ell}$ both diagonal entries $\frac{a_j}{2} - f(x)$ and $\frac{a_\ell}{2} - f(x)$ of $\widetilde{H}_{j\ell}(x)$ are strictly negative, ruling out two positive eigenvalues by Sylvester's criterion. Hence $\widetilde{H}_{j\ell}(x) \prec 0 \iff f(x) > \tau_{j\ell}$, $\lambda_{\max}(\widetilde{H}_{j\ell}(x)) = 0 \iff f(x) = \tau_{j\ell}$, and $\lambda_{\max}(\widetilde{H}_{j\ell}(x)) > 0 \iff f(x) < \tau_{j\ell}$. For unpaired $j \in \mathcal{U}(i^*)$, $\mu_j(x) = x^2 I_0(x)(\frac{a_j}{2} - f(x)) < 0 \iff f(x) > \frac{a_j}{2}$.

To prove $f'(x) < 0$ for all $x > 0$ self-containedly, differentiate $f(x) = \frac{I_1(x)}{x I_0(x)}$ using $I_0' = I_1$ and $I_1' = I_0 - \frac{1}{x}I_1$:
$$f'(x) = \frac{I_0(x)^2 - \frac{2}{x}I_0(x)I_1(x) - I_1(x)^2}{x I_0(x)^2} = -\frac{I_1(x)^2 - I_0(x)I_2(x)}{x I_0(x)^2}.$$
By the Cauchy product of power series and Chu–Vandermonde identities $\sum_{m=0}^k \binom{k}{m}\binom{k+2}{m+1} = \binom{2k+2}{k+1}$ and $\sum_{m=0}^k \binom{k}{m}\binom{k+2}{m} = \binom{2k+2}{k}$,
$$I_1(x)^2 - I_0(x)I_2(x) = \sum_{k=0}^{\infty}\frac{(x/2)^{2k+2}}{k!(k+2)!}\left[\binom{2k+2}{k+1} - \binom{2k+2}{k}\right] = \sum_{k=0}^{\infty}\frac{(2k+2)!}{k!(k+1)!(k+2)!(k+2)!}\left(\frac{x}{2}\right)^{2k+2} > 0$$
for all $x > 0$. Thus $f'(x) < 0$ strictly, $f(0^+) = \frac{1}{2}$, and $\lim_{x\to\infty} f(x) = 0$ (since $f(x) \sim 1/x$), establishing uniqueness of $x_{\text{loc}}(r) = f^{-1}(\tau^*(r))$.

**Step 4 (Asymptotics).** Substituting $I_0(x) = 1 + \frac{x^2}{4} + O(x^4)$, $x I_1(x) = \frac{x^2}{2} + \frac{x^4}{16} + O(x^6)$, and $I_2(x) = \frac{x^2}{8} + O(x^4)$ directly yields $\mu_j(x) = \frac{x^2}{2}(r_j^2 - 1) + \frac{x^4}{16}(2r_j^2 - 1) + O(x^6)$ and, for $r_j = r_\ell = r$, $\mu_{j\ell}^+(x) = \frac{1}{2} x^2 r^2(I_0(x) + I_2(x)) - x I_1(x) = \frac{x^2}{2}(r^2 - 1) + \frac{x^4}{16}(3r^2 - 1) + O(x^6)$. Near $r \uparrow 1$, $f(x) = \frac{1}{2} - \frac{x^2}{16} + O(x^4)$ gives $\frac{x^2}{16} \sim \frac{1-r^2}{2}$ (unpaired) vs. $\frac{x^2}{16} \sim \frac{1-r^2}{2(1+r^2)} \sim \frac{1-r^2}{4}$ (symmetric pair). As $r \downarrow 0$, $f(x) \sim \frac{1}{x}$ gives $x_{\text{loc}}^{\text{unp}} \sim 2/r^2$ vs. $x_{\text{loc}}^{\text{sym}} \sim (1+r^2)/r^2 \sim 1/r^2$. $\square$

*(Edge case: if $b_{(1)} = b_{(2)}$, then $\tau^*(r) = 1/2$ and $x_{\text{loc}} = 0$, correctly indicating $e_{i^*}$ is unstable at every $x > 0$.)*

---

## 3. Theorem B: Exact Global Low-Drive Uniqueness Bounds ($S_{\text{low}}$) and Global Basin Attraction

To guarantee **global** single-tone optimality $F(u) < F(e_{i^*})$ over the entire nonnegative sphere $\mathcal{S}_+ \setminus \{e_{i^*}\}$ — including distant multitone basins that local curvature cannot see — we introduce the smooth convex function
$$g(y) := I_0(\sqrt{y}) = \sum_{n=0}^{\infty} \frac{y^n}{4^n (n!)^2}, \qquad y \ge 0.$$
Every derivative $g^{(k)}(y) = \frac{I_k(\sqrt{y})}{(2\sqrt{y})^k}$ is strictly positive and strictly increasing on $(0, \infty)$, with $g'(y) = \frac{I_1(\sqrt{y})}{2\sqrt{y}}$ and $g''(y) = \frac{I_2(\sqrt{y})}{4y}$. Define the **exact secant-curvature kernel**
$$h(y;\, y_0) := \begin{cases} \dfrac{g(y) - g(y_0) - g'(y_0)(y - y_0)}{(y - y_0)^2} = \displaystyle\int_0^1 (1 - s)\,g''\big((1-s)y_0 + s y\big)\,ds, & y \neq y_0, \\[8pt] \dfrac{1}{2} g''(y_0) = \dfrac{I_2(\sqrt{y_0})}{8 y_0}, & y = y_0. \end{cases}$$
Because $g'''(t) > 0$ for all $t > 0$, **$h(y; y_0)$ is strictly positive and strictly increasing in both $y \ge 0$ and $y_0 \ge 0$**. At $y = S^2$ and $y_0 = b_{(1)}^2$ ($S^2 - b_{(1)}^2 = S_\perp^2 > 0$), this evaluates in closed form to
$$h(S^2;\, b_{(1)}^2) = \frac{I_0(S) - I_0(b_{(1)}) - \frac{I_1(b_{(1)})}{2 b_{(1)}} S_\perp^2}{S_\perp^4}.$$

### 3.1 Theorem B1 (Closed-Form Global Low-Drive Uniqueness Bound)
*Let $b \in \mathbb{R}_{>0}^{16}$ have unique strongest tone $b_{(1)} > b_{(2)}$, drive norm $S = \|b\|_2 < 196$, $S_\perp = \sqrt{S^2 - b_{(1)}^2}$, and let $\kappa_{\text{sym}} := \mathbf{1}_{\{1 \le i^* \le 14\}} \in \{0, 1\}$. Define*
$$Q_{\text{simp}}(b) := (2 + 2\kappa_{\text{sym}})\, b_{(1)}^2 b_{(2)}^2 + t^*\big(S_\perp^2 - t^*\big), \qquad t^* := \min\!\left(b_{(2)}^2,\; \frac{S_\perp^2}{2}\right).$$
*If*
$$\boxed{h(S^2;\, b_{(1)}^2)\,Q_{\text{simp}}(b) + \delta_{\text{unbal}}(b) < I_0(b_{(1)}) - I_0(b_{(2)}),}$$
*then $F(u) < F(e_{i^*}) = I_0(b_{(1)})$ for **every** $u \in \mathcal{S}_+ \setminus \{e_{i^*}\}$. That is, $e_{i^*}$ is the **unique global maximizer** of the exact continuous-time WPT objective $F(u)$ (and of $L(u)$ and $P_{\text{dc}}(u)$).*

*(Elementary Bessel-free sufficient corollary: since $I_0(b_{(1)}) - I_0(b_{(2)}) \ge \frac{1}{4}(b_{(1)}^2 - b_{(2)}^2)$ and $h(S^2; b_{(1)}^2) \le \frac{1}{2}g''(S^2) = \frac{I_2(S)}{8 S^2} \le \frac{1}{64} e^{S^2/12}$ — proved term-by-term from $(m+2)! \ge 2 \cdot 3^m$ for all $m \ge 0$ — the purely algebraic condition $\frac{1}{64} e^{S^2/12} Q_{\text{simp}}(b) + \delta_{\text{unbal}}(b) < \frac{1}{4}(b_{(1)}^2 - b_{(2)}^2)$ also suffices.)*

**Proof of Theorem B1.** Fix any $u \in \mathcal{S}_+ \setminus \{e_{i^*}\}$, so $\rho = \|u_\perp\|_2 \in (0, 1]$ and $a_{i^*} = b_{(1)}\sqrt{1 - \rho^2}$. Set $W(\phi) := \sum_{j \neq i^*} a_j e^{i(j - i^*)\phi}$ and $Y(\phi) := |Z(\phi)|^2 = |a_{i^*} + W(\phi)|^2$. By Cauchy–Schwarz,
$$|W(\phi)| \le \|a_\perp\|_1 \le S_\perp \rho, \qquad |Z(\phi)| \le b_{(1)}\sqrt{1 - \rho^2} + S_\perp \rho \le S \implies Y(\phi) \in [0, S^2].$$
Let $\bar{y} := \mathbb{E}_\phi[Y] = \|a\|_2^2 = b_{(1)}^2(1 - \rho^2) + \|a_\perp\|_2^2$. Since $\|a_\perp\|_2^2 \le b_{(2)}^2 \rho^2$, we have $\bar{y} \le (1 - \rho^2)b_{(1)}^2 + \rho^2 b_{(2)}^2 < b_{(1)}^2$.

1. **Mean-shift deficit:** Because $g$ is strictly increasing and strictly convex on $[0, \infty)$,
   $$g(\bar{y}) - g(b_{(1)}^2) \le g\big((1-\rho^2)b_{(1)}^2 + \rho^2 b_{(2)}^2\big) - g(b_{(1)}^2) \le (1-\rho^2)g(b_{(1)}^2) + \rho^2 g(b_{(2)}^2) - g(b_{(1)}^2) = -\big(I_0(b_{(1)}) - I_0(b_{(2)})\big)\rho^2.$$
2. **Exact variance-centered Taylor remainder:** Expanding $g(Y)$ around $\bar{y} = \mathbb{E}_\phi[Y]$ gives $g(Y) - g(\bar{y}) = g'(\bar{y})(Y - \bar{y}) + h(Y; \bar{y})(Y - \bar{y})^2$. Since $0 \le Y \le S^2$ and $0 \le \bar{y} \le b_{(1)}^2$, monotonicity of $h$ gives $h(Y; \bar{y}) \le h(S^2; b_{(1)}^2)$. Taking $\mathbb{E}_\phi[\cdot]$ cancels $g'(\bar{y})\mathbb{E}_\phi[Y - \bar{y}] = 0$ and leaves
   $$B(u) - g(\bar{y}) = \mathbb{E}_\phi[g(Y)] - g(\bar{y}) \le h(S^2;\, b_{(1)}^2)\,\operatorname{Var}_\phi(Y).$$
3. **Sharp variance bound:** Write $Y - \bar{y} = A + \widetilde{B}$ with $A := 2 a_{i^*}\operatorname{Re} W$ and $\widetilde{B} := |W|^2 - \|a_\perp\|_2^2$.
   - *Linear-harmonic variance:* Since $4(\operatorname{Re} W)^2 = 2|W|^2 + W^2 + \overline{W}^2$ and $\mathbb{E}_\phi[W^2] = \sum_{j+\ell=2i^*,\, j,\ell\neq i^*} a_j a_\ell$,
     $$\mathbb{E}_\phi[A^2] = a_{i^*}^2\left(2\|a_\perp\|_2^2 + 2\sum_{\substack{j+\ell=2i^*\\ j,\ell\neq i^*}} a_j a_\ell\right).$$
     When $i^* \in \{0, 15\}$ ($\kappa_{\text{sym}} = 0$), the resonant sum is empty ($0$). Otherwise ($\kappa_{\text{sym}} = 1$), AM–GM gives $2 a_j a_\ell \le a_j^2 + a_\ell^2$ on every disjoint pair $\{j, \ell\} \in \mathcal{P}(i^*)$, so $\sum_{j+\ell=2i^*} a_j a_\ell \le \|a_\perp\|_2^2$. Thus in all cases,
     $$\mathbb{E}_\phi[A^2] \le (2 + 2\kappa_{\text{sym}})\, b_{(1)}^2 b_{(2)}^2 (1 - \rho^2)\rho^2 =: c_0 (1 - \rho^2)\rho^2.$$
   - *Envelope-intensity variance:* Since $0 \le |W(\phi)|^2 \le S_\perp^2 \rho^2$ everywhere, $\mathbb{E}_\phi[|W|^4] \le S_\perp^2 \rho^2 \|a_\perp\|_2^2$. Setting $t := \|a_\perp\|_2^2 / \rho^2 \in [0, b_{(2)}^2]$ (with $b_{(2)}^2 \le S_\perp^2$),
     $$\mathbb{E}_\phi[\widetilde{B}^2] = \mathbb{E}_\phi[|W|^4] - \|a_\perp\|_2^4 \le \rho^4\, t(S_\perp^2 - t) \le \rho^4\, t^*(S_\perp^2 - t^*) =: c_2 \rho^4, \qquad t^* = \min\!\left(b_{(2)}^2,\, \frac{S_\perp^2}{2}\right).$$
   - *Combining via Minkowski and Cauchy–Schwarz:*
     $$\operatorname{Var}_\phi(Y) \le \left(\sqrt{\mathbb{E}[A^2]} + \sqrt{\mathbb{E}[\widetilde{B}^2]}\right)^2 \le \rho^2\left(\sqrt{c_0}\sqrt{1 - \rho^2} + \sqrt{c_2}\,\rho\right)^2 \le \rho^2(c_0 + c_2) = Q_{\text{simp}}(b)\,\rho^2.$$
4. **Combine with Lemma 1:** For every $\rho \in (0, 1]$,
   $$F(u) - F(e_{i^*}) = \big(g(\bar{y}) - g(b_{(1)}^2)\big) + \big(B(u) - g(\bar{y})\big) + R_{\text{unbal}}(u) \le \rho^2\Big[-\big(I_0(b_{(1)}) - I_0(b_{(2)})\big) + h(S^2; b_{(1)}^2) Q_{\text{simp}}(b) + \delta_{\text{unbal}}(b)\Big] < 0.$$
   Hence $F(u) < F(e_{i^*})$ for all $u \in \mathcal{S}_+ \setminus \{e_{i^*}\}$. $\square$

### 3.2 Theorem B2 (Tighter Convolution-Aware $\rho$-Profile Global Bound)
Theorem B1 uses only three scalar summaries $(b_{(1)}, b_{(2)}, S)$. Using the exact tone vector $b$ (and its harmonic convolution structure) sharpens $c_0, c_1, c_2$ and tracks $\rho \in (0, 1]$ explicitly without losing rigor:

Define the off-leader squared-gain convolution $C_k := \sum_{\substack{j+\ell=k \\ j,\ell\neq i^*}} b_j^2 b_\ell^2$ ($k = 0, \dots, 30$) and the three exact channel constants:
- $c_0^{\text{conv}} := b_{(1)}^2\,\max\!\Big(\max_{j\in\mathcal{U}(i^*)} 2 b_j^2,\; \max_{\{j,\ell\}\in\mathcal{P}(i^*)} 2(b_j^2 + b_\ell^2)\Big)$ (exact spectral maximum of $2\|a_\perp\|_2^2 + 2\sum_{j+\ell=2i^*} a_j a_\ell$, since each symmetric-pair $2 \times 2$ block $2\begin{pmatrix} b_j^2 & b_j b_\ell \\ b_j b_\ell & b_\ell^2 \end{pmatrix}$ is rank-$1$ with eigenvalues $\{2(b_j^2 + b_\ell^2),\, 0\}$);
- $c_2^{\text{conv}} := \min\!\Big(t^*(S_\perp^2 - t^*),\; \max_{j,\ell \neq i^*}\big(C_{j+\ell} - b_j^2 b_\ell^2\big)\Big)$ (obtained by applying Cauchy–Schwarz per sum index $k$ in $\mathbb{E}[|W|^4] = \sum_k (\sum_{j+\ell=k} b_j b_\ell u_j u_\ell)^2 \le \sum_{j,\ell\neq i^*} C_{j+\ell} u_j^2 u_\ell^2$ and subtracting $\|a_\perp\|_2^4 = \sum_{j,\ell\neq i^*} b_j^2 b_\ell^2 u_j^2 u_\ell^2$);
- $c_1^{\text{conv}} := \min\!\Big(4 b_{(1)} K_3(b),\; 2\sqrt{c_0^{\text{conv}} c_2^{\text{conv}}}\Big)$, where $K_3(b) := \max_{m \neq i^*} b_m \sqrt{C_{i^* + m}}$ bounds $2\mathbb{E}[A\widetilde{B}] = 4 a_{i^*} \sum_{j+\ell=i^*+m,\, j,\ell,m\neq i^*} a_j a_\ell a_m \le 4 b_{(1)} K_3(b)\rho^3\sqrt{1-\rho^2}$ by two applications of Cauchy–Schwarz.

Let $\Delta := b_{(1)}^2 - b_{(2)}^2$, $M(\rho) := b_{(1)}\sqrt{1 - \rho^2} + S_\perp \rho$, $\bar{y}_{\text{hi}}(\rho) := b_{(1)}^2 - \Delta \rho^2$, and
$$q_{\text{conv}}(\rho) := c_0^{\text{conv}}(1 - \rho^2) + c_1^{\text{conv}}\rho\sqrt{1 - \rho^2} + c_2^{\text{conv}}\rho^2.$$

**Theorem B2 (Convolution-Aware Profile Bound).** *For $b \in \mathbb{R}_{>0}^{16}$ with $b_{(1)} > b_{(2)}$ and $S < 196$, if*
$$\boxed{\sup_{\rho \in (0, 1]} \left\{ h\big(M(\rho)^2;\, \bar{y}_{\text{hi}}(\rho)\big)\, q_{\text{conv}}(\rho) + \delta_{\text{unbal}}(b) - \frac{I_0(b_{(1)}) - I_0\big(\sqrt{\bar{y}_{\text{hi}}(\rho)}\big)}{\rho^2} \right\} < 0,}$$
*then $F(u) < F(e_{i^*})$ for all $u \in \mathcal{S}_+ \setminus \{e_{i^*}\}$.* (Note: because the mean-shift chord $(g(b_{(1)}^2) - g(\bar{y}_{\text{hi}}(\rho)))/\rho^2$ is strictly decreasing in $\rho$, $M(\rho)$ is concave with unique peak at $\rho^* = S_\perp/S$, and $\bar{y}_{\text{hi}}(\rho)$ is strictly decreasing, evaluating the supremum over a finite partition of $[0, 1]$ using interval upper/lower endpoints yields a 100% rigorous finite certificate; see `check_theorem_B2_rigorous` in `verify_low_drive_bounds.py`.)

### 3.3 Global Maximizer Uniqueness vs. Global Basin Attraction (Corollary B.1)
**Important Conceptual Distinction:** Global maximizer uniqueness ($F(u) < F(e_{i^*})$ on $\mathcal{S}_+ \setminus \{e_{i^*}\}$, certified by Theorems B1/B2) does **not** by itself guarantee that every local solver trajectory converges to $e_{i^*}$. Indeed, on measured link `W36` at $-14.88\text{ dBm}$ (Report 3, Section 4), $e_{i^*}$ is the unique global maximizer ($x < x_g$), yet a secondary multitone local maximum already exists and traps MRT-started ascent.

To guarantee **global trajectory attraction** of the exact normalized-gradient map $T(u) := \nabla F(u)/\|\nabla F(u)\|_2$ from **every** positive-leader start (including both MRT and uniform initialization), we prove an explicit, 4-line contraction bound:

**Corollary B.1 (Exact Global Contraction of Normalized-Gradient Ascent $T(u)$).** *For any $b \in \mathbb{R}_{>0}^{16}$ with $b_{(1)} > b_{(2)}$ and $S < 196$, define*
$$\kappa_{\text{attr}}(b) := r_{(2)}^2\big(\cosh(S) + \eta_{195}(S)\big), \qquad \eta_{195}(S) := \frac{S^{195}}{195!\,\big(1 - S^2 / (196 \cdot 197)\big)}.$$
*If $\kappa_{\text{attr}}(b) < 1$ (essentially $S < \operatorname{arccosh}(1 / r_{(2)}^2)$), then for every $u \in \mathcal{S}_+$ with $u_{i^*} > 0$,*
$$\frac{\|(T(u))_\perp\|_2}{(T(u))_{i^*}} \le \kappa_{\text{attr}}(b)\,\frac{\|u_\perp\|_2}{u_{i^*}}.$$
*Consequently, every trajectory $u^{(k+1)} = T(u^{(k)})$ initialized with $u^{(0)}_{i^*} > 0$ (in particular MRT $u_M = b/\|b\|_2$ and uniform $\mathbf{1}/4$) converges geometrically to $e_{i^*}$, and no other stationary point of $F$ exists in $\{u \in \mathcal{S}_+ : u_{i^*} > 0\}$.*

**Proof.** Fix $u \in \mathcal{S}_+$ with $u_{i^*} > 0$.
1. *Lower bound on $(\nabla F(u))_{i^*}$:* Every term in the power-series expansion of $(\nabla F(u))_{i^*} = b_{(1)}\mathbb{E}_t[\cos(k_{i^*} t)\exp(\sum_m a_m \cos(k_m t))]$ is nonnegative; keeping only the $a_{i^*}$ terms yields $(\nabla F(u))_{i^*} \ge b_{(1)} I_1(a_{i^*}) \ge \frac{1}{2} b_{(1)} a_{i^*} = \frac{1}{2} b_{(1)}^2 u_{i^*}$.
2. *Upper bound on $\|\nabla_\perp F(u)\|_2$:* Set $v_\theta(t) := a_{i^*}\cos(k_{i^*} t) + \theta \sum_{m \neq i^*} a_m \cos(k_m t)$ for $\theta \in [0, 1]$, noting $|v_\theta(t)| \le b^\top u \le S$. By Theorem A, $\mathbb{E}_t[\cos(k_j t) e^{v_0(t)}] = 0$ for all $j \neq i^*$; hence by the Fundamental Theorem of Calculus,
   $$(\nabla F(u))_j = b_j \int_0^1 \mathbb{E}_t\!\left[\cos(k_j t)\left(\sum_{m \neq i^*} a_m \cos(k_m t)\right)\big(\cosh(v_\theta(t)) + \sinh(v_\theta(t))\big)\right] d\theta.$$
   In the odd part $\sinh(v_\theta) = \sum_{q \text{ odd}} v_\theta^q / q!$, multiplying by $\cos(k_j t)\cos(k_m t)$ yields products of $q + 2$ (odd!) cosines, which are necessarily unbalanced ($p \neq q_{\text{neg}}$) and therefore have zero expectation for all odd $q \le 193$ (since unbalanced survival requires $q + 2 \ge 197$). Thus $\sinh(v_\theta)$ may be replaced by $\sinh_{\ge 195}(v_\theta) := \sum_{q \ge 195,\text{ odd}} v_\theta^q / q!$, whose magnitude is bounded by $\eta_{195}(S)$. For any unit vector $w \in \mathbb{R}^J$, letting $f(t) = \sum_{j \neq i^*} w_j b_j \cos(k_j t)$ and $g(t) = \sum_{m \neq i^*} a_m \cos(k_m t)$, Cauchy–Schwarz gives
   $$|w^\top \nabla_\perp F(u)| \le \big(\cosh(S) + \eta_{195}(S)\big)\sqrt{\mathbb{E}_t[f^2]\,\mathbb{E}_t[g^2]} \le \frac{1}{2} b_{(2)}^2\big(\cosh(S) + \eta_{195}(S)\big)\|u_\perp\|_2,$$
   since $\mathbb{E}_t[f^2] = \frac{1}{2}\sum_{j \neq i^*} w_j^2 b_j^2 \le \frac{1}{2} b_{(2)}^2$ and $\mathbb{E}_t[g^2] = \frac{1}{2}\sum_{m \neq i^*} b_m^2 u_m^2 \le \frac{1}{2} b_{(2)}^2 \|u_\perp\|_2^2$. Taking $\sup_{\|w\|_2=1}$ and dividing by $(\nabla F(u))_{i^*} \ge \frac{1}{2} b_{(1)}^2 u_{i^*}$ yields the claimed contraction. $\square$

---

## 4. Proposition C: 4th-Order Tug-of-War ($J_4$) & Unification of the Three Regimes

Consider the 4th-order balanced truncation of $F(u)$ on $\mathcal{S}_+$:
$$J_4(u) := 1 + \frac{1}{4}\sum_{j=0}^{15} b_j^2 u_j^2 + \frac{1}{64}\|(b \odot u) * (b \odot u)\|_2^2.$$
Expanding $\|a * a\|_2^2 = \sum_{j+\ell=m+n} a_j a_\ell a_m a_n$ cleanly separates non-resonant self/pairwise energy from **4th-order additive harmonic resonance**:
$$J_4(u) = 1 + \frac{1}{4}\|a\|_2^2 + \frac{1}{64}\Big(2\|a\|_2^4 - \|a\|_4^4\Big) + \frac{1}{64}\mathcal{R}_4(a), \qquad \mathcal{R}_4(a) := \sum_{\substack{j+\ell = m+n \\ \{j,\ell\} \neq \{m,n\}}} a_j a_\ell a_m a_n \ge 0.$$
Every term in $\mathcal{R}_4(a)$ is either a **3-tone equally spaced triple** ($2k_q = k_p + k_r$, contributing $4 a_p a_q^2 a_r$, i.e. $\frac{1}{16} a_p a_q^2 a_r$ in $J_4$) or a **4-tone equal-sum quartet** ($k_p + k_s = k_q + k_r$, contributing $8 a_p a_q a_r a_s$).

### Statement of Proposition C (Resonance-Driven Bifurcation & Three-Regime Unification)
1. **Absence of Resonance $\implies$ Continuous 2nd-Order Transition ($x_g = x_{\text{loc}}$):** On any two-tone support $\{i^*, j\}$ (where $\mathcal{R}_4 \equiv 0$), writing $s = u_j^2 \in [0, 1]$ and $r = b_j / b_{i^*} \in (0, 1)$,
   $$J_4(s) - J_4(0) = \left[\frac{x^2}{4}(r^2 - 1) + \frac{x^4}{32}(2 r^2 - 1)\right] s + \frac{x^4}{64}\big(1 - 4 r^2 + r^4\big) s^2.$$
   Whenever $r \in (1/\sqrt{2}, 1)$, the quadratic coefficient satisfies $1 - 4 r^2 + r^4 < -3/4 < 0$, so $J_4(s)$ is strictly concave in $s \in [0, 1]$: its unique global maximizer departs $s = 0$ **continuously** at $x_g^{(4)} = x_{\text{loc}}^{(4)} = \sqrt{8(1-r^2)/(2r^2 - 1)}$ with no barrier and no multi-basin coexistence. (For $r \le 1/\sqrt{2}$, $J_4(s) < J_4(0)$ for all $s \in (0, 1]$. In the full balanced model $B$, $\log B(s) = \log I_0(b_{i^*}\sqrt{1-s}) + \log I_0(b_j\sqrt{s})$ is likewise strictly concave in $s$ for all $x > 0$, giving $x_g = x_{\text{loc}}$ identically.)
2. **Asymmetric 3-Tone Resonance ($2k_q = k_{i^*} + k_r$, leader at endpoint) $\implies$ First-Order Jump ($x_g < x_{\text{loc}}$):** Place the leader at $i^* = 0$ with resonant triple $(0, d, 2d)$ and gains $(x, xr, xr)$ where $r^2 = 1 - \varepsilon$ ($\varepsilon > 0$). Setting $u_0 = \sqrt{1 - \rho^2}$, $u_d = \rho\cos\theta$, $u_{2d} = \rho\sin\theta$, the triple resonance contributes $\frac{1}{16} a_0 a_d^2 a_{2d} = +\frac{x^4 r^3}{16}\cos^2\theta\sin\theta\,\rho^3\sqrt{1-\rho^2}$, yielding a Landau-type cubic energy expansion:
   $$J_4(u) - J_4(e_0) = A_2(x)\,\rho^2 + A_3(x, \theta)\,\rho^3\sqrt{1-\rho^2} + A_4(x, \theta)\,\rho^4, \qquad A_3(x, \theta) > 0.$$
   In the near-tie scaling $P := x^2 / (8\varepsilon)$ (where $P_{\text{loc}} = 1$), exact algebraic reduction gives
   $$\frac{32\big(J_4(u) - J_4(e_0)\big)}{x^4} = \rho^2\Big[(1 - \rho^2) + 2\rho\sqrt{1-\rho^2}\cos^2\theta\sin\theta + \rho^2\cos^2\theta\sin^2\theta - \frac{1}{P}\Big] + O(\varepsilon).$$
   Maximizing the bracket over $(\rho, \theta) \in (0,1)\times(0,\pi/2)$ yields $C_* = 1.15883360$, so the **global switch occurs strictly before local instability** at
   $$P_g = \frac{1}{C_*} = \mathbf{0.86293666} < 1 = P_{\text{loc}} \qquad (\mathbf{-0.6402\text{ dB}\text{ earlier}}),$$
   jumping $\rho^2 = \mathbf{14.60\%}$ of transmit power discontinuously off $e_0$ (with $64.31\%$ of the off-leader power on the middle tone $d$). For all $P \in (P_g, 1)$, $e_0$ remains a strict local maximum ($A_2 < 0$) while a strictly superior multitone maximum coexists across an energy barrier—generating the **Regime II multi-basin trap window $(x_g, x_{\text{loc}})$**.
3. **Symmetric Centered Resonance ($j + \ell = 2 i^*$, leader at center) $\implies$ Direct Downshift of $x_{\text{loc}}$:** When $i^*$ sits at the midpoint of $(i^*-d, i^*, i^*+d)$, the resonance $\frac{1}{16} a_{i^*-d} a_{i^*}^2 a_{i^*+d} = \frac{x^4 r^2}{16}\rho^2(1-\rho^2)\cos\theta\sin\theta$ enters at **$O(\rho^2)$** rather than $O(\rho^3)$, directly lowering $x_{\text{loc}}$ itself (shifting the quartic onset from $1/\sqrt{2}$ to $1/\sqrt{3}$, i.e. $-3.01\text{ to }-6.02\text{ dB}$ in RF power).
4. **Unified Three-Regime Geometry:** Across increasing drive $S = \|b\|_2$, the exact objective $F(u)$ undergoes one continuous geometric transition:
   - **Regime I (Low Drive, $S < S_{\text{low}}$; Theorems A & B):** Quadratic average-power term $\frac{1}{4}\sum_j b_j^2 u_j^2$ dominates $\implies$ unique single-tone global maximizer $e_{i^*}$ (and global contraction of $T(u)$ below $S_{\text{attr}}$).
   - **Regime II (Intermediate Transition Band, $x_g \le x \lesssim x_{\text{high}}^{\text{R6}}$, roughly $-20$ to $-10\text{ dBm}$; Proposition C & Reports 3–5):** Quadratic energy $\frac{1}{4}\|a\|_2^2$ and 4th-order additive resonance $\frac{1}{64}\|a * a\|_2^2$ compete on equal footing $\implies$ first-order jumps ($x_g < x_{\text{loc}}$) and coexisting strict local maxima (1-tone, resonant-pair/triple, and MRT-like basins; e.g., Case B, Case D, Case E, `A12`, `W13`, `W23`, Report 5 7-path).
   - **Regime III (High Drive, $S \ge S_{\text{high}}^{\text{R6}}$ and Report 6 certified box regime $p_{\max} \ge -5\text{ dBm}$):** All-order exponential concentration around the coherent spike $t = 0$ makes $L(u) = \log F(u) \sim b^\top u - \frac{1}{2}\log(2\pi \sum_j k_j^2 b_j u_j)$ asymptotically linear in $u$. The Report 6 continuous-time box contraction test $[M(h) - g(l)g(l)^\top]v < m v$ (whose sharp interior spectral limit is $\rho_{\text{R6}}(u^*) := \rho(M(u^*) - g(u^*)g(u^*)^\top)/\mu(u^*) < 1$) certifies global uniqueness and convergence from both MRT and uniform starts (144/144 upper simulated cases at $-5, -3, 0\text{ dBm}$ and 30/30 upper pilots).

---

## 5. Verified Numerical Results & Plot-Ready Phase-Diagram Data

All numbers below were generated and cross-checked by [`verify_low_drive_bounds.py`](file:///C:/Users/happy/.gemini/antigravity/scratch/wpt-report3-readable/verify_low_drive_bounds.py) using **un-aliased adaptive envelope quadrature ($M = 128$ for $S \le 10$, $M = 256$ for $S > 10$)** and a fine $2\%$ downward scan (`xc /= 1.02`) for $x_{\text{high}}^{\text{R6}}$, with **zero assertion failures**:
- **Theorem A Direct Continuous-Time RF Quadrature ($Q = 20{,}000$) & Finite-Difference Check:**
  - Case E native ($i^* = 0, x = 4.2279$): $|F_{\text{quad}} - I_0(x)| = 8.70 \times 10^{-14}$, $\|H_{\text{sph}}^{\text{quad}} - H_{\text{sph}}^{\text{Bessel}}\|_\infty = 6.39 \times 10^{-13}$, FD rel.\ err $= 5.76 \times 10^{-7}$, $\lambda_{\max} = -1.83845 < 0$ (strictly stable, $x_{\text{loc}} = 4.41751$).
  - Report 5 native ($i^* = 0, x = 2.8250$): $|F_{\text{quad}} - I_0(x)| = 7.37 \times 10^{-14}$, $\|H_{\text{sph}}^{\text{quad}} - H_{\text{sph}}^{\text{Bessel}}\|_\infty = 1.43 \times 10^{-13}$, FD rel.\ err $= 4.13 \times 10^{-7}$, $\lambda_{\max} = +0.26107 > 0$ (just above $x_{\text{loc}} = 2.71693$).
  - Centered resonant ($i^* = 7, x = 2.0000$, asymmetric symmetric pair $(6,8)$ & equal pair $(4,10)$): $|F_{\text{quad}} - I_0(x)| = 1.78 \times 10^{-15}$, $\|H_{\text{sph}}^{\text{quad}} - H_{\text{sph}}^{\text{Bessel}}\|_\infty = 2.38 \times 10^{-14}$, FD rel.\ err $= 2.21 \times 10^{-7}$, $\lambda_{\max} = +0.67067 > 0$ ($x_{\text{loc}} = 1.52370$).
- **Theorem B1/B2 & Corollary B.1 Adversarial Stress Test ($M \ge 128$):** **0 violations across 250 random & planted-resonance channels (6,000 unit-sphere tests)** evaluated at $0.999\,x_{\text{B2}}$ and $0.999\,x_{\text{attr}}$: $\max(\log B(u) - \log I_0(b_{(1)})) = -2.109 \times 10^{-5} < 0$ and $\max(\text{contraction excess}) = -9.056 \times 10^{-3} \le 0$.
- **Case B Reference Crossover ($M = 128$):** Exact 4-tone quartet $\{0, 5, 10, 15\}$ vs.\ MRT-ascent crossover at $x_{\text{cross}} = 2.04092$ ($p_{\max} = -15.127\text{ dBm}$, $S = 5.6035$).

### 5.1 Table 1 — Concrete Benchmark Channels (Regime I, II, III Thresholds; Un-Aliased $M = 128/256$)

| Channel Profile | $i^*$ | $r_{(2)}$ | $\|r\|_2$ | $x_{\text{attr}}$ (dBm / $S$) | $x_{\text{B1}}$ (dBm / $S$) | $x_{\text{B2}}$ (dBm / $S$) | Actual $x_g$ (dBm / $S$) | Exact $x_{\text{loc}}$ (dBm / $S$) | $x_{\text{high}}^{\text{R6}}$ (dBm / $S$) | Native Operating Point |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Case D** | $0$ | $0.9992$ | $3.0644$ | $0.018$ ($-56.17$ / $0.06$) | $0.051$ ($-47.14$ / $0.16$) | $0.060$ ($-45.74$ / $0.18$) | $0.111$ ($-40.41$ / $0.34$) | $0.111$ ($-40.41$ / $0.34$) | $2.358$ ($-13.87$ / $7.23$) | $x = 1.300$ ($-19.04\text{ dBm}$, Regime II) |
| **Case E** | $0$ | $0.6304$ | $1.8210$ | $0.864$ ($-22.59$ / $1.57$) | $2.174$ ($-14.58$ / $3.96$) | $2.579$ ($-13.10$ / $4.70$) | $4.153$ ($-8.96$ / $7.56$) | $4.418$ ($-8.42$ / $8.04$) | $4.762$ ($-7.77$ / $8.67$) | $x = 4.228$ ($-8.80\text{ dBm}$, in $(x_g, x_{\text{loc}})$!) |
| **Report 5 (7-path)** | $0$ | $0.7610$ | $2.1065$ | $0.542$ ($-26.64$ / $1.14$) | $1.428$ ($-18.23$ / $3.01$) | $1.624$ ($-17.11$ / $3.42$) | $2.677$ ($-12.77$ / $5.64$) | $2.717$ ($-12.64$ / $5.72$) | $3.569$ ($-10.27$ / $7.52$) | $x = 2.825$ ($-12.30\text{ dBm}$, Regime II) |
| **3-tone+tail** ($r=0.75$) | $0$ | $0.7500$ | $1.9281$ | $0.611$ ($-25.60$ / $1.18$) | $1.603$ ($-17.23$ / $3.09$) | $2.029$ ($-15.18$ / $3.91$) | $2.601$ ($-13.02$ / $5.01$) | $2.833$ ($-12.28$ / $5.46$) | $4.298$ ($-8.66$ / $8.29$) | Canonical 3-tone $(1, r, r)$ + $0.35$ tail |
| **Flat-tail** ($r=0.75, i^*=0$) | $0$ | $0.7500$ | $3.0721$ | $0.383$ ($-29.65$ / $1.18$) | $1.005$ ($-21.28$ / $3.09$) | $1.014$ ($-21.21$ / $3.11$) | $1.223$ ($-19.58$ / $3.76$) | $2.833$ ($-12.28$ / $8.70$) | $2.848$ ($-12.23$ / $8.75$) | $x_{\text{B2}}$ within $1.63\text{ dB}$ of $x_g$ |
| **Flat-tail** ($r=0.75, i^*=7$) | $7$ | $0.7500$ | $3.0721$ | $0.383$ ($-29.65$ / $1.18$) | $0.931$ ($-21.95$ / $2.86$) | $0.964$ ($-21.64$ / $2.96$) | $1.138$ ($-20.20$ / $3.50$) | $1.881$ ($-15.83$ / $5.78$) | $2.249$ ($-14.28$ / $6.91$) | $x_{\text{B2}}$ within $1.44\text{ dB}$ of $x_g$ |

*Note on $x_{\text{high}}^{\text{R6}}$:* Reported $x_{\text{high}}^{\text{R6}}$ is the sharp interior spectral-contraction boundary where $\rho(M(u^*) - g(u^*)g(u^*)^\top)/\mu(u^*) < 1$ holds for all $x \ge x_{\text{high}}^{\text{R6}}$ at the full-support maximizer $u^*$ (the exact asymptotic limit of Report 6's finite-box test $[M(h) - g(l)g(l)^\top]v < m v$ as the global box tightens). At $p_{\max} \ge -5\text{ dBm}$, all links exhibit $\rho_{\text{R6}}(u^*) \in [0.04, 0.31]$ (e.g., $0.1298$ on Report 5 at $-5\text{ dBm}$), providing wide margin for Report 6's outward-rounded finite-box certification (144/144 upper simulated cases and 30/30 upper pilots).

### 5.2 Table 2 & CSV — Exact Phase-Diagram Boundary Curves vs. Runner-Up Ratio $r = b_{(2)} / b_{(1)}$

**Canonical 16-Tone Families** (sharing identical $\|r\|_2 = \sqrt{1 + 2 r^2 + 13(0.45 r)^2}$ at every $r$):
- **Edge-leader resonant-triple family (`edge`):** $i^* = 0$, $r_0 = 1$, $r_6 = r_{12} = r$, remaining 13 tones $= 0.45\,r$ (exhibits unpaired $x_{\text{loc}}^{\text{unp}}$ and strict first-order window $x_g^{\text{edge}} < x_{\text{loc}}^{\text{unp}}$ driven by $2k_6 = k_0 + k_{12}$, matching Report 5's geometry; `p_R6_edge_dBm` is strictly monotone across the entire sweep).
- **Centered-leader symmetric-pair family (`sym`):** $i^* = 7$, $r_7 = 1$, $r_6 = r_8 = r$, remaining 13 tones $= 0.45\,r$ (exhibits symmetric-resonance exit $x_{\text{loc}}^{\text{sym}} < x_{\text{loc}}^{\text{unp}}$, showing the exact $1/\sqrt{3}$ vs. $1/\sqrt{2}$ shift; note that for `sym` the secondary 3-tone $\to$ 16-tone tail-activation hump in $\rho_{\text{R6}}(u^*)$ crosses $1$ for $r \ge 0.55$, giving the smooth branch $-6.29 \to -11.78\text{ dBm}$, whereas at $r = 0.50$ that hump peaks just below $1$ at $\approx 0.990$, so $p_{\text{R6}}^{\text{sym}}$ drops to the primary exit branch $-7.26\text{ dBm}$).

```csv
r,r_norm,x_attr,p_attr_dBm,S_attr,x_B1_edge,p_B1_edge_dBm,S_B1_edge,x_B2_edge,p_B2_edge_dBm,S_B2_edge,x_B1_sym,p_B1_sym_dBm,S_B1_sym,x_B2_sym,p_B2_sym_dBm,S_B2_sym,x_g_edge,p_g_edge_dBm,S_g_edge,x_g_sym,p_g_sym_dBm,S_g_sym,x_loc_unp,p_loc_unp_dBm,S_loc_unp,x_loc_sym,p_loc_sym_dBm,S_loc_sym,x_R6_edge,p_R6_edge_dBm,S_R6_edge,x_R6_sym,p_R6_sym_dBm,S_R6_sym
0.3500,1.25199,2.2277,-14.37,2.7890,5.2778,-6.87,6.6078,8.3385,-2.90,10.4398,4.2113,-8.84,5.2724,6.4998,-5.07,8.1377,14.1048,1.66,17.6591,8.6137,-2.62,10.7842,15.8012,2.65,19.7829,8.6137,-2.62,10.7843,15.8802,2.69,19.8818,9.7890,-1.51,12.2557
0.4500,1.39215,1.6376,-17.04,2.2797,3.9021,-9.50,5.4323,5.2468,-6.93,7.3043,3.1567,-11.34,4.3945,4.2702,-8.71,5.9447,8.4060,-2.83,11.7024,5.3498,-6.76,7.4478,9.3313,-1.92,12.9906,5.3498,-6.76,7.4478,9.8005,-1.50,13.6437,6.1266,-5.58,8.5292
0.5000,1.46906,1.4046,-18.37,2.0634,3.3877,-10.73,4.9767,4.3161,-8.62,6.3406,2.7567,-12.52,4.0497,3.5767,-10.25,5.2544,6.7364,-4.76,9.8961,4.3841,-8.49,6.4405,7.4412,-3.89,10.9316,4.3841,-8.49,6.4405,8.2397,-3.01,12.1045,5.0510,-7.26,7.4202
0.5500,1.54962,1.2036,-19.71,1.8651,2.9471,-11.94,4.5669,3.6045,-10.19,5.5856,2.4116,-13.68,3.7371,3.0347,-11.68,4.7027,5.4912,-6.53,8.5093,3.6547,-10.07,5.6634,6.0358,-5.71,9.3532,3.6547,-10.07,5.6635,7.0818,-4.32,10.9741,5.6443,-6.29,8.7466
0.5774,1.59513,1.1050,-20.46,1.7626,2.7302,-12.60,4.3550,3.2801,-11.01,5.2322,2.2409,-14.32,3.5745,2.7833,-12.43,4.4398,4.9367,-7.45,7.8747,3.3253,-10.89,5.3042,5.4119,-6.66,8.6326,3.3253,-10.89,5.3043,6.5699,-4.97,10.4798,5.2848,-6.86,8.4299
0.6000,1.63331,1.0290,-21.08,1.6807,2.5622,-13.15,4.1848,3.0396,-11.67,4.9645,2.1082,-14.85,3.4433,2.5949,-13.04,4.2382,4.5322,-8.20,7.4024,3.0822,-11.55,5.0342,4.9577,-7.42,8.0975,3.0822,-11.55,5.0342,6.1990,-5.48,10.1249,5.0189,-7.31,8.1974
0.6500,1.71966,0.8762,-22.47,1.5068,2.2201,-14.40,3.8177,2.5757,-13.11,4.4293,1.8367,-16.04,3.1585,2.2259,-14.37,3.8278,3.7706,-9.80,6.4842,2.6163,-12.97,4.4992,4.1065,-9.05,7.0618,2.6163,-12.97,4.4992,5.5111,-6.50,9.4772,4.5210,-8.22,7.7747
0.7000,1.80829,0.7411,-23.93,1.3402,1.9111,-15.70,3.4558,2.1825,-14.54,3.9466,1.5897,-17.30,2.8746,1.9067,-15.72,3.4480,3.1470,-11.37,5.6908,2.2237,-14.38,4.0212,3.4143,-10.66,6.1740,2.2237,-14.38,4.0212,4.9657,-7.40,8.9794,4.1246,-9.02,7.4584
0.7071,1.82105,0.7232,-24.14,1.3170,1.8694,-15.89,3.4043,2.1311,-14.75,3.8809,1.5562,-17.48,2.8340,1.8645,-15.91,3.3954,3.0671,-11.59,5.5853,2.1725,-14.58,3.9563,3.3259,-10.89,6.0567,2.1725,-14.58,3.9563,4.8976,-7.52,8.9187,4.0750,-9.12,7.4208
0.7500,1.89889,0.6203,-25.47,1.1779,1.6273,-17.09,3.0901,1.8390,-16.03,3.4921,1.3610,-18.65,2.5845,1.6223,-17.12,3.0806,2.6196,-12.96,4.9744,1.8814,-15.83,3.5726,2.8333,-12.28,5.3801,1.8814,-15.83,3.5726,4.5272,-8.21,8.5966,3.8055,-9.72,7.2263
0.8000,1.99118,0.5104,-27.17,1.0163,1.3615,-18.64,2.7110,1.5290,-17.64,3.0446,1.1449,-20.15,2.2797,1.3607,-18.65,2.7094,2.1572,-14.65,4.2955,1.5718,-17.40,3.1298,2.3278,-13.98,4.6351,1.5718,-17.40,3.1298,4.1706,-8.92,8.3044,3.5460,-10.33,7.0606
0.8500,2.08494,0.4080,-29.11,0.8506,1.1057,-20.45,2.3053,1.2382,-19.47,2.5816,0.9348,-21.91,1.9490,1.1107,-20.41,2.3158,1.7341,-16.54,3.6155,1.2798,-19.18,2.6682,1.8683,-15.89,3.8952,1.2798,-19.18,2.6682,3.8774,-9.55,8.0841,3.3321,-10.87,6.9472
0.9000,2.17998,0.3084,-31.54,0.6722,0.8484,-22.75,1.8496,0.9503,-21.77,2.0716,0.7212,-24.16,1.5722,0.8585,-22.65,1.8716,1.3232,-18.89,2.8846,0.9878,-21.43,2.1533,1.4244,-18.25,3.1052,0.9878,-21.43,2.1533,3.6332,-10.12,7.9204,3.1533,-11.35,6.8740
0.9500,2.27614,0.2024,-35.20,0.4607,0.5649,-26.28,1.2859,0.6344,-25.28,1.4440,0.4828,-27.65,1.0989,0.5769,-26.10,1.3130,0.8796,-22.44,2.0021,0.6633,-24.89,1.5098,0.9465,-21.80,2.1545,0.6633,-24.89,1.5098,3.4271,-10.63,7.8005,3.0013,-11.78,6.8313
```

### 5.3 Table 3 & CSV — Report 5 (7-Path) Drive Sweep Across All Three Regimes (Un-Aliased $M = 128/256$)

*(Native Report 5 operating point evaluated at exact $x = 113/40 = 2.825$, $p_{\max} = -12.303275\text{ dBm}$, matching Report 5 Table 5 to all 6 decimal places: 1-tone $105.797041\text{ nW}$, MRT-opt $105.848968\text{ nW}$, leading pair $(0,10)$ $105.883508\text{ nW}$, resonant triple $(0,6,12)$ $107.358225\text{ nW}$.)*

```csv
p_max_dBm,x,S,Pdc_1tone_nW,Pdc_MRT_nW,Pdc_pair010_nW,Pdc_best_nW,MRT_loss_pct,Tone1_loss_pct,R6_ratio
-22.000000,0.925086,1.9487,1.113757,1.113757,1.113757,1.113757,0.0000,0.0000,0.8189
-20.000000,1.164614,2.4533,2.826275,2.826275,2.826275,2.826275,0.0000,0.0000,0.7371
-18.000000,1.466163,3.0885,7.203537,7.203537,7.203537,7.203537,0.0000,0.0000,0.7224
-17.110000,1.624360,3.4218,10.941188,10.941188,10.941188,10.941188,0.0000,0.0000,0.7520
-15.000000,2.071010,4.3627,29.583419,29.583419,29.583419,29.583419,0.0000,0.0000,0.8456
-13.500000,2.461400,5.1850,60.119477,60.119477,60.119477,60.119477,0.0000,0.0000,0.9368
-12.770000,2.677208,5.6396,84.884121,84.888087,84.884121,84.888087,0.0000,0.0047,1.0382
-12.640000,2.717579,5.7247,90.257142,90.549299,90.257133,90.549299,0.0000,0.3226,1.0216
-12.303275,2.825000,5.9510,105.797041,105.848968,105.883508,107.358225,1.4058,1.4542,1.5185
-11.500000,3.098719,6.5276,154.399648,179.856786,179.856786,179.856786,0.0000,14.1541,1.3711
-10.000000,3.682834,7.7580,310.875783,522.613607,522.613607,522.613607,0.0000,40.5152,0.9152
-8.000000,4.636414,9.7668,773.464532,2052.893177,2052.893177,2052.893177,0.0000,62.3232,0.4090
-5.000000,6.549108,13.7959,2815.357239,11235.999676,11235.999676,11235.999676,0.0000,74.9434,0.1298
```

### 5.4 Table 4 — Concrete Physical Regime II Landmarks for Phase-Diagram Markers (`@diagrammer`)

```json
{
  "axis_conversion": {
    "formula": "p_max_dBm = 10 * log10(10 * (0.027153 * x)^2)",
    "ticks_p_dBm_to_x": [
      {"p_dBm": -30, "x": 0.3683},
      {"p_dBm": -25, "x": 0.6549},
      {"p_dBm": -20, "x": 1.1646},
      {"p_dBm": -15, "x": 2.0710},
      {"p_dBm": -10, "x": 3.6828},
      {"p_dBm": -5,  "x": 6.5491},
      {"p_dBm": 0,   "x": 11.6462}
    ]
  },
  "regime_II_landmarks": [
    {"label": "Case D", "p_max_dBm": -19.04, "x": 1.3000, "S": 3.9838, "r2": 0.9992, "note": "Near-tie multi-basin"},
    {"label": "Case B", "p_max_dBm": -15.30, "x": 2.0000, "S": 5.4912, "r2": 1.0000, "note": "4-tone {0,5,10,15} vs MRT (crossover -15.13 dBm)"},
    {"label": "W23",    "p_max_dBm": -17.25, "x": 1.5988, "S": null,   "r2": null,   "note": "Report 4 certified MRT miss (0.34% DC; quartet 3,7,11,15)"},
    {"label": "W13",    "p_max_dBm": -15.00, "x": 2.0710, "S": null,   "r2": null,   "note": "Report 3 proven x_g < x_loc = 2.1194 (-14.80 dBm)"},
    {"label": "A12",    "p_max_dBm": -13.75, "x": 2.3914, "S": null,   "r2": null,   "note": "Report 4 certified MRT miss (2.26% DC; pair 1,15)"},
    {"label": "7-path (R5)", "p_max_dBm": -12.30, "x": 2.8250, "S": 5.9510, "r2": 0.7610, "note": "Report 5 triple (0,6,12) beats MRT & leading pair (>1.37% DC)"},
    {"label": "Case E", "p_max_dBm": -8.80,  "x": 4.2279, "S": 7.6988, "r2": 0.6304, "note": "Strictly inside own (x_g, x_loc) = (-8.96, -8.42 dBm)"}
  ],
  "report6_certified_region": {
    "p_max_dBm_min": -5.0,
    "simulated_passed": "144/144 (-5, -3, 0 dBm)",
    "pilots_passed": "30/30 (-5, -3, 0 dBm)"
  }
}
```
