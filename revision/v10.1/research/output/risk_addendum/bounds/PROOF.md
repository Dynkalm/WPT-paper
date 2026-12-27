# When the strongest tone is the only local maximum

## What this decides

The test below uses only the ordered channel magnitudes and input power. A pass settles both the waveform selection and the reliability of exact local ascent. For the stated RF model the strongest tone is the **only local maximum**, hence the unique global maximum. The exact normalized-gradient iteration tends to it from every feasible nonzero start carrying positive amplitude on that frequency. This includes both MRT and equal power.

An inconclusive test says nothing about the number or competitiveness of other maxima. The theorem concerns the exact iteration. It cannot ensure that a finite implementation runs long enough or avoids a numerically invariant axis. On a pass there is no reason to run a solver at all. Transmit the strongest tone directly. The result complements the earlier weak-drive result, which excluded better global allocations but did not by itself exclude inferior local maxima or settle the convergence of all starts carrying the leader.

## Model and sufficient test

The model is
\[
 F(u)=\mathbb E_t e^{x\sum_{j=0}^{15}r_j u_j\cos((1457+j)t)},\qquad
 u\ge0,\quad \|u\|_2\le1,\quad 0<r_j\le1,\quad r_i=1.
\]
All angular expectations use the uniform full period. The strongest tone \(i\) is unique, the tones are phase aligned, and \(x=\sqrt{100p_{\max}}/0.027153\) for the average RF ceiling \(p_{\max}\) in watts. The physical DC output increases with \(F\). Define
\[
 q_j=r_j^2,\quad \delta_j=1-q_j,\quad R=\|r\|_2,\quad S=xR\le47,\quad
 A=x^2/4>0,\quad f(y)=\sum_{n=0}^{98}\frac{(Ay)^n}{(n!)^2}.
\]
For each lag \(d>0\), use all in-band pairs \(k=j+d\). Define
\[
 e_{jk}=\frac{q_jq_k}{\delta_j+\delta_k},\qquad
 m_{jk}=\begin{cases}1,& i\in\{j,k\},\\2,&\text{otherwise},\end{cases}
\]
\[
 C=\sqrt{\left(\max_d\sum_{k=j+d}e_{jk}\right)
              \left(\max_d\sum_{k=j+d}m_{jk}^2 e_{jk}\right)},\quad
 H=\max_{j\ne i} q_j/\delta_j,\qquad
 \epsilon=H\,\frac{47^{195}}{195!(1-47/196)} .
\]
The scalar multiplying \(H\) is less than \(5.82\times 10^{-38}\). It accounts for the exact passband model on this grid.

**Sufficient condition.** The conclusions above hold if
\[
 \boxed{C\,\frac{f'(R^2)-f'(1)}{A(R^2-1)}+\epsilon<1.}
\]
The gain term involves only 120 pairs grouped in 15 lags. The second factor is a polynomial with 97 positive terms. For each fixed shape this test passes on a lower interval of powers whenever it passes at its upper endpoint. The test permits a known shape to be assessed once offline. It has no unknown optimizing allocation, no angle integral and no local search.

## Proof

**1. A directional comparison.** Write \(g=\nabla F\). Radial increase implies that every local maximum is on the unit sphere. Indeed, along any nonzero feasible direction the objective is strictly convex in its amplitude and has derivative zero at the origin. Write
\[
 t=\sum_{j\ne i}u_j^2,\quad D=\sum_j\delta_j u_j^2,\quad
 Z(\theta)=\sum_{j\ne i} r_j u_j e^{\mathrm i(j-i)\theta},\qquad
 Y=|u_i+Z|^2,\quad W=|Z|^2+u_i\operatorname{Re} Z .
\]
Here \(t\) denotes the power off the leader, separate from the RF phase. We have \(\mathbb EY=1-D\), \(\mathbb EW=t-D\). Put \(\mu_0=2\mathbb E f'(Y)\ge2A\).

Through degree 196, the Taylor expansion of the full RF integral equals \(\mathbb E f(Y)\). In every term with zero total frequency there must be equal numbers of positive and negative frequencies. One excess positive harmonic would require cancellation of at least 1457 steps by at most \(97\cdot15\) steps. The remaining Taylor terms have nonnegative monomial coefficients, by the Fourier expansion of cosine products. These facts also hold on differentiating the series term by term.

Consequently
\[
 g_i\ge\mu_0 u_i,\qquad F_{ii}\ge\mu_0.
\]
Indeed the balanced derivative on \(i\) equals \(2\mathbb E[(u_i+\operatorname{Re}Z)f'(Y)]\). The extra expectation is nonnegative since all Fourier coefficients of \(\operatorname{Re}Z\) and \(f'(Y)\) are nonnegative. The second derivative adds a nonnegative square times \(4 f''(Y)\). The off-leader radial derivative satisfies
\[
 G:=\sum_{j\ne i}u_jg_j\le (t-D)\mu_0+2\operatorname{Cov}(W,f'(Y))+2AD\epsilon.
\]
For the last term write the RF exponent as leader \(h\) plus off-leader \(v\). In every discarded degree \(n\ge197\) the off-leader radial derivative is the mean of \(v(h+v)^{n-1}/(n-1)!\). Its pure linear contribution \(\mathbb E(vh^{n-1})\) vanishes since no omitted tone is a harmonic of the leader. Along \(h+s v\), \(0\le s\le1\), the absolute exponent is bounded by \(S\). The remaining term is at most \(\mathbb E v^2 S^{n-2}/(n-2)!\) by the mean value theorem. Orthogonality gives \(\mathbb E v^2=2A\sum_{j\ne i}q_j u_j^2\le2AHD\). Summation gives the claimed tail.

**2. Why a frequency-lag constant suffices.** Put \(z_{jk}=\sqrt{\delta_j+\delta_k}\,u_j u_k\). The positive-lag Fourier coefficients of \(Y\) and \(W\) are
\[
 Y_d=\sum_{k=j+d}\sqrt{e_{jk}}z_{jk},\qquad
 W_d=\tfrac12\sum_{k=j+d}m_{jk}\sqrt{e_{jk}}z_{jk}.
\]
Parseval and Cauchy–Schwarz give
\[
 \sqrt{\operatorname{Var}W\,\operatorname{Var}Y}
 \le C\sum_{j<k} z_{jk}^2
 =C\left(D-\sum_j\delta_j u_j^4\right)\le CD.
\]
Since \(0\le Y\le R^2\), \(\bar y=\mathbb E Y\le1\), and \(f'\) is increasing and convex, the absolute secant slope between \(Y\) and \(\bar y\) is bounded by \(L=[f'(R^2)-f'(1)]/(R^2-1)\). Therefore
\[
 \operatorname{Var} f'(Y)\le\mathbb E [f'(Y)-f'(\bar y)]^2
 \le L^2\operatorname{Var}Y .
\]
Cauchy–Schwarz gives \(\operatorname{Cov}(W,f'(Y))\le LCD\). Combining these results,
\[
 G\le\mu_0(t-\gamma D),\qquad
 \gamma=1-CL/A-\epsilon>0 .
\]

**3. Excluding other maxima and proving global recovery.** At any local maximum \(g=\mu u\) with \(\mu>0\). For omitted tones the feasible directional derivative is nonpositive, while each gradient entry is nonnegative by Fourier positivity. If \(u_i>0\), then \(\mu=g_i/u_i\ge\mu_0\), incompatible with \(G=\mu t<\mu_0 t\) whenever \(t>0\). If \(u_i=0\), then \(\mu=G<\mu_0\). The curve \(u\cos s+e_i\sin s\), \(s\ge0\), has zero first derivative of the objective at stationarity and second derivative \(F_{ii}-\mu>0\). Thus no such point is a local maximum. The only remaining possible maximum is \(e_i\), which must be global by compactness.

For \(T(u)=g(u)/\|g(u)\|_2\), the same direction as normalized gradient ascent on \(\log F\), positivity gives \(T_i(u)>0\) whenever \(u_i>0\). After one update the trajectory lies on the unit sphere. Convexity yields
\[
 F(Tu)-F(u)\ge\tfrac12\|g(u)\|_2\|Tu-u\|_2^2 .
\]
The gradient norm has strictly positive minimum there by radial increase. Hence steps vanish and every accumulation point is fixed. If a subsequence tends to \(e_i\), monotone values and uniqueness force the whole sequence to converge there. Otherwise every accumulation point is on the omitted-leader face. At each such point \(\|g\|_2=G\le\mu_0(1-\gamma\min_{j\ne i}\delta_j)\). Compactness and continuity imply \(\mu_0/\|g\|_2\) is uniformly greater than one along the eventual trajectory. Then \(T_i(u)\ge u_i\mu_0/\|g\|_2\) would force a positive component to grow geometrically beyond one. This contradiction proves convergence.

## Optional refinement with a single scalar partition

Cover \(0\le D\le1\) by 32 bins \([a,b]\). Skip bins with \(a>\max\delta_j\). On each remaining bin use
\[
  \sum z_{jk}^2\le D(1-a/\textstyle\sum_j\delta_j),\qquad
  Y\le M=\min_{\kappa}\left[\max_{d\in\{a,b\}}(1+\kappa d)
        \sum_j\frac{q_j}{1+\kappa\delta_j}\right].
\]
The first inequality follows by weighted Cauchy–Schwarz on \(D\). The second follows by applying Cauchy–Schwarz to \(\sum r_j u_j\), with weights \(1+\kappa\delta_j\). The implementation uses \(\kappa=-7/8,-6/8,\ldots,1\) and \(2,4,\ldots,256\) in powers of two. In particular \(\kappa=0\) retains \(R^2\). Jensen gives \(\mu_0/2\ge f'(1-b)\) and the secant bound becomes \(f'[M,1-a]\), notation for the divided difference of \(f'\), evaluated by its positive polynomial including coincident endpoints. The sufficient comparison becomes
\[
 C(1-a/\textstyle\sum_j\delta_j)\,f'[M,1-a]/f'(1-b)+\epsilon<1
\]
in every retained bin. The proof is unchanged, taking the smallest strict margin over bins. For smaller drive the comparison remains true. As a function of \(A\), the ratio has positive denominator coefficients and numerator-to-denominator coefficient ratios \(\sum_{l=0}^{n-1}M^l(1-a)^{n-1-l}/(1-b)^n\) increasing with \(n=1,\dots,97\), with zero constant numerator term. For \(b=1\) the denominator after division by \(A\) is constant. This justifies searching for the highest certified sampled power by binary search.

## Numerical verification

Run **screen.py** with Python 3.10 or later, optionally giving the path to the original output directory. The files used under that directory are mrt_recovery/stress_links.csv, mrt_global/inputs.csv and mrt_recovery/assessment.csv. Only the nominal channel and power columns enter the certificate. The 96-link design uses exact saved decimal gain ratios and the exact specified RF ceilings. The pilot uses exact decimal gains and transmit power, and the separate 384 nominal problems use the archived decimal drive vectors. Each is treated as a model input. They are not calibration statements.

The code uses rational input arithmetic and 34-place upward or downward fixed-point polynomial enclosures. For a tenths-dBm level \(j\), a trial upper approximation \(p/T\) in watts is checked by the integer inequality \(p^{100}10^{300-j}\ge T^{100}\). Every nonnegative numerator recursion rounds up and every denominator recursion rounds down. A strict certificate requires a positive remaining margin. The archived outputs are **fine.csv**, **pilot.csv** and **fresh.csv**.

The simple and refined tests pass 513 and 711 of 9,696 fine operating points, spanning 27 and 33 of 96 links, respectively. Two links, 24 and 62, pass the refined test through −14.3 dBm. On the separate nominal pilot they pass 5 and 8 of 74 cases and on the 384 further nominal inputs they pass 2 and 3 cases. These are coverage counts, not predicted failure rates. The strongest-tone and optimized MRT values agree with the best found values to numerical precision at every covered fine point. The inexpensive analytic screen is intended as a fixed-shape precomputation. The outward Python checker is a reproducibility tool, with no claim of a real-time speedup over optimized C++ local search.
