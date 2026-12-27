# Mathematical revision notes for the v4 source

Line numbers refer to the original clean v4 source. Verified agreement with the supporting datasets and inspected the archived proofs. Suggested text can be pasted individually. For the 608-cell enclosure use the supplementary directory certificates.

## 138 and 167. Model

The average current balance is $v_{\mathrm{out}}/R_L=I_s(e^{-y}F_x(u)-1)$ because a periodic capacitor carries zero mean current.

Use $L=\log F_x$ to preserve the ordering of objective values and the KKT points. The logarithm alone does not prevent overflow. Only claim shifted log-sum-exp evaluation if the actual code implements it.

## 597. Replace in full. Keep $U_r$ as written in (28)

Let $f_{\mathrm{bal}}(y)=\sum_{n=0}^{98}(x^2/4)^ny^n/(n!)^2$ and $E(u)=F_x(u)-\mathbb{E} f_{\mathrm{bal}}(Y)$. The preceding harmonic count leaves only degrees $m\ge197$ in $E$. Split the RF exponent into the leader and an off-leader sum $B$, with $|B|^2\le x^2 D H_r$ by Cauchy--Schwarz, where $H_r=\sum_{j\ne i}r_j^2/\delta_j$. Relative to $e_i$, the mean pure-leader contribution cannot increase, and terms linear in $B$ average to zero. The exponent remains bounded in magnitude by $S$ as $B$ is added. Taylor's formula thus bounds the remaining degree-$m$ contribution by $x^2 D H_r S^{m-2}/[2(m-2)!]$. Summing for $S<196$ gives $E(u)-[I_0(x)-f_{\mathrm{bal}}(1)]\le D U_r$, where

## 601. Optional one-sentence improvement

For $a=1$ or $a=1-D$, the second divided difference about $a$ is at most $c$, by the integral Taylor formula and monotonicity of $f_{\mathrm{bal}}''$. Convexity gives $f_{\mathrm{bal}}(1-D)\le(1-D)f_{\mathrm{bal}}(1)+D$.

## 620. Replace ball statement

Strict radial increase reduces the search to the unit sphere, where every $u\ne e_i$ has $D>0$. Thus $e_i$ is the unique maximizer on the ball.

## 627. No-return statement

The argument works. Replace the ambiguous “its logarithmic derivative” with “the logarithmic derivative of the denominator”. For $Y\ge0$, $(Y^n-1)/n$ is the secant slope of $t\mapsto Y^t$ between 0 and $n$. It increases strictly whenever $Y\ne1$, and $D>0$ implies $\Pr[Y\ne1]>0$.

## 629. Triplet replacement

For \emph{Triplet}, offsets $1,7,13$ give the only in-band multiples of six. Write the exponent as $G=x(\sqrt{1-\zeta}A+\sqrt{\zeta}B)$ for fixed unit directions on the strong and weak groups and weak power fraction $\zeta$. Orthogonality gives $\mathbb E[B e^{x\sqrt{1-\zeta}A}]=0$. Integrating in the weak amplitude yields $\mathbb E[B e^G]\le x\sqrt{\zeta}\,e^{xR}0.08^2/2$. Nonnegative cosine-product means give $\mathbb E[A e^G]\ge0.75 x\sqrt{1-\zeta}/2$. Thus $\partial_\zeta F_x\le x^2(-0.75+0.08^2e^{xR})/4<0$ for $0<x\le2$. On the resulting three-tone face, 93 interval cells connect the fold to the tie. Bernstein bounds exclude 84 boxes at the tie and 53 at $x=1.700$. Strict concavity on the remaining small patches establishes the competing optimum in each case.

*Evidence.* theory/phase_map/PROOF.md sections 1–6. An additional global check at 1.700 exists. At x=1.595 the single tone is globally optimal by no-return and the tie calculation.

## 119, 162, 349, 353. Profile B

For \emph{Profile~B}, the second start is proportional to $(e_0+e_5)/\sqrt2+10^{-3}\mathbf1$. Its limit puts all but less than $2.1\times10^{-27}$ of the power on offsets $0,5,10,15$ at both drives. The four dominant tones produce five envelope peaks per period to plotting precision. Exact zeros would contradict~\eqref{eq:kkt_sphere}, since $\gcd(1457,1462)=1$ makes every in-band Fourier coefficient positive.

At $x=2.0$ and $2.1$, integer enclosures give disjoint invariant balls of radius $10^{-14}$ for the two starts. The Lipschitz bounds for MRT and the perturbed pair are $(0.948381,0.795270)$ and $(0.713621,0.835750)$, respectively. Contraction and strict ascent away from a fixed point imply strict local maximality. The spherical cuts illustrate the separation along one path.

Fig. 5(a) shows the sampled difference $100(1-P_{\rm MRT}/P_{\rm pair})$ between the returned DC values. Do not describe a continuous branch across the whole interval. Caption (b) should say the connecting arcs illustrate the two dips. Labels “four-tone solution” and “four-tone basin” should become “concentrated solution” and “pair-started basin”.

*Evidence.* distributed/{certify.py,verify.py,basins.json,reverse.py,reverse.json}. The off-group amplitude coordinates of the integer centers are all below $3\times10^{-15}$. The full-waveform ball gives $12(1.3\times10^{-14})^2=2.028\times10^{-27}$. The enclosures do not require inactive coordinates to be exactly zero.

## 291 and 705. Proposition 2

The box/chord and common-floor arguments hold on the stated positive-input domain. The ascent equality is for a unit input, which is automatic after the first update. Replace the sentence on trajectory shortening with “The two starts therefore reach the same limiting waveform on these bands. The test does not compare their running times.”

For a reproducible example, add the following.

For $s=x/12$ we form the bounds at fixed coefficients $12r$ and arguments $su$, so the gradient scales by $s$ and curvature by $s^2$. Binary64 operations are rounded outward. The omitted tail through two derivatives is below $10^{-12}$ for exponent height at most 60. On \emph{Flat}, $6\le x\le8$, four passes give $\Delta<0.002375$, $\mu_u/s>45.8802$ and a maximum weighted row ratio below $0.915241$. The supplementary data give the bounds and weights for each cell.

Alternatively add the tightening step. If $m\le\mu_u\le M_0$, intersect $[l_i,z_i]$ with $[g_i(l)/M_0,g_i(z)/m]$ and the coordinate bounds implied by the unit sphere. Update the multiplier interval using $[\|g(l)\|_2,\|g(z)\|_2]$ and the KKT coordinate ratios for positive denominators. Stop as soon as the weighted row test passes.

## 707. Branch and bound

Prune boxes whose upper bounds cannot beat the incumbent and subdivide the remaining boxes to tighten $U$.

## 485, 494 and related abstract/conclusion

Link 69 reaches the best observed value. A seven-path channel defeats the perturbed leading-pair restart, and even the best final allocation restricted to two active tones misses the 1\% target. The two-tone bound does not apply to an unrestricted solve from another starting pair. Gain-product top-six recorded 100/100 on the retrospective sample. Single-step top-six recorded 99/100.

The seven-path witness uses $x=113/40$ and $H_j=\sum_\ell (c_\ell+\mathrm{i}d_\ell)[(m_\ell-\mathrm{i}n_\ell)/(m_\ell+\mathrm{i}n_\ell)]^j$, $r_j=|H_j|/\max_k|H_k|$. Tap coefficients are in the supplement. The pair starts use the same $10^{-3}$ amplitude addition as Profile B. The upper bound on all final one- or two-tone waveforms is $105.896876$ nW, versus a feasible $107.358225$ nW.

## Minor editorial corrections

- L311 “none of which falls inside the band” needs “no multiple other than the fundamental lies in the band”.
- L331 $20\log_{10}(2.2203/1.5718)\approx3.00$ dB. Delete “exact” before a rounded number.
- L333 third-order terms in the full drive vanish. “Cubic and quartic terms in the off-leader amplitudes” is clear.
- L573 “no unbalanced term can vanish” means “no unbalanced signed sum can vanish”.
- L718 remove the speculative asymptotic family counts, D and E anecdotes and optional duplicate tables to save space. Retain the brief balanced split and absolute-harmonic gcd distinction from L750, especially if the full-multitone restart and the physical interpretation remain in the paper.

