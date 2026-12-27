# How weak must the drive be to justify transmitting the strongest tone?

This folder gives two **sufficient lower bounds** on the drive at which the strongest tone first loses to a competitor. Both concern the exact continuous RF average. A pass proves a unique global waveform. A failed test leaves the question open. These bounds do not assert that every initialization converges to the strongest tone.

## Use the table

* **gains.csv** contains 59 archived gain shapes in their original column order plus two constructed shapes D and E. Columns r0 through r15 here are *inputs*, normalized by their maximum in the code. For D and E they are the nominal dimensionless coefficients. Their normalized shape is independent of the drive.
* **thresholds.csv** gives the conservative closed formula and the tighter series test for each shape. Read x_closed or x_series for the maximum single-tone dimensionless drive, and S_closed or S_series for its equivalent coherent drive. Both are rounded down to ten decimal places. The dBm columns are approximate RF ceilings for display. For exact decisions use the x columns. A returned x_series of 12 means the test passed up to the end of the study range. A tied leader is assigned zero and has no claim of unique single-tone optimality.
* **triplet.csv** supplies the separate transition example using the exact squared gain ratios 1, 3/4 and 3/4 at offsets 1, 7 and 13, with the other ratios 0.08. The closed proof gives x=1.1662083587. The series proof reaches x=1.3815646053. The dedicated exchange calculation in the parent study is tighter.
* **passes.csv** applies both tests to the archived 59 shapes at six controlled RF ceilings and the 36 workbook rows at four fixed transmit powers. The controlled level is the maximum attainable average received RF input in dBm. The fixed level is transmit power in mW and uses workbook magnitudes as supplied. The measured calibration and frequency mapping remain provisional.
* Run **python -B onset.py** in this folder with Python 3.10+ and assertions enabled. The standard library suffices. The three output tables are regenerated. Rational power comparisons determine the flags before any display conversion. At the controlled levels 18, 3, 1, 1, 1 and 1 of 59 pass the series test in increasing drive order. At fixed levels 13, 0, 0 and 0 of 36 pass. The total is 38 of 498, versus 11 for the closed formula. These counts describe certificate coverage on repeated shapes.

## Why a threshold exists

Write $b=xr$, $\max r_j=1$, $R=\|r\|_2$, $S=xR$. Let $i$ be the unique strongest index, $\delta_j=1-r_j^2$ and $D=\sum_j\delta_j u_j^2$ on the nonnegative unit sphere. The sphere suffices by strict radial increase of the nonconstant zero-mean exponential average, assuming positive gains. Relative to $e_i$, every other allocation loses a positive fraction $D$ of average RF energy. To prove globality, bound the nonlinear reward in terms of that same loss.

Put $Y=|\sum_j r_j u_j e^{\mathrm i j\phi}|^2$ for uniform phase $\phi$. Then $\mathbb E Y=1-D$ and $0\le Y\le R^2$. For positive lag $d$, set

$$
 z_{jk}=\sqrt{\delta_j+\delta_k}\,u_j u_k,\quad
 w_{jk}=\frac{r_jr_k}{\sqrt{\delta_j+\delta_k}},\quad
 a_{jk}=\frac{2\delta_j\delta_k}{\delta_j+\delta_k},\qquad k=j+d.
$$

Stack these entries for each lag into vectors $z_d,w_d,a_d$. Parseval and $\sum u_j^2=1$ give

$$
 D=\sum_j\delta_j u_j^4+\sum_{d>0}\|z_d\|^2,\qquad
 \mathbb E(Y-1)^2=\sum_j\delta_j^2u_j^4+
 \sum_{d>0}z_d^\top(\operatorname{diag}(a_d)+2w_dw_d^\top)z_d .
$$

Indeed the variance term is $2\sum_{d>0}(w_d^\top z_d)^2$ and the diagonal terms reproduce $D^2$. Thus $\mathbb E(Y-1)^2\le CD$ and $\operatorname{Var}(Y)\le KD$ for

$$
 C=\max\left\{\max_j\delta_j,\ \max_d\lambda_{\max}(\operatorname{diag}(a_d)+2w_dw_d^\top)\right\},\qquad
 K=2\max_d\|w_d\|^2 .
$$

These constants contain no optimization variables. They respond to frequency order because pairs at the same separation share one matrix. For $t>\max a_d$ each matrix is bounded by $tI$ iff $\sum_{jk}2w_{jk}^2/(t-a_{jk})\le1$ in that lag. To see this, factor $tI-\operatorname{diag}(a_d)$ on both sides of the rank-one comparison. The code rounds $a_{jk}$ and $2w_{jk}^2$ upward to $10^{-36}$, checks upper ratios with integer ceilings and takes a verified upper bound for $C$.

## Bridge to the exact continuous RF model

Write $F_x(u)$ for the average of $\exp[x\sum_j r_j u_j\cos((1457+j)t)]$ over a uniform RF period. For degrees through 196, every surviving constant term contains equally many positive and negative harmonics. One extra positive harmonic would exceed the opposing offset span $97\cdot15<1457$. Consequently the degree-196 Taylor sum is $\mathbb E f(Y)$ for

$$ f(y)=\sum_{m=0}^{98} A_m y^m,\qquad A_m=\frac{(x^2/4)^m}{(m!)^2} . $$

The **difference** of the discarded tails for $u$ and $e_i$ is at most $D U$. Pure leader terms can only decrease and terms with exactly one off-leader factor vanish by harmonic orthogonality. For degree $n\ge197$ the remaining terms are bounded by Taylor's second-order remainder in the off-leader contribution, using that along this segment the absolute exponent never exceeds $S$. The off-leader contribution has square bounded by $x^2 DH$ by weighted Cauchy. Summing gives

$$ H=\sum_{j\ne i}\frac{r_j^2}{\delta_j},\qquad U=\frac{x^2H}{2}\frac{S^{195}}{195!(1-S/196)},\qquad S<196. $$

It is essential that the tail bound vanish with $D$ to certify a unique point.

Define the second divided difference $c=[f(R^2)-f(1)-f'(1)(R^2-1)]/(R^2-1)^2$. As $f''$ is increasing, the quadratic remainder at center 1 or at the lower center $\mathbb E Y$ is at most $c$ times the squared displacement. Centering first at 1 and then at $\mathbb E Y$, and using $f(1)-f(1-D)\ge D(f(1)-1)$ by convexity, gives

$$
 F_x(u)-F_x(e_i)\le D\left[U-\max\{f'(1)-Cc,\ f(1)-1-Kc\}\right].
$$

This is the series test. At a strict pass, the right side is negative for every other feasible unit allocation. It also passes at every smaller positive drive. Indeed $c=\sum A_m p_m(R^2)$ with $p_1=0$ and $p_{m+1}(s)=s p_m(s)+m$. Both $p_m$ and $p_m/m$ are increasing for $s\ge1$. Thus $c/(f(1)-1)$ and $c/f'(1)$ are increasing weighted means, since larger $x$ favors larger $m$. The same ratios with numerator $U$ increase by degree comparison. The code searches up to $x=12$ and rounds every favorable coefficient downward and every unfavorable coefficient upward. The verified endpoint is what matters even in the presence of rounding.

## Explicit closed threshold

A simpler bound valid for $0<S<\sqrt{12}$ uses

$$ c\le f''(R^2)/2 \le \frac{x^4}{64}\sum_{k\ge0}\frac{2(S^2/4)^k}{k!(k+2)!}. $$

The summand ratio is at most $S^2/12$. At $k=2$ alone the geometric bound has slack $S^4(1/144-1/384)$. Also $H\le15 C/2$ by inspecting the largest off-leader ratio paired with the leader, and $R^2\le16$. Hence

$$ \frac{64 U}{Cx^4}\le \frac{3840 S^{193}}{195!(1-S/196)} < S^4/384\qquad(0<S<4). $$

The geometric slack absorbs the entire RF tail. Using $f'(1)\ge x^2/4$ proves **strict uniqueness** up to and including

$$ x_{\rm closed}^2=\frac{16}{C+4R^2/3},\qquad S_{\rm closed}=R x_{\rm closed}. $$

For a formula using only sums and maxima one can further replace $C$ by $K+\max_j\delta_j$, since $a_{jk}\le\max_j\delta_j$.

When a single runner-up approaches the leader with $\delta=1-r_2^2\to0$ while all other gaps stay bounded away from zero, $C=2/\delta+O(1)$. Thus $x_{\rm closed}^2=8\delta+O(\delta^2)$. An infinitesimal move toward that runner-up alone improves the exact objective when $I_1(x)/(xI_0(x))<r_2^2/2$. Expanding the left side as $1/2-x^2/16+O(x^4)$ gives an upper bound of $8\delta+O(\delta^2)$ on the squared global transition. The closed bound therefore has the exact leading constant in this limit. Several nearly tied tones can mix resonantly, so this sharpness statement is specific to a single runner-up.

## Connection to the degree-four phase boundary

Let $C_*=\sup_{u\ne e_i}\mathbb E(Y-1)^2/D$ on the unit sphere. In the fourth-order model the strongest tone is uniquely global for $x^2<16/(C_*-2)$ when $C_*>2$, and loses above that threshold. When $C_*\le2$ it wins for every finite drive in that truncated model. This follows immediately by factoring the objective difference as $D[-x^2/4+(x^4/64)(\mathbb E(Y-1)^2/D-2)]$. The local limit of the supremum as $u\to e_i$ equals $C_{\rm local}=2\max_d\sum_{|j-i|=d}r_j^2/\delta_j$ by Cauchy, with equality in the maximizing lag. A strict separation $C_*>\max\{2,C_{\rm local}\}$ forces a finite-redistribution switch before local instability. The matrix test only asserts $C_*\le C$. The exact waveform has higher orders, so a degree-four switch alone cannot be used as a full RF certificate.
