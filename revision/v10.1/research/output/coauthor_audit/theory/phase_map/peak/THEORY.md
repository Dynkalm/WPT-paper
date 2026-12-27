# Why a whole interval of powers can be certified

This is a sufficient test for the original **continuous RF** objective with fixed positive magnitudes. The test uses an attainable score threshold tied to raw MRT. The UNIFORM build lowers this threshold enough to cover uniform after one update as well. A pass proves that the exact normalized-gradient search from MRT reaches the unique global maximizer. Other local maxima below this threshold are allowed. A nonpass says nothing about optimality.

## Argument

Let $A_i=b_i\cos(k_i t)$ with integer $k_i=1457+i$, and $F(x)=E\exp(A^\top x)$ averaged over a full period. Set $g=\nabla\log F$, $M=\nabla^2F/F$. The tilted expectation of every $\cos(mt)$ is nonnegative by the positive Fourier expansion, and is nondecreasing in every $b_i x_i\ge0$.

For the second assertion, differentiate to get the covariance with $\cos(k_i t)$. Under uniform independent phases $s,t$ the pair $s+t,s-t$ is also uniform independent on the circle squared. Write the covariance using half the product of differences of the two copies. The numerator becomes twice the integral of
$\sin(ms)\sin(k_i s)\sin(mt)\sin(k_i t)\exp(2\sum_j b_j x_j\cos(k_j s)\cos(k_j t))$.
Expanding gives a nonnegative weighted sum of squares. This is the same two-copy argument as in the prior global value test, here directly on the continuous circle. Products of two cosines reduce to a half sum of cosines. Thus $g$ and $M$ are both entrywise nondecreasing and the log-Hessian is entrywise nonnegative.

Let $f\le F(b/\|b\|)$ be a certified lower bound. Every KKT candidate with $F(x)\ge f>1$ has $\|x\|=1$, $g(x)=\mu_x x$, because a missing component has one-sided derivative at most zero but nonnegative gradient. Suppose all these candidates lie in $l\le x\le h$, with $\mu_x\ge m>0$. Throughout their entire box,
$$0\le\nabla^2\log F\le U=M(h)-g(l)g(l)^\top$$
entrywise. A pass requires $Uv<mv$ componentwise for a strictly positive vector $v$. The weighted maximum row norm then bounds the spectral radius of every log-Hessian on the box by a constant strictly below $m$. Two distinct candidates are impossible. Indeed
$$(x-y)^\top(g(x)-g(y))=\tfrac12(\mu_x+\mu_y)\|x-y\|^2\ge m\|x-y\|^2.$$
Integration along the chord gives a strict reverse inequality. A global optimum exists and is among these candidates. For $T(x)=g(x)/\|g(x)\|$, convexity yields
$\log F(Tx)-\log F(x)\ge\|g(x)\|\|Tx-x\|^2/2$.
On the compact positive sphere the continuous gradient norm stays positive. Thus every accumulation point of an orbit starting at or above $f$ is fixed and the whole orbit converges to this unique optimum. The chord proof needs no convexity of the superlevel set.


## From a point to a closed interval

Write $p=12r$, $s=x/12\in[l,h]\subset(0,1]$. In this section $g_p,M_p$ are for $F_p$ and are evaluated at $su$. The physical gradient is $s g_p(su)$ and the physical log-Hessian is $s^2 \nabla^2\log F_p(su)$. We bound the radial multiplier divided by $s$ below by $m$. Test $h Uv<mv$ with $U=M_p(h u_{\rm hi})-g_p(l u_{\rm lo})g_p(l u_{\rm lo})^\top$. The tilted cosine argument allows both the vector and the scale to vary between their lower and upper corners. The positive matrix comparison remains valid on the entire chord at each fixed drive.

Let $v_M$ and $v_U$ be the unit MRT and uniform directions, $a=g_p(sv_M)$ and $c=g_p(sv_U)$. Define $N(c)=c/\|c\|$. Convexity gives

$$L_x(N(c))-L_x(v_M)\ge s a^\top(N(c)-v_M)\ge -s\|a-c\|^2/(2\|c\|).$$

For the last step use $a^\top v_M\le\|a\|$ and $2\|c\|(\|a\|-a^\top N(c))=\|a-c\|^2-(\|a\|-\|c\|)^2$. Monotone bounds on the gradients give a common upper margin $\Delta$ on the loss in log score. The eligible floor at each scale is $f_s=F_x(v_M)e^{-\Delta}$. Both starts reach it within one update. Set $\Delta=0$ for the MRT-only test. The threshold may vary with the scale.

## Enclosing all eligible stationary points

Through degree 196 the RF integral is the balanced series. Write $P(s^2)$ for the lower polynomial at MRT. Its degree $n$ coefficient in $s^2$ is an outward lower bound for $\|(p\odot v_M)^{*n}\|_2^2/[4^n(n!)^2]$. The upper bound $q_n$ for an arbitrary unit vector is the largest coefficient in $(p^2)^{*n}/[4^n(n!)^2]$, using entrywise squares. Apply Cauchy–Schwarz separately at each index sum and use the fact that the convolution of the squared amplitudes sums to one. Folding the gain coefficients modulo 193 can only increase their maximum. Recompute after deleting tone $i$ and add the uniform tail to get a bound $D_i$ when that coordinate is absent.

Every polynomial is translated to the nonnegative variable $z=s^2-l^2$. For positive coefficients the ratio of two such polynomials is at most the largest coefficient ratio, padding a shorter numerator with zeros. A lower bound for the floor uses $(1-\Delta/16)^{16}P$ when $\Delta<8$. Write $m_s=\mu_s/s$. Euler's identity and nonnegative higher terms give

$$m_s\ge\frac1s\left(2k-\frac{2\sum_{n<k}(k-n)q_n s^{2n}}{f_s}\right),\qquad 1\le k\le98.$$

Only positive lower bounds matter. Also $m_s\ge(\log P(l^2)-\Delta)/l$ by radial convexity, since $L_x(v_M)/s$ increases. The simple logarithm lower bound uses binary scaling and $\log t\ge 2(t-1)/(t+1)$ for $t\ge1$. The coefficient comparison also bounds $D_i/f_s$ above by $d_i$. Since $F_x(u)\le e^{s p_i u_i}D_i$, start the coordinate interval with lower endpoint $2(1-d_i)_+/[(1+d_i)h p_i]$ and upper endpoint $\min(1,p_i/m)$. Intersect with the sphere and with the ratio of corner gradient to multiplier. Bounds on the multiplier improve via corner gradient norms and individual gradient-to-coordinate ratios. No step discards an eligible stationary candidate.

The jet uses $Z=\sum p_j u_j z^j$, $Z^-=Z(1/z)$, $v_k=(ZZ^-)^k/[4^k(k!)^2]$. For cutoff $n$, put $A=\sum_{k<n}v_k/(k+1)$ and $B=\sum_{k<n-1}v_k/[(k+1)(k+2)]$. Before division by $F$ the gradient is $p_i\sum_jp_j u_j A_{i-j}/2$ and Hessian is $p_i p_j[4A_{i-j}+(ZZ^- B)_{i-j}+(Z^2B)_{i+j}]/8$. Convolution can shift lags by at most 15 per step, so only lags through $15\min(k,n-k)$ are needed. For $\|p\|<49$ and height at most $H$ the omitted series through two derivatives is bounded by $49^2 H^{2n-1}/[(2n-1)!(1-H/(2n))]$. The audit checks every cutoff against $10^{-12}$. The dyadic inputs enclose exact roots on a $2^{-42}$ grid. Binary64 operations on nonnegative quantities are widened by a neighboring representable number. Lower endpoints use zero where positivity is known. Compile with strict arithmetic as in the README.

## An elementary all-larger-drive threshold

This bound serves a different purpose. For $m=r/R$, $K=1/\min m_i$, $C=\pi\sqrt e\,1472$, put $H=\log(C\sqrt S)$. Define $d_j=m_j(1-\cos k_j t)$. The log score is $S m^\top u+\log Z_u$ with $Z_u=E\exp(-S u^\top d)$. On the feasible ball, $Z_u\ge e^{-H}$ for $S\ge1$ by integrating $|t|\le1/(1472\sqrt S)$ around zero and using $1-\cos a\le a^2/2$. Every point at least as good as MRT has $\|u-m\|\le\sqrt{2H/S}$, and so does its chord with any other such point.

By positivity $m^\top d\ge\|d\|/K$. For $Y=Su^\top d$ the tilted upper tail satisfies $\Pr(Y>y)\le\min(1,e^{H-y})$, so $E Y^2\le H^2+2H+2$. On the chord the log-Hessian is the tilted covariance of $S d$. Its norm is bounded by $(H^2+2H+2)/(1/K-\sqrt{2H/S})^2$ when the denominator before squaring is positive. The stationary multiplier is at least $S-H$ by convexity. If $S\ge4K^2H^2$, then $H>8$ makes the Hessian bound strictly smaller than $S-H$. The chord and convergence arguments apply.

In closed form take $w=\log(2CK)$, $S_{\rm high}=4K^2(w+\log(2w))^2$. At this point $H\le w+\log(2w)$ and $H/\sqrt S$ decreases thereafter. This proves eventual uniqueness for positive fixed shapes and recovery from MRT, including any other starts scoring at least as well. It can be far outside physical validity. The finite-interval calculation above is what supports the engineering claims. No claim fills a possible gap between those intervals and this asymptotic threshold.
