# Exact uniqueness above the attainable MRT score

This is a sufficient test for the original **continuous RF** objective with fixed positive magnitudes. The threshold is the value of **raw MRT**. A pass proves that the exact normalized-gradient search from MRT reaches the unique global maximizer. Other local maxima below this threshold are allowed. A nonpass says nothing about optimality.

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

## Enclosing all eligible stationary points

Below total degree 197 the RF series contains only balanced terms since $97\cdot15<1457$. Write $c_n=\|(b\odot x)^{*n}\|_2^2/[4^n(n!)^2]$ for the term of degree $2n$, where convolution is linear. By Cauchy–Schwarz on each harmonic sum, $c_n\le q_n$, the largest coefficient of $(b^2)^{*n}/[4^n(n!)^2]$, because the corresponding convolution of $x^2$ sums to one. Folding those nonnegative gain coefficients modulo 193 retains a valid upper bound. Euler's homogeneous identity and positivity of higher degrees imply
$$\mu_x\ge 2k-2\sum_{n<k}(k-n)q_n/f,\quad k=1,\ldots,98.$$
Use the largest bound as $m$, take $\mu_x\le\|b\|$, and initialize $h_i\le\min(1,b_i/m)$. Recompute the summed moment bound with tone $i$ deleted, including the tail allowance, giving $D_i$. Since $F(x)\le e^{b_i x_i}D_i$, use $l_i\ge 2(f-D_i)_+/((f+D_i)b_i)$ by the log inequality. Bound the multiplier further by the norms of the two corner gradients, and by $g_i(l)/h_i$ and $g_i(h)/l_i$ for positive denominators. Intersect with $g_i(l)/\mu_{\rm hi}\le x_i\le g_i(h)/\mu_{\rm lo}$ and the sphere restrictions from all other coordinates. The box may include infeasible corners. Repeating preserves every required candidate.

## Reproduce

Use Python 3.10+ and strict IEEE binary64 C++17 with gradual underflow, nearest rounding, correctly rounded square root and no fused contraction or fast math. Run in this folder.

    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -static unique.cpp -o unique.exe
    python -B run.py

On Linux use executable name unique and omit -static. The input table is frozen in cases.csv. The parent README gives commands for all variants. The 74 old rows use the exact decimal gains and transmit powers. The 384 fresh rows use the archived decimal coefficients. All input squares are rational. The host rounds their roots outwards on a $2^{-42}$ grid. The solver widens nonnegative arithmetic by one binary64 neighbor per operation, clips lower endpoints at zero when nonnegativity is known, and keeps dyadic multiplication by 2 or 4 exact. The cap on $b^\top h$ is 60. For $\|b\|\le47$, the RF tail for value and derivatives through order two beyond degree 196 is bounded by $47^2 60^{195}/(195!(1-60/196))<10^{-12}$. This also covers the omitted value tail at deleted-tone candidates.

The jet uses symmetric correlation coefficients $v_n=Z^n (Z^-)^n/(4^n(n!)^2)$, $Z=\sum b_jx_j z^j$, $Z^-=Z(1/z)$. With $p=\sum_{n<98}v_n/(n+1)$ and $q=\sum_{n<97}v_n/((n+1)(n+2))$, the derivatives through degree 196 satisfy
$$G_i=b_i\sum_j b_jx_j p_{i-j}/2,\qquad H_{ij}=b_ib_j[4p_{i-j}+(ZZ^-q)_{i-j}+(Z^2q)_{i+j}]/8.$$
Only lags through $15\min(n,98-n)$ are necessary by support and the maximum change of 15 per step. For each corner the program bounds numerator and denominator separately. Four positive weight vectors are tried, beginning at the upper gain vector. Testing one weighted norm is enough. The initial audit uses 12 passes. The report uses 20 passes on the full input list. The C2 and IPR columns bound the sum of the two largest squared amplitudes and the sum of fourth powers by the final upper corner. The effective tone count is reciprocal IPR. For nonpasses the ratio placeholder 1e50 means no test was possible. CSV values are displayed rounded. Decisions are made before formatting.

## What uniform initialization adds

The optional BOTH build uses the smaller of two lower score bounds at raw MRT and uniform. This requires the entire lower superlevel test to pass. It succeeds on 41 upper-level simulated cases and 10 upper-level pilot cases. The ENTRY build uses a different argument. Keep the original MRT certificate, and ask if the uniform trajectory enters its certified set. Given an interval $[a,c]$ on an iterate, use the lower unnormalized gradient $G_-$ at the lower corner and upper $G_+$ at the upper corner, including coefficient uncertainty. Nonnegative Fourier coefficients make each derivative nondecreasing. The next lower and upper components are bounded by $G_-/\|G_+\|$ and $G_+/\|G_-\|$ with outward rounding. If the lower score at the new lower corner is at least the saved floor, the exact trajectory is covered. Column entry records the first certified step. A negative value would mean unknown. All 174 eligible rows have entry 0 or 1. The two tests are sufficient conditions for different statements. The stronger trajectory coverage counts in the paper come from ENTRY.
