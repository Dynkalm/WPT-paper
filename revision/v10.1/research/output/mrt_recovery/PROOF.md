# How to audit the guarantees in report 4

This note separates three arguments. Part A proves that the specified start really reaches the inferior local maximum. Part B explains the pair test. Part C checks whether any feasible waveform could be more than 1% better in the loss convention of the report. All quantities refer to the nominal aligned, matched, positive-gain model in the report. In particular an input ceiling is fixed before choosing a waveform.

## A. Twelve exact RF trajectories on six specified links

### Inputs, map and series

Use `proof.py` with assertions enabled. Columns raw1 through raw16 of `shapes.csv` are exact decimal ratios before division by the largest. The coefficient vector is $b_i=x h_i/\max h$ with $x=10\,10^{(p_{\rm dBm}-30)/20}/0.027153$. For quarter-dBm inputs $x^{80}$ is rational. With $D=10^{40}$ the integer bisection and final floor miss each true coefficient by less than $2/D$. The leading indices are strictly separated from the remaining gains on each nominal row. The program checks $\|b\|_2<6$ with room for rounding. A12 and A03 are synthetic, W23, W22, W16 and W17 use workbook magnitudes.

Write $F(u)=\mathbb E e^{A(t)^T u}$, $A_i(t)=b_i\cos((1457+i)t)$. Put $G=\nabla F$, $H=\nabla^2F$, $N(z)=z/\|z\|$, $\bar T=N\circ G\circ N$. The positive Fourier expansion gives nonnegative gradients on the feasible orthant. A full-power fixed point of the exact iteration satisfies $G=\|G\|u$. At a unit vector the derivative is $P_G H P_u/\|G\|$ where $P_z=I-zz^T/\|z\|^2$. The extension to signed arguments permits use of ordinary Euclidean balls even at a sparse solution.

Up to total degree 68 only balanced terms contribute. Indeed, if the smaller sign count is at most 97, even the most favorable excess in offsets is at most $97\cdot15<1457$. For the RF value and first two derivatives, the tail at degree 68 is bounded by

$$36\frac{6^{67}}{67!}\frac{1}{1-6/68}<1.5\cdot10^{-41}.$$

There is no RF time grid in this calculation. Put $a=b\odot u$, $c=a*a^-$, $s=a*a$, with reversal about index zero and linear convolution. Set $v_0=\delta_0$, $v_n=(v_{n-1}*c)/(4n^2)$. Accumulate $F=\sum_n v_n(0)$, $p=\sum_n v_n/(n+1)$ and $q=\sum_n v_n/((n+1)(n+2))$ through $n=34$. Differentiating the polynomial, or multiplying the two cosines before averaging, gives

$$G_i=\frac{b_i}2\sum_j a_jp_{i-j},\qquad
H_{ij}=\frac{b_i b_j}{8}\big[4p_{i-j}+(c*q)_{i-j}+(s*q)_{i+j}\big].$$

`evaluate` retains lags through 30 in the two auxiliary arrays. In the last term both indices lie in 0 through 30. In the difference term the largest lag needed is also 30.

### Error budget and contraction

All convolutions in `proof.py` use object arrays of Python integers. The $a,c,s$ products keep their full scales. For a fixed rounded input and center, the per-coefficient error of $v_n$, in last-place units, starts at zero and is bounded by $e_n=1+9 e_{n-1}/n^2$ since $\|c\|_1\le36$. Substitution for $n=1,\ldots,4$ and decreasing multipliers thereafter give $e_n<6$. Each subsequent scalar division adds less than one unit. A bound of 4,000 units covers each accumulated coefficient. Even allowing 36 for each convolution mass, the resulting errors in individual $F,G_i,H_{ij}$ are below $10^7/D$ before the series tail and input correction.

The stored center $u$ obeys $1-20/D\le\|u\|^2\le1$. Its normalized version is within $20/D$. The input change in Euclidean norm is below $8/D$. For either perturbation, use $\|A\|\le6$ and bound the exponential by $e^6$ on the unit ball. Differentiating the weight and the factors $A$ and $AA^T$ costs at most $(36+12)e^6$ per unit coefficient change and $216e^6$ per unit center change for the Hessian. Combining terms gives less than $10^9/D$ error in operator or vector norm for the computed jet at the normalized center. The saved gradient norm exceeds 0.5. Normalization using an integer square root plus one and component floors introduces less than $20/D$ in vector norm for these gradients. Thus $10^{-28}$ covers the total one-step map error with ample slack. The initial vector error is at most $1000/D$ for the MRT and equal-pair starts.

`lipschitz` forms $P_G H P_u$ from the stored integers. It divides by the floor of the scaled gradient norm, which only enlarges the operator norm before entry rounding. Flooring the matrix at scale $R=10^8$ costs at most $16/R$ in Frobenius norm. A floating singular value estimate proposes an integer $z$. Positivity of every leading pivot of $z^2I-YY^T$ is checked by exact fraction-free symmetric elimination. Thus the norm inequality does not depend on floating SVD accuracy.

To extend the center estimate over radius $r=10^{-11}$, the program reserves $5000/R=5\cdot10^{-5}$. The following bounds justify that allowance.

* On the enlarged neighborhood $F<10.01$ by the center check and the exponential ratio bound. In particular $\|H\|<370$ and $\|\nabla^3 F\|<2200$. The gradient norm stays above 0.49. Normalizing an input in the ball changes distance to its normalized center by a factor below 1.0001, since the segment has norm above 0.99999.
* For normalization, $\|DN(z)\|=1/\|z\|$ and $\|D^2N(z)\|\le3/\|z\|^2$ by differentiating the projector. The second derivative norm of $\bar T$ is bounded by
  $(2200/0.49+3\cdot370^2/0.49^2)(1.0001)^2+3(1.0001)^2\,370/0.49<1.73\cdot10^6$.
  Multiplication by $r$ costs less than $1.73\cdot10^{-5}$. The tiny center normalization factor and the jet perturbations above are covered by the remaining allowance.
* Propagate $E_{k+1}=\lceil L_k E_k\rceil+10^{12}$ in units of $1/D$. Every step checks $E_k<rD$. The terminal test bounds the displacement of the computed center plus the map error plus $L_kr$ strictly below $r$, with $L_k<1$.

Banach contraction now puts the limiting iterate inside that ball. The limit is feasible by invariance and closedness. On its tangent space $P_uHP_u/\|G\|$ has norm below one. The constrained second variation is strictly negative and the radial multiplier is positive. This proves strict local maximality, including for the ball constraint. The two centers on each link have separation greater than 0.01. The $F$ error to either limiting point is below $10^{-9}$ by $\|G\|\le6F$.

`structure.py` rounds the upper MRT value up and the lower pair value down, allowing that entire uncertainty. It inverts $F=(1+3.394125y)e^y$ with the integer exponential brackets in `enclosure.py` at scale $10^{34}$. `audit.py` independently checks the inversion endpoints by 85-digit decimal evaluation. It also bounds the strongest single tone by an upward Bessel series through order 40 with tail at most $2\cdot9^{41}/(41!)^2$. For the upper incumbent root $a$ and lower challenger root $z$, $100(1-a^2/z^2)$ is a **lower** bound on the incumbent's loss to the true optimum. Reported floors are truncated downward to five decimal places. The exact pair start in this proof is distinct from the lightly perturbed numerical restart.

## B. Split, resonance and a local curvature test

Page 4 derives the scalar optimum. Its comparison across supports uses the order of the gains. When ties occur any leading pair achieves the same balanced optimum. Stationarity in a larger space requires a separate test.

For offsets $a<c$, $d=c-a$, define $K_t(k)=0$ unless $k=ta+qd$ for an integer $q$. Otherwise let $K_t(k)=R_{|t-q|}(A)R_{|q|}(C)$ with the notation on page 5. The tilted two-phase Fourier coefficient satisfies these two integer constraints, one on total phase and one on slope. Multiplication of two cosines gives

$$g_i=b_i K_1(i),\qquad H_{ij}=\frac{b_i b_j}{2}(K_0(i-j)+K_2(i+j)).$$

Here $g=\nabla B/B$ and $H=\nabla^2B/B$. If there are no other progression members, the unused block decouples. The positive first derivative test otherwise overrides the block test. Strict negative split curvature follows directly from the strict negativity of each derivative $M'_k(t)$ at positive fractions. It equals a positive factor times the covariance of $n$ and the strictly decreasing sequence $1/(2n+2)$. A nonnegative unused-block eigenvector above the multiplier gives feasible improvement by normalizing $u+\epsilon v$. No conclusion is assigned to equality.

`structure.csv` compares the analytic gradient and Hessian with shifted direct RF integration. The largest entry differences across the six examples are below $6\cdot10^{-15}$. This numerical check cannot distinguish a mathematically zero coefficient from an extremely small one. In exact RF the corresponding selection rule uses divisibility by the gcd of the occupied absolute harmonics, as follows by integer Fourier expansion. In particular offsets 1 and 15 on A12 have harmonic gcd 2. More tones can be formally present than the two with appreciable power.

## C. Outward verification of a global DC threshold

### Upper problem and necessary conditions

Use a componentwise dyadic upper vector $b^+$ for the nominal coefficients. At nonnegative amplitudes the Fourier coefficients of the exponential are nonnegative, hence increasing the gains preserves an upper bound. Replace the balanced average by independent continuous carrier and uniform slope on an odd grid of size $M$. Write its value as $G_M$. Circular convolution adds nonnegative cross terms to the balanced series. For $\|b^+\|<47$,

$$F_b(u)\le G_M(u;b^+)+10^{-34}.$$

All further definitions in this section concern the proxy at $b^+$. A feasible lower bound for the original RF problem uses downward gains, the lower endpoint of the normalized ray, unwrapped convolution and a positive partial sum (`feasible_lower`). One index in a saved CSV denotes the normalized direction after flooring its nonnegative ray at scale $10^{34}$. The actual raw decimal rays in this package have precision much finer than needed for the threshold.

Let $g=\nabla\log G_M$. To see that $g$ is coordinatewise increasing in the weak sense, write $C_i(\theta,k)=\cos(\theta+2\pi ik/M)$ and use $S_i$ for sine. The mixed log derivative divided by the gains is a tilted covariance. For independent uniform copies $A,B$, the pair $(A+B,A-B)$ is also independent uniform because the map is onto and $M$ is odd. The product of the cosine differences equals $4S_i(A)S_j(A)S_i(B)S_j(B)$. The joint exponential weight is $\exp(2\sum a_k C_k(A) C_k(B))$. Expanding gives a sum of nonnegative coefficients times squares of real integrals. This is the two-copy covariance argument of J. Ginibre, *General formulation of Griffiths' inequalities*, Communications in Mathematical Physics 16, 310–328 (1970). It applies to the odd upper grid here. It is unnecessary for the even search grids.

At a global maximizer $x$, $g(x)=\mu x$ because the positive gradient on a zero component must vanish by one-sided optimality. Full power follows from the positive quadratic term. Thus $0<\mu=\|g\|\le47$. Every component obeys

$$\mu^2 x_i^2\ge (b_i^+)^2-2\mu.$$

For $x_i>0$, monotonicity gives $\mu x_i\ge b_i^+ R_1(b_i^+x_i)$. Under the Bessel series weights, $\mathbb E n=tR_1(t)/2$ and Jensen gives $R_1(t)\ge t/(2+tR_1(t))$. Substitute and rearrange. At zero the feasible second variation gives $\mu\ge(b_i^+)^2\mathbb E_{\rm tilted} C_i^2\ge(b_i^+)^2/2$, since the doubled-frequency cosine has nonnegative tilted mean.

### Exclusion test used by outward.cpp

Suppose $G_M(x)\ge C$ for the downward threshold $C$. Let $c_n$ denote the homogeneous terms in $G_M$, and $q_n$ the largest entry of the circular convolution power of the squared gain vector divided by $4^n(n!)^2$. Grouping by harmonic sum and applying Cauchy–Schwarz gives $c_n\le q_n$ because the convolution powers of $x^2$ sum to one. Euler's identity gives, for every $k$,

$$2k-\frac{2\sum_{n<k}(k-n)q_n}{C}\le\mu\le 2k+\frac{2\sum_{n>k}(n-k)q_n}{C}.$$

The omitted weighted upper tail starting at 99 is below $10^{-36}$, using $198(47/2)^{198}/(99!)^2$ and geometric ratio at most $47^2/39600$. Within a box, tighten $q_1$ by maximizing $\sum b_i^2 x_i^2/4$. For any breakpoint $\beta=b_k^2$, bound $4c_1$ by $\beta+\sum (b_i^2-\beta)s_i$, taking $s_i=h_i^2$ for positive coefficients and $l_i^2$ for negative ones. Use the smallest resulting upper bound. This dual form avoids reliance on a floating sort.

Sphere bounds and the gradients at the lower and upper corners bound the coordinates and the multiplier. For example, from $a_i\le g_i(x)\le z_i$ one gets $x_i\ge a_i/(a_i^2+\sum_{j\ne i}z_j^2)^{1/2}$, and the reverse bound by exchanging endpoints. The test also uses $G_M(h)$ and the sum of moment bounds. For a unit reference ray $v$, convexity of $\log G_M$ at $x$ gives

$$\log G_M(x)-\log G_M(v)\le\mu\|x-v\|^2/2.$$

If the right side is bounded by $z<1$, then $G_M(x)\le G_M(v)/(1-z)$. The upper corner of the reference enclosure bounds $G_M(v)$, and the farthest coordinate endpoints bound the distance. The two children overlap at their shared midpoint. A case passes only when every box is excluded. At no point is the proxy optimizer identified with an RF optimizer.

### Arithmetic and decision ledger

`bound.cpp` is only a fast screening pass. All successful screens are replayed from the root in `outward.cpp` with `replay.py`. The replay reads exactly representable dyadics from integer mantissas. The true gains and normalized rays are enclosed at scale $2^{40}$. The proxy threshold is rounded down with $10^{-34}$ reserved for RF imbalance. The candidate lower bound and final RF cap are inverted using integer brackets. The comparison is exactly $100y_{\rm low}^2\ge99y_{\rm high}^2$.

The verifier requires IEEE binary64 round-to-nearest, gradual underflow, correctly rounded square root, no reassociation and no fused multiply-add. All bounds on nonnegative elementary results are widened by one representable neighbor, with lower bounds clipped at zero when supported by nonnegativity. Doubling a normal or subnormal input in range is exact. The moment kernel uses positive correlation convolutions and separate endpoint accumulators. With $s=\sum b_i u_i$ rounded up, the scalar comparison sequence $(s/2)^{2n}/(n!)^2$ has ratio at most $1/4$ once $n\ge s$. At stopping the last upper term therefore covers the entire remaining tail for both the value and every gradient-kernel coefficient. A cap or unresolvable split leaves a case open.

`status.csv` stores 422 decisions. The 259 outward passes comprise 21 of 30 previously open rows, 237 of 384 new profiles and levels, and the W36 control. Each saved old ray is separately tested against its nominal cap. `fresh_mrt.csv` checks the refined MRT ray against its own case cap. The earlier 44 pilot passes are inherited from `prior/` and are never counted twice. Neither the six counterexamples nor W13 received a new global upper certificate in this run. There is no claim that the stress bank exhausts all waveforms.
