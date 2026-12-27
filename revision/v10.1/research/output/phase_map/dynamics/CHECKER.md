# How the counterexample is verified

The purpose of `verify.py` is to distinguish a true miss of a specified initialization rule from early termination, a sampled-grid artifact or an implementation-specific tie. The comparison uses the continuous RF integral in the aligned, matched, 16-tone model. It is a statement about the nominal channel and diode equations. It makes no claim of a laboratory measurement.

## This study

Run `python -B starts.py` in this directory. It imports the integer core of verify.py. The actual starts here are the full MRT ray, the uniform ray and the normalized sum of the leader and 0.001 on every component. The leader is offset 1, with tied runners at 7 and 13. The two drives are 1.595 and 1.700. The fixed point at the leader is checked separately. The code tests that the MRT and uniform limits share a contraction neighborhood and that the near-tone limit shares one with the leader. Each lower score receives a relative allowance of 10^-12. The integer data are in starts.json and the display values in starts.csv. The step counts describe certification effort.

The rest of this note documents the inherited verification core, including an optional interface comparing two other starts. Its leading-pair precondition applies only to that optional interface. The proof of the global benchmarks is separate and given in ../PROOF.md.

## Generic interface

Install Python 3.10 or newer and NumPy, then use `python -B verify.py link.json -v`. Keep assertions enabled. The JSON file must supply two length-16 arrays.

* `b2` contains strictly positive exact rational values of the **squares** of the dimensionless diode coefficients, indexed by increasing tone offset 0 through 15. Use integers, decimal strings or rational strings such as `"9/4"`. Sorting these rationals fixes the ordered leading pair before any root is rounded.
* `challenger` contains nonnegative integer **amplitudes**. They specify an exact unit-norm ray after division by their Euclidean norm. Any common positive scaling gives the same waveform.

The optional `-v` prints progress to the error stream. The JSON result goes to standard output. Failure of an assertion or a step budget is inconclusive. The verifier requires a unique first and second gain, $\max b_i\ge1$, $\|b\|_2\le12$ and a radial-gradient size check on every step. These are convenience bounds for this proof. No physical principle requires them.

## What must be proved

Let $A_i(t)=b_i\cos((1457+i)t)$ and $F(u)=\mathbb E\exp(A(t)^Tu)$ for a uniform full-period phase. Write $G=\nabla F$, $H=\nabla^2 F$, $N(x)=x/\|x\|_2$, and $T=N\circ G$. Positive Fourier coefficients make $G$ nonnegative at every nonnegative iterate. Maximizing $F$ or its logarithm gives the same normalized step.

For leading indices $i,j$, the two initializations to enclose are

$$u_M=N(b),\qquad u_P=N((e_i+e_j)/\sqrt 2+10^{-3}\mathbf1).$$

The second initialization is the **full dense restart**. Each run is continued in the proof until the exact iteration lies inside an invariant contracting ball. The third candidate is the largest-gain single tone. All single-tone values are $I_0(b_i)$, increasing with gain. In this band a single tone is itself a fixed point since no other RF harmonic in the band is a multiple of it.

A strict lower bound at **one** feasible waveform above all three upper bounds disproves global recovery. The challenger need not be a stationary point, and its global optimality is left open. Convexity of $F$ also implies monotonicity of the exact iteration because maximizing $G(u)^Tv$ over the sphere gives $v=T(u)$. No earlier iterate can improve on its corresponding limit.

## Exact RF value and derivatives

All core arithmetic uses Python integers at scale $D=10^{44}$. Write $a=b\odot u$ and $Z(z)=\sum_i a_i z^i$. Contributions of total degree $m<197$ to the RF constant coefficient necessarily use equal counts of positive and negative harmonics. Otherwise the smaller count is at most 97 and even a frequency-offset difference of $15\cdot97$ cannot cancel 1457. Thus for $2n<197$ the Taylor polynomial of the RF integral through degree $2n$ is exactly

$$F_{2n}=\sum_{k=0}^n \|X_k\|_2^2,\qquad X_k(z)=Z(z)^k/(2^k k!).$$

Norms and inner products of polynomials refer to coefficient vectors, with zero padding. The cutoff routine uses an integer amplitude bound $s\le12$ for the stored coefficients. For derivative orders 0, 1 and 2 the omitted terms are bounded by

$$s^2\,\frac{s^{2n-1}}{(2n-1)!}\frac1{1-s/(2n)}<10^{-38}.$$

The code checks this inequality by exact multiplication. There is no RF or envelope grid in the proof.

### Two evaluations of the polynomial

For speed `jet` uses symmetric Laurent coefficient arrays $v_k=X_k(z)X_k(1/z)$, $c=Z(z)Z(1/z)$, and $s_+=Z(z)^2$. Then $v_0=1$, $v_k=v_{k-1}c/(4k^2)$. Define

$$ p=\sum_{k=0}^{n-1}\frac{v_k}{k+1},\qquad q=\sum_{k=0}^{n-2}\frac{v_k}{(k+1)(k+2)}. $$

The value is the sum of the constant coefficients of $v_k$. Differentiation gives

$$ G_i=\tfrac12 b_i\sum_j a_j p_{i-j},\qquad H_{ij}=\tfrac18 b_i b_j[4p_{i-j}+(c q)_{i-j}+(s_+ q)_{i+j}]. $$

At step $k$ it suffices to retain lags $|l|\le15\min(k,n-k)$. The support already vanishes outside $15k$, and further multiplication can move lags by at most 15 per step. The last required $p$ term needs 15 lags at step $n-1$ and the last $q$ term needs 30 at $n-2$.

At both ends of each trajectory and on both individual reference rays, `independent` checks these values using the one-sided recurrence $X_k=X_{k-1}Z/(2k)$ and a different differentiation rule. Put $X_{-1}=0$. Then

$$G_i=b_i\sum_{k=1}^n\langle X_k,z^i X_{k-1}\rangle,$$
$$H_{ij}=\tfrac12 b_i b_j\sum_{k=1}^n\left[\langle z^i X_{k-1},z^j X_{k-1}\rangle+\langle X_k,z^{i+j}X_{k-2}\rangle\right].$$

### Rounding budget

The square roots are floored by exact integer square root. Each $b_i$ and each stored product $a_i$ incur at most one last-place unit per operation. The centers obey $D^2-20D\le\sum u_{i,\rm int}^2\le D^2$. Replacing the stored center by its exact unit direction costs at most $20/D$. The total exponent perturbation is bounded by $(16+4+12\cdot20)/D=260/D$ by Cauchy–Schwarz. The coefficient-vector error in $A$ is at most $4/D$. For the true integral and derivatives through order two the corresponding errors are at most $(260\cdot144+2\cdot12\cdot4)e^{12}/D<10^{10}/D$.

The retained correlation recurrence has last-place error at most $e_k=1+36e_{k-1}/k^2$ starting at zero. Substitution for $k=1,\ldots,6$ and the decreasing multiplier thereafter give $e_k<250$. The saved $p,q$ entries therefore have errors below $46\cdot251$ each. The correlation and sum kernels have mass at most 144. Substitution in the displayed derivatives bounds every entry error by $10^8/D$. For the one-sided check the corresponding recurrence is $1+6e_{k-1}/k$ with $e_k<20$. The mass of every polynomial is below $e^6<410$. Each inner product error is below $2\cdot20\cdot410/D$, and even the sum of 46 Hessian terms after multiplication by 144 costs less than $2\cdot10^8/D$ per entry. With the RF tail, the input changes and conversion from componentwise to operator errors, $10^{-32}$ safely encloses the value, gradient and Hessian errors.

## Exact trajectories and the terminal ball

Extend the map to signed inputs using $\bar T=N\circ G\circ N$. If $\hat u$ is a stored center and $P_x$ denotes the orthogonal projector onto $x^\perp$, then

$$D\bar T(\hat u)=\frac{P_{G(N(\hat u))} H(N(\hat u))P_{\hat u}}{\|G(N(\hat u))\|_2\|\hat u\|_2}.$$

The center test requires $20\lfloor\|G_{\rm int}\|\rfloor>F_{\rm int}\ge D$. The normalization error from the stored jet, integer square roots and rounding is therefore below $10^{-29}$ in norm, and the seed errors are below $1000/D$. The restart uses the exact integer floor of $D/\sqrt{2}$ and exactly $D/1000$ on every tone.

To bound the derivative, form $P_G H P_{\hat u}$ with the stored jet and exact rational projectors. Divide by the integer floor of the stored gradient norm, enlarging the matrix norm before rounding. Floor entries at scale $R=10^{10}$, costing at most $16/R$ in Frobenius norm. A floating-point SVD only proposes an integer $r$. The strict inequality $\|Y\|_2<r$ for that integer matrix $Y$ is checked by positivity of every leading principal minor of $r^2 I-YY^T$, via exact fraction-free elimination with divisibility checks. The small center normalization factor and jet errors together change the operator norm by less than $10^{-24}$ since $\|H\|\le144F$ and $\|G\|\ge0.049F$.

On a ball of radius $\delta=10^{-14}$, normalization has derivative norm below 1.0001. The exponential ratio bound and $\|H\|\le144F$ preserve $\|G\|>0.049F$ throughout the normalized ball. Also $\|\nabla^3 F\|\le1728F$. Since $\|D^2 N(x)\|\le3/\|x\|^2$, the second derivative of $\bar T$ is bounded by

$$ (1.0001)^2\left( 1728/0.049+3(144/0.049)^2+3\cdot144/0.049\right)<2.7\cdot10^7. $$

Multiplication by $\delta$ gives a derivative variation below $2.7\cdot10^{-7}$. The code reserves $5000/R=5\cdot10^{-7}$ for this variation and center corrections. This yields a rigorous Lipschitz upper bound $L_k$ at each step. It is permitted to exceed one on intermediate steps.

For the radius of the propagated error, start with $1000/D$ and round upward after each $E_{k+1}=L_k E_k+10^{-29}$. Every step checks $E_k<\delta$. At termination also require $L_k<1$ and

$$\text{center displacement}+10^{-29}+L_k\delta<\delta.$$

The ball then contains the exact iterate and maps strictly inside itself. Contraction gives a unique fixed point there and convergence to it. Relative variation in the endpoint value is at most $\exp(12\delta)-1$ plus tiny jet error. The upper endpoint enclosure uses a relative allowance of $10^{-12}$. At the two individually specified rays an absolute allowance of $10^{-25}$ is used instead.

## DC loss and units

The reported policy upper and challenger lower values are scaled by $D$. For DC conversion solve $F=(1+3.394125y)e^y$ with $0\le y\le16$. Bracket $y$ by integer bisection with separate downward and upward exponential series through degree 125. The remaining positive tail is less than the last term. DC in nW equals $10^9(0.027153y)^2/1600$. The final `loss_percent_floor_e8` divided by $10^8$ is the certified lower bound on percent loss to the true optimum, computed as $100(1-y_{\rm policy,hi}^2/y_{\rm challenger,lo}^2)$ and rounded down. The printed JSON stores every decisive bound as an integer.

