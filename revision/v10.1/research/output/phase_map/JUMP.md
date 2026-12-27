# When the order of the gains predicts an abrupt change

The engineering question is whether a small disturbance of the incumbent waveform can warn us before it becomes obsolete. The test here finds cases in which that warning must come late. It uses the exact continuous RF objective. A fourth derivative at a nonzero operating point is different from truncating the diode exponential after four powers of the drive.

## 1. A rival at one power proves a whole interval

Write $b=xr$, $q_j=r_j^2$, $\max q_j=q_i=1$ with unique leader $i$, and let $u$ be any other nonnegative unit vector. The normalization $B(x)=xI_1(x)/2$ is positive. With $Y=|\sum r_j u_j e^{ij\theta}|^2$ for uniform phase and $w_n=(x^2/4)^n/(n!)^2$,

$$
\frac{F_x(u)-I_0(x)}{B(x)}
=\sum_{n\ge1}\frac{n w_n}{B(x)}\frac{\mathbb E Y^n-1}{n}
+\sum_{k\ge197}\frac{c_k x^k}{B(x)} .
$$

The first term collects all products with equal numbers of positive and negative RF frequencies. Their sum includes the entire single-tone reference. All other products have nonnegative coefficients and cannot appear below degree 197 on this grid. For each $y>0$, secant slopes of $t\mapsto y^t$ from zero to successive positive integers increase, strictly if $y\ne1$. At $y=0$ the slopes are $-1/n$. Because $\mathbb E Y<1$ the expectations increase strictly. Differentiating their weighted average with respect to log drive gives twice their covariance with $n$, which is positive. Also $B(x)$ is proportional to $x^2\int_{-1}^1 e^{xt}\sqrt{1-t^2}\,dt$. Its logarithmic slope in $x$ is at most $2+x$, below 197 on $0<x\le12$. The normalized advantage is strictly increasing there.

Thus there is only one end of strongest-tone optimality in the band, if it ends at all. This property is specific to comparison with the pure leader. Two distributed waveforms need not obey it. If a feasible rival wins while the leader still has strictly negative tangent Hessian, a switch occurred earlier. By strict negative curvature at the switch, a fixed neighborhood of the leader contains no other competitive point for all nearby drives. Compactness gives a distinct maximizer at the switch by taking limits of optimizers from above. This proves a finite jump, even without knowing which distributed waveform wins.

## 2. Compute the first locally unstable direction

Use received coordinates $y_j=r_j u_j$ off the leader and $u_i=\sqrt{1-D(y)}$ with $D(y)=\sum_{j\ne i}y_j^2/q_j$. Write $C_j(t)=\cos((1457+j)t)$ and $\langle\cdot\rangle$ for averaging with density proportional to $e^{x C_i}$. Set $\eta=2I_1(x)/(x I_0(x))$. Off-leader first derivatives vanish. The Hessian of $F_x/I_0(x)$ in these coordinates equals $x^2K/2$ where

- $K_{jj}=1-\eta/q_j$.
- $K_{jk}=1-\eta$ for distinct $j,k$ with $j+k=2i$ and zero otherwise.

Indeed $\langle C_j^2\rangle=1/2$, the paired off-diagonal moment is $I_2/(2 I_0)$ and $I_2/I_0=1-\eta$. The scalar $\eta$ decreases strictly from 1 to 0 because it is the $w_n$ weighted mean of $1/(n+1)$ including $n=0$. For a single index the critical value is $q_j$. For a reflected pair it is $(q_j+q_k-2q_jq_k)/(1-q_jq_k)$ by setting the determinant to zero. The largest critical value $a$ is the first reached. Write $\ell$ for the corresponding drive. Positive curvature above it has a nonnegative direction, since the off-diagonal elements are nonnegative. Both the sign of the Hessian and the contraction of the normalized gradient close to the leader follow from this test. In transmit coordinates the derivative of the normalized gradient on the tangent plane is the projected ambient Hessian divided by the radial multiplier. It is positive semidefinite and its largest eigenvalue is below one exactly in the negative-definite case.

## 3. Resonant perturbations at the local threshold

At $x=\ell$ take a nonnegative null direction $v$ of $K$ and put $P=\sum v_j C_j$. First check all critical blocks together. If any product of three critical cosines contains a harmonic of the leader, choose $v$ positive on those blocks. The third-order coefficient is $\ell^3\langle P^3\rangle/6>0$ because $\langle C_iP\rangle=0$. This is the cubic test. Triplet passes it by $7+7=1+13$.

Otherwise choose a critical block at distance $d$ from the leader. Try $y=t v+t^2 w$ where $w$ lies on the doubled lag $2d$, if present. A critical doubled block would have passed the cubic test when the two blocks mix. The code checks negative definiteness before using the inverse. Set $D=D(v)$, $X=\ell^2$ and

$$
A=\frac{\langle P^4\rangle}{24}-\frac{D\langle C_i P^2\rangle}{4\ell}
  +\frac{D^2(1-a)}{8 X},\qquad h_j=\frac{\langle P^2 C_j\rangle}{2\ell}.
$$

Expanding $\sqrt{1-D(y)}$ through fourth order gives the $t^4$ coefficient of $(F_\ell/I_0(\ell)-1)/\ell^4$ as

$$A+h^\top w+\frac{w^\top K_{2d}w}{4 X}.$$

The $D^2$ term uses $\langle C_i^2\rangle=1-a/2$ and $\langle C_i\rangle/\ell=a/2$. The leading mixed term comes from $P^2\sum w_j C_j$, while $\langle C_i C_j\rangle=0$ for these off-leader indices. Because $h\ge0$ and $(-K_{2d})^{-1}$ is entrywise nonnegative, $w=2 X(-K_{2d})^{-1}h$ is feasible for small positive $t$. The resulting coefficient divided by $D^2$ is

$$
\Gamma=\frac{A+Xh^\top(-K_{2d})^{-1}h}{D^2}.
$$

With no doubled lag the second term is zero. A positive coefficient produces a higher value at $\ell$, hence a higher value already just below it. Section 1 proves the jump. A nonpositive coefficient gives no global decision.

For a lone critical tone $j$, let $c=q_j=a$ and suppose $k=2j-i$ exists with $q=q_k<c$. Even restricting $w$ to that one index suffices for the paper's test. Set $v_j=\sqrt c$ so $D=1$. Then $\langle P^4\rangle=3c^2/8$, $\langle C_i P^2\rangle=c^2\ell/4$, and $h_k=c^2/16$. Optimizing $c^2w_k/16-(c/q-1)w_k^2/(4X)$ gives exactly the boxed inequality on page 11. A convenient reading is that a sufficiently strong third tone, at the right spacing, can change the global transition before it changes the local Hessian.

## 4. Verification and what to read from the files

Run **python -B resonance.py** beside channel_map.py. Keep assertions enabled. The script reads the 68 nominal shapes, brackets the local threshold, and uses rational arithmetic for the sign test. In a paired null direction choose the first entry as 1 and the other as $(a/q_j-1)/(1-a)$. The moment calculation enumerates all signs of each cosine product and retains sums equal to multiples of the leader harmonic. Divide odd products by $\ell$ and leave even products unchanged. The corresponding five weights from orders zero to four are

$$
1,\quad a/2,\quad 1-a,\quad a/2-4(1-a)/X,\quad 1-4a+24(1-a)/X .
$$

These follow from the Bessel recurrence. Each is affine in $1/X$, so interval endpoints suffice. The doubled-lag inverse has nonnegative entries. The lower and upper columns of resonance.csv are rational enclosures of the reported coefficient. The status counts are one cubic, three quartic, 59 inconclusive, four tied leaders, and one local threshold above 12. These are sufficient tests only.

| Profile | Critical offsets | Additional offset | Approximate coefficient | What follows |
|---|---|---|---:|---|
| H45 | 8 | 15 | +0.018667 | An abrupt switch before the local threshold |
| W36 | 11 | 7 | +0.067843 | Same conclusion, also found by a strongest-gains rival |
| W19 | 0 and 8 | 12 | +0.003920 | A switch below the main −20 dBm study window |
| Triplet | 7 and 13 | coupled at order three | positive cubic | The exact tie is proved separately |
| W13 | 9 | no doubled offset | −0.012412 | An independent 14-tone rival still proves a jump |

The order_check.csv comparison swaps only offsets 6 and 15 on H45. It preserves the critical direction and local threshold. The coefficient falls to −0.017494. This is a change in the local nonlinear interaction. It does not establish that the permuted link has a continuous transition.

For the three positive fourth-order tests, the program also searches 70 simple perturbations inspired by the proof. Rounded integer rays are proposals. In resonance.csv the field received_ratios gives their unnormalized **received** amplitudes $p$. The actual unit direction is $u_j=(p_j/r_j)/\sqrt{\sum p_k^2/q_k}$. At rival_x the sum through balanced order 16 evaluated by integer convolution is a strict lower bound exceeding the upper enclosure of $I_0$. The ray then beats the leader up through the local threshold. The displayed dBm values are approximations. Use the exact rational drive fields for comparisons. This independent finite-rival check avoids relying on the practical size of an asymptotic neighborhood.
