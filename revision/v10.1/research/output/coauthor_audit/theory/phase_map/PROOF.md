# Full exponential model on the three strong tones

This guide explains the computer-assisted parts of the phase diagram. The full-model result proves an actual fold, its connection to the global exchange, the exact number of global solutions at exchange, and the separate local threshold. It does not assert that every stationary branch at every drive was enumerated.

## 1. Why the 16-dimensional problem can be reduced near the events

The strong offsets are 1, 7 and 13, or absolute harmonics 1458, 1464, 1470. They are precisely the in-band multiples of six. Their gain ratios are $1,\sqrt{3/4},\sqrt{3/4}$. Every other ratio is $0.08$. The full normalized gain norm is $R=\sqrt{2.5832}$.

For fixed nonnegative unit directions in the two groups, let $A$ and $B$ be their gain-weighted cosine sums. Write $g=x(\sqrt{1-t}A+\sqrt t B)$, where $t$ is power on the weak group. Every cosine product has nonnegative period mean. Thus $E[Ae^g]\ge x\sqrt{1-t}E A^2$ and $E A^2\ge .75/2$. The weak term has $E[B\exp(x\sqrt{1-t}A)]=0$ by residues. Integrating its exponential derivative gives $E[B e^g]\le x\sqrt t e^{xR}E B^2$ and $E B^2=.08^2/2$. Hence

$$\partial_t E e^g\le (x^2/4)(-.75+.08^2 e^{xR})<0\quad (0<x\le 2).$$

This eliminates all local maxima with positive weak power in the event range. For signed weak directions at $t=0$, the same estimate holds for the second variation using the squared term. Strong-to-weak mixed derivatives vanish by the same residues. This gives negative curvature in omitted tangent directions. The strong face remains invariant under the normalized gradient.

## 2. Angle variables and exact RF derivatives

Write $u=(\cos a,\sin a\cos b,\sin a\sin b)$ on the strong triple, $a,b\in[0,\pi/2]$, and $f(a,b,x)=F_x(u)$. The script rf_events.py encloses its value and derivatives through fourth order at rational centers. Lowercase b here denotes an angle only. If $A,B,C$ denote the three exponent amplitudes, the balanced Fourier contribution is

$$I_0(A)I_0(B)I_0(C)+2\sum_{k\ge1} I_k(A) I_{2k}(B) I_k(C).$$

Indeed equal counts of positive and negative frequencies imply net indices $(k,-2k,k)$. The first unbalanced terms have degree at least 197 on the full grid. Omitting $k>16$ omits balanced terms only from degree 68 on. For every derivative through order four, the discarded absolute error is at most $4\cdot68^4 4^{68}/68!<10^{-35}$. To see this, use the product rule on the original exponential series. At each non-differentiated or differentiated factor the sum of absolute RF Fourier coefficients is below 4 by Cauchy–Schwarz and the angle chart, and degree $n$ introduces at most $n^4$ assignments. Bound the remaining series by a geometric sum.

Arithmetic uses outward integer intervals at scale $10^{50}$. Signed products and reciprocals use floor and ceiling. Sine and cosine use alternating Taylor terms through indices 22 and the first neglected term is smaller than one unit for arguments below 1. Bessel series through index 26 have residual at most $2/(27!)^2$ for arguments below 2. The derivatives use shifted Bessel orders via repeated differentiation of the integral, equivalently $I_k'=(I_{k-1}+I_{k+1})/2$. All numbers from a floating-point Newton solve or inverse matrix are proposals. The final contraction tests certify them independently.

## 3. Enclosed events

At the fold solve $(f_a,f_b,f_{aa}f_{bb}-f_{ab}^2)=0$. At exchange solve $(f_a,f_b,f-I_0(x))=0$. In both cases, with system $V$, use the map $p\mapsto p-A V(p)$ on a cube of radius $10^{-15}$. The implementation verifies $\|I-A DV\|_\infty<1$ throughout and $\|A V(p_0)\|_\infty<(1-\|I-A DV\|_\infty)10^{-15}$ with a common upper norm bound. The inequality implies $A$ is invertible. Existence and uniqueness within the box follow by contraction.

All derivatives of the exponent through order five have magnitude below 3 for $1.5<x<1.7$, and at $x=1.7$, since trigonometric chart derivatives have norm at most one. Bounds for third, fourth and fifth derivatives of $f$ are 1200, 7000 and 40000 from the exponential derivative polynomials at 3 times $e^3$. For example the fifth is at most $e^3(3^5+10\cdot3^4+25\cdot3^3+15\cdot3^2+3)$. The root boxes in rf_events.json include bounds for $f_{bb}<0$. Locally eliminate $b$ by $f_b=0$ and denote the reduced objective by $\phi(a,x)$. Put $k=-f_{ab}/f_{bb}$.

- $\phi_{aa}=f_{aa}+k f_{ab}$.
- $\phi_{ax}=f_{ax}+k f_{bx}$.
- $\phi_{aaa}=f_{aaa}+3k f_{aab}+3k^2 f_{abb}+k^3 f_{bbb}$.

At birth, $\phi_{aa}=0$, $\phi_{ax}>0$ and $\phi_{aaa}<0$, so a saddle and maximum appear as drive increases. The score there is strictly below the leader. At exchange the Hessian is negative definite and $f_x-I_1(x)>0$, giving a transversal crossing. At the leader there is no reflection of either strong runner. The weaker tones also have strictly negative transverse curvature throughout this range. Hence $8 I_1(x)=3x I_0(x)$ locates local escape. At equality the feasible cubic from offsets $1+13=7+7$ is positive if both runners are added in positive proportion.

## 4. Connection of the maximum to the tie

The 93 adjacent cells in continuation.json cover $a\in[.277,.370]$. For each fixed $a$, connect.py checks a contraction in $(b,x)$ for the two stationarity equations over a square of radius .0005. All interval estimates use Taylor expansion about the center through degree four in the original function followed by the fifth derivative remainder. The variation of the residual in $a$ enters the center motion explicitly. A bound on the contracted fixed point places it in the neighboring square at each shared edge. Both event enclosures belong to this connected graph.

Along this graph $x'(a)=-\phi_{aa}/\phi_{ax}$. The program checks $\phi_{ax}>0,\phi_{aaa}<0,f_{bb}<0$ on every cell. At every zero of $\phi_{aa}$, the total derivative of $\phi_{aa}$ along the graph is $\phi_{aaa}<0$ because $x'=0$. Thus it can cross only once. From the verified fold to the exchange the same strict local maximum persists with increasing drive.

## 5. Global exclusion

Use $h=\tan(a/2)$ and $l=\tan(b/2)$ in the unit square. The coordinates are $(1-h^2)/(1+h^2)$ and $2h/(1+h^2)$ times the two corresponding half-angle functions of $l$. For $X=1.6025708250531$, above the enclosed tie, exchange_bound.py computes a polynomial lower bound on

$$\frac{I_0(X)-F_X(u)}{h^2}(1+h^2)^{32}(1+l^2)^{32}.$$

Through degree 32 the constant RF coefficients are exactly the squared convolution norms in the balanced expansion. Group monomials by equal sums, and use an upper rational approximation for each runner gain. Subtract the pure leader monomials first. Every surviving mixed term has at least two off-leader factors. Thus division by $h^2$ is exact. The contribution of all higher degrees to $F_X-I_0(X)$ is at most $\epsilon h^2$, with $\epsilon=2\cdot4^{33}/[31!(1-4/32)]$. Indeed the off-leader exponent magnitude is at most $8h$, and the full exponent is bounded by 4 along the segment adding the other tones. Apply the second-order remainder to each degree. Pure-leader differences are nonpositive. Coefficient rounding at $10^{65}$ occurs before expanding factors that are nonnegative on the square.

Convert the cleared polynomial to tensor Bernstein coefficients by $t^j=\sum_i {\binom i j}/{\binom{64}j}\,B_{i,64}(t)$. A common denominator is immaterial for signs. Each dyadic subdivision uses exact integer midpoint de Casteljau matrices. Positive coefficients on a cell prove strict positivity everywhere there. The 84 excluded cells plus four retained patches cover the square. The patches lie within $10^{-6}$ per coordinate of the recorded half-angle center. For the exact tie solution those coordinates differ from the patch center by less than $10^{-11}$. The inverse half-angle map has slope at most two. On the resulting angle rectangle the Hessian stays strictly negative definite by the 1200 third derivative bound, as checked in rf_events.py. The interior stationary point therefore maximizes uniquely on the patch.

To transfer exclusions at $X$ to the slightly smaller true tie, write $Y=|\sum_j r_j u_j e^{ij\theta}|^2$. Normalize the difference $F_x-I_0(x)$ by $x I_1(x)/2=\sum_{n\ge1} n w_n$, $w_n=(x^2/4)^n/(n!)^2$. The balanced ratio is a weighted average of $(E Y^n-1)/n$, increasing with $n$ by successive powers and strictly so for any rival of a unique leader. The weights shift toward larger $n$ as $x$ increases. All remaining terms are nonnegative powers of degree at least 197. They increase after normalization on $0<x\le12$ since the denominator's logarithmic slope is at most $2+x$ from its representation as a constant times $x^2$ times a positive semicircle integral of $e^{xt}$. This also proves the one-loss property throughout the operating band. The strongest tone is uniquely best below the tie, shares global optimality with exactly one distinct waveform at it, and loses above. Compactness and the strictly negative leader curvature at the tie exclude a gradual departure from the leader.

## 6. A second global optimum check

At $x=1.700$, winner.py replaces the benchmark by the certified lower score of the MRT trajectory. It multiplies back by $h^2$, bounds the tail allowance with $h^2\le1$, and adds a rounded-down constant difference between the new benchmark and $I_0(1.7)$. The 53 excluded cells and two small remaining cells are recorded in winner.json. On the retained patch the total Hessian row perturbation is below .10. The trajectory is within $10^{-14}$ of its certified center and the angle reference within $10^{-12}$ of that center in Euclidean coordinates. The limit is on the triple by strict tail exclusion. With $\sin a>.49$ at the reference, both angles differ by less than $10^{-10}$. Strict concavity on the common angular rectangle containing both the limit and patch completes the proof. This procedure proves globality at this specified second drive, without assuming the branch was globally optimal on every intervening drive.
