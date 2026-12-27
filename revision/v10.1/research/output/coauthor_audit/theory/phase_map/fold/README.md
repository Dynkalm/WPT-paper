# Three thresholds from the fourth-order waveform objective

## Scope and units

This is an exact result for the polynomial $J_4$, the Taylor truncation of the period average **before** taking its logarithm and dropping its constant. The full exponential model has additional terms. Its operating thresholds require separate checks.

Take offsets $1,7,13$ with normalized gains $1,\sqrt{\rho},\sqrt{\rho}$ in that order. All other gains are positive and at most $\sqrt{\rho}/4$. The same argument works for any complete three-member progression on the grid, meaning all in-band offsets in its residue class are included. Let $b=xr$, $x=\max b_i$, $S=x\|r\|_2$, and $0<\rho<1$. The numerical example uses $\rho=3/4$ and tail gains $0.08$. At $V_d=0.027153$ V and $R_s=50\,\Omega$ the RF ceiling is $V_d^2x^2/100$ W. Maximize

$$\frac{64J_4}{x^4}=\frac{16}{x^2}\|r\odot u\|_2^2+\|(r\odot u)*(r\odot u)\|_2^2,\qquad u\ge0,\quad \|u\|_2=1.$$

The convolution is linear. Every nonzero ray improves strictly with radius. Full power is necessary.

## 1. Why the three-tone reduction is exact

Fix unit directions on the strong and remaining tones separately. Let $A,B$ be their gain-weighted, zero-padded vectors. Write $t$ for power on the remaining tones and $m=\|A\|^2\ge\rho,\ n=\|B\|^2\le\rho/16$. The received vector is $\sqrt{1-t}A+\sqrt tB$. The quadratic score decreases strictly with $t$. The quartic score equals

$$p(1-t)^2 + r_0t(1-t) + s_0t^{3/2}\sqrt{1-t} + h t^2.$$

Indeed $\langle A*A,A*B\rangle=0$ by the residue-class property. Nonnegative coefficients and the convolution bound $\|A*B\|_2\le\|A\|_1\|B\|_2$ give

- $p=\|A*A\|^2\ge m^2$ and $h=\|B*B\|^2\le13 n^2$.
- $r_0=4\|A*B\|^2+2\langle A*A,B*B\rangle$ lies in $[4mn,(12+2\sqrt{39})mn]$.
- $s_0=4\langle A*B,B*B\rangle\le4\sqrt{39}\sqrt m\,n^{3/2}$.

For $w=\sqrt{t/(1-t)}$, the derivative of $t^{3/2}\sqrt{1-t}$ is $(1-t)w(3-w^2)/2\le1-t$. Thus the quartic derivative is at most $(-2p+r_0+s_0)(1-t)+(2h-r_0)t<0$. Indeed $(r_0+s_0)/m^2\le(12+2\sqrt{39})/16+4\sqrt{39}/64<2$ and $2h\le26n^2<4mn$. All local maxima therefore lie on the strong triple. At an interior triple point, first derivatives into missing tones and their mixed derivatives with the strong coordinates vanish by support. The omitted tangent block has strictly negative curvature on all signed vectors by replacing the tail direction with its absolute value in the upper bound.

## 2. Collapse the remaining angular variable

Let $z=u_7^2+u_{13}^2$ be the transmitted fraction off the leader. Set $\delta=1-\rho$, $E=1-\delta z$, $q=\rho z/E$. Divide the three received amplitudes by $\sqrt E$ to obtain $(a,b,c)$ with $a^2=1-q$, $b^2=q-c^2$. The quartic term is $E^2(1+2R)$ with

$$R=(a+c)^2b^2+a^2 c^2.$$

For $0<q<1$, $R_c=2[q(a+c)-3ac^2-2c^3]$. There is exactly one critical point in the open interval $0<c<\sqrt q$ and it is a strict angular maximum. The cubic is positive at zero and negative at the right endpoint with exactly one positive zero. Neither endpoint can be a local maximum at this $q$. Parametrize that zero by $y=c/a$:

$$M=3y^2+2y^3,\quad D=1+y+M,\quad q=M/D,\quad z=M/[M+\rho(1+y)],\quad b^2=a^2y^2(2+y)/(1+y).$$

At $z=1$ a positive mixture of the runners has an improving missing-leader derivative. Either pure runner improves by mixing in the leader. It remains to compare the leader at $z=0$ and the angular maximum on $0<z<1$.

## 3. A concavity identity and a generic fold

Let $H(q)=1+2\max R=1+2(1-q)^2 y^2[1+(1+y)(2+y)]$, $G(z)=E^2 H(q)$. After subtracting the leader's score the optimized objective is exactly

$$G(z)-1-Cz,\qquad C=16(1-\rho)/x^2.$$

The derivative $G'$ is strictly concave. To check this, put $N=(1-y^2)(1+3y+y^2)$, $U=M'D-MD'=6y+9y^2+4y^3$, $V=N'D-ND'=2-6y-24y^2-22y^3-12y^4-6y^5-2y^6$, with polynomial primes in $y$. Then

$$H_q=2N/D,\quad H_{qq}=2V/U,\quad H_{qqq}=2D^2(V'U-VU')/U^3.$$

The coefficients of $V'U-VU'$ in ascending powers are $-(12,36,114,216,318,360,270,120,24)$. Direct differentiation gives

$$G'=-2\delta E H+\rho H_q,\quad G''=2\delta^2H-2\delta\rho H_q/E+\rho^2 H_{qq}/E^2,\quad G'''=\rho^3H_{qqq}/E^4<0.$$

As $z$ increases from 0 to 1, $G''$ decreases from $+\infty$ to $-\infty$, $G'(0)=4\rho-2$ and $G'(1^-)=-\infty$. The following slopes are strictly ordered.

1. $C_f=G'(z_f)$ where $G''(z_f)=0$.
2. $C_g=G'(z_g)=[G(z_g)-1]/z_g$ where $z_g>z_f$. The equation $zG'-G+1=0$ has just one interior solution since its derivative is $zG''$, its initial value is zero and its limit at one is negative infinity. The secant slope increases to this unique maximum and then falls.
3. $C_l=4\rho-2$.

Indeed $C_f>C_g>C_l$ by strict increase and decrease of $G'$. Each positive slope gives a drive $x_i=\sqrt{16(1-\rho)/C_i}$. Nonpositive slopes denote events that never occur at finite positive drive. For $\rho>1/2$ the three thresholds are finite and $x_f<x_g<x_l$.

At $x_f$, the scalar stationarity equation $G'(z)-C=0$ has a double root with second derivative $G'''(z_f)<0$ and parameter derivative $32(1-\rho)/x_f^3>0$. The nonzero angular curvature and negative missing-tone block prove a nondegenerate saddle-node on the full sphere. For $x>x_f$, its larger root is a strict local maximum. The smaller root is a saddle until it reaches zero at $x_l$. The leader remains a strict maximum until $x_l$. At equality the gain $G(z)-1-C_l z$ is already strictly positive for small $z>0$, as $G''>0$ there. The global exchange at $x_g$ is unique, with a positive power jump $z_g$. Its score difference crosses transversely since its derivative with respect to $C$ is $-z_g$.

The fold and the equality of the two maximizing values separately persist under sufficiently small gain perturbations by the implicit function theorem. The leader's double tangent degeneracy at $x_l$ can split under perturbations. Do not extrapolate the exact equal-runner event formulas to a perturbed link.

## 4. What the thresholds imply for a transmitter

| Drive for $\rho>1/2$ | Strongest tone | Distributed maximum |
| --- | --- | --- |
| $0<x<x_f$ | unique global | absent |
| $x_f<x<x_g$ | unique global | locally stable, inferior |
| $x_g<x<x_l$ | locally stable, inferior | unique global |
| $x>x_l$ | unstable | unique global |

At birth the degenerate point is no local maximum. At exchange the two distinct maxima tie. Local curvature alone can delay the correct switch. This theorem counts local maxima. It does not claim to count every boundary stationary point.

## 5. Reproduction

Run python -B quartic.py with assertions enabled in this folder. It uses standard Python rational arithmetic, bisecting the fold and exchange equations without a numerical optimizer. The file intervals.json records outward rational brackets for y, z, C, x², S² and RF ceiling watts. The fold ceiling uses the left tangent upper bound on the concave G'. The exchange ceiling uses monotonicity to the right of the fold. The file quartic_map.csv gives numerical display points for squared gain ratios from 0.450 to 0.999 in steps of 0.001. Blank cells correspond to absent finite events in the quartic model. The files events.csv and branches.csv give rounded display values. Each branch row gives the drive and the three nonzero transmit power fractions, with margin in units of $64/x^4$ times the objective difference from the leader. The output does not imply a calibrated DC power guarantee.

## 6. Changing the channel can remove entire events

For this three-gain progression with weak tails, the quartic model itself admits a channel classification. Write $d=(1-\rho)/\rho$. Then $G=H/(1+d q)^2$ and the map from $z$ to $q$ is increasing. A finite-drive birth requires and suffices that $G'>0$ somewhere. A finite-drive exchange requires and suffices that $G>1$ somewhere. Thus the respective events occur exactly when

$$d<d_f=\max_{0<q<1}\frac{H'}{2H-qH'},\qquad d<d_g=\max_{0<q<1}\frac{\sqrt H-1}{q}.$$

Here $2H-qH'=2Z/D^2>0$ with $Z=1+2y+10y^2+17y^3+27y^4+31y^5+15y^6+2y^7$. Differentiating the first ratio gives the sign of $P=2HH''-(H')^2$. It decreases strictly from positive infinity since $P'=2HH'''<0$, and is negative at $y=1$ where $H'=0$. The same sign controls the curvature of $\sqrt H$. Consequently the second ratio has a unique maximum at a larger $q$ where $2H-qH'=2\sqrt H$. This follows by differentiating $q(\sqrt H)'-(\sqrt H-1)$, which increases then decreases and is negative at $y=1$. At that maximizer both displayed ratio values agree. In particular $d_f>d_g>1$. The local threshold is finite exactly when $d<1$.

The thresholds in squared gain ratio are $\rho_f=1/(1+d_f)\simeq0.473138981582$, $\rho_g=1/(1+d_g)\simeq0.476173485428$, and $\rho_l=1/2$. The rational intervals for the first two are stored in ratios.json. The checks use $H'/(2H-qH')=ND/Z$ and positive factor bounds for $0<y<1$.

| Channel | Events at finite drive in the exact quartic model |
| --- | --- |
| $0<\rho\le\rho_f$ | None. The leader is always the only maximum. |
| $\rho_f<\rho\le\rho_g$ | A distributed maximum appears and always loses. |
| $\rho_g<\rho\le1/2$ | A distributed maximum appears and becomes globally superior. The leader stays locally stable. |
| $1/2<\rho<1$ | Birth, exchange and local instability all occur. |

This analytical phase map concerns the polynomial. Extending a finite Taylor truncation to large drive can mislead. In the full exponential model a unique positive leader with at least one other positive gain always loses local stability at a finite drive on the specified RF grid. The fourth-order model cannot reproduce that fact when $\rho\le1/2$.

For the restricted-start optimization theorem at $\rho=3/4$, see INITIALIZATION.md.
