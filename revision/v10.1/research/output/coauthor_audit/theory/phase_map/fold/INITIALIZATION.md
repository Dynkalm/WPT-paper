# Which solution does normalized-gradient iteration select?

This addendum applies to the same exact $J_4$ example as README.md, with $\rho=3/4$, any $x>0$ and all tail gains $\le\sqrt\rho/4$. Keep the strongest tone as a candidate. Also run normalized-gradient ascent starting at either uniform amplitudes or channel-matched amplitudes **restricted to the three strong tones** at offsets 1, 7 and 13. These two starts have the same limit for every drive. Choosing the better of that limit and the strongest tone always recovers a global optimum of $J_4$ on the full 16-tone problem. This analytic result does not assume convergence from every positive 16-tone initial vector.

## Ratio dynamics

The strong triple is invariant, since all linear combinations $i+j-k$ of strong offsets that lie in the band belong to the triple. Write the ratios of received amplitudes to that of the leader as $(s,y)=(\sqrt\rho u_7/u_1,\sqrt\rho u_{13}/u_1)$. Direct differentiation gives

$$\tau=8/x^2,\quad K=\tau(1+(s^2+y^2)/\rho),\quad D_0=K+1+2s^2+2y^2+s^2 y,$$
$$s^+=\rho s(K+2+s^2+2y^2+2y)/D_0,\qquad y^+=\rho[y(K+2+2s^2+y^2)+s^2]/D_0.$$

Restricted uniform gives $s=y=\sqrt\rho$ and restricted MRT gives $s=y=\rho$. The following invariant rectangle locates their common limit.

## Monotonicity in each update's own coordinate

On $[0,1]^2$, $s^+$ is increasing in $s$ and $y^+$ is increasing in $y$. To verify the first fact, write $s^+/\rho=s(N+Ms^2)/(D+Es^2)$ where

$$D=\tau(1+y^2/\rho)+1+2y^2,\quad N=D+1+2y,\quad M=1+\tau/\rho,\quad E=M+1+y.$$

Here $N/D<3$ and $E/M\le3$, so $NE<9MD$. The derivative numerator $ND+(3MD-NE)s^2+ME s^4$ is positive by $ND+ME s^4\ge2\sqrt{NDME}s^2$ and $3MD-NE+2\sqrt{NDME}>0$.

For the second fact write $y^+/\rho=(A y+B y^3+d)/(C+d y+E y^2)$ with $d=s^2$, $B=1+\tau/\rho$, $E=B+1$, $C=1+\tau+E d$, $A=C+1$. The derivative numerator is

$$AC-d^2-2Edy+(3BC-AE)y^2+2Bdy^3+BEy^4.$$

The first three terms sum to at least $1+C$ by $C^2\ge1+2Ed+E^2d^2$. Also $3BC-AE=(2B-1)C-B-1\ge-1$. This proves strict positivity.

## Invariance and convergence

For all $x$, the upper faces $s=1$, $y=1$ satisfy $s^+\le\rho(1+1/3)=1$ and $y^+=\rho$, respectively. Hence $[0,1]\times[0,7/8]$ is invariant. For $x<x_f$ it has no positive fixed points by the scalar fold proof. At $s=0,y>0$ the second ratio decreases strictly since $2\rho-1-(1-\rho)\tau<0$. At $y=0,s>0$ the next $y$ is positive. The origin is the sole fixed point.

For $x\ge x_f$, put $y_f\in(.137,.139)$ for the fold ratio and $s_f^2=y_f^2(2+y_f)/(1+y_f)\in(.035,.037)$. The threshold satisfies $\tau_f=C_f/[2(1-\rho)]<2.42$. Both starts lie in the smaller rectangle

$$[s_f,1]\times[y_f,7/8].$$

To check the lower faces it suffices to work at $\tau=\tau_f$. Both expressions $D_0(s^+/s-1)$ and $D_0(y^+-y)$ are nonincreasing in $\tau$, and they vanish at $(s_f,y_f,\tau_f)$ by stationarity. Put $\delta=1-\rho$. At $y=y_f$, the second expression has positive coefficient of $s^2$,

$$\rho-y_f(\delta\tau_f/\rho+2\delta+y_f)>0.$$

At $s=s_f$, the first expression is the concave quadratic in $y$

$$2\rho-1-\delta\tau_f-(2-\rho+\delta\tau_f/\rho)s_f^2+(2\rho-s_f^2)y-(2\delta+\delta\tau_f/\rho)y^2.$$

Its value at $7/8$ exceeds 0.09 using the bounds above. Its value at $y_f$ is zero. The own-coordinate monotonicity therefore proves invariance for every larger drive.

The larger positive branch is the only possible fixed point inside the smaller rectangle, including the double stationary root at birth. Indeed every positive stationary point satisfies the angular relation, $z$ increases strictly with $y$, and the smaller branch has $y<y_f$. Convexity of $J_4$ follows from its representation as the sum of positive second and fourth moments of a linear form. Its gradient is nonnegative on the orthant by the polynomial expansion. For $T=N(\nabla J_4)$ on the unit sphere,

$$J_4(Tu)-J_4(u)\ge\tfrac12\|\nabla J_4(u)\|\|Tu-u\|^2.$$

The gradient norm is bounded away from zero at fixed positive drive on this compact sphere. Every accumulation point is fixed, proving convergence.

Below birth the restricted starts converge to the strongest tone. At birth they converge to the degenerate stationary point. Between birth and exchange they converge to the inferior distributed maximum. Above exchange that same branch is globally best. This is why a strongest-tone comparison is needed even when very different seeds agree.
