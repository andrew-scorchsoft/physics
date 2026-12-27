# D98 · Endpoint and interpolation checks

I attacked the [signed test](signed.md) by allowing arbitrary concentrations between nodes and in the two collars, by testing equality in the threshold criterion and by checking the jumps at the measured radii. I found no counterexample under the stated requirement of smooth positivity on a neighbourhood of the closed interval and the full class of compactly supported tests.

## Why a concentrated compensating pulse cannot beat the bound

For $q>0$ a maximising $w$ has every entry positive. On an internal segment put $A=(1-t)F+tH e^d$, $B=(1-t)F+tH e^{-d}$. Direct differentiation gives $f^2=AB$ and
$$
\tfrac12(\log(A/B))'=FH\sinh(d)/(Lf^2),\qquad
f''=-F^2H^2\sinh^2(d)/(L^2f^3).
$$
These also cover $d=0$. Cauchy–Schwarz gives
$$
\int (zf-f')^2\ \ge\
\frac{(\Delta_i-\log(H/F))^2}{\int f^{-2}}
$$
for every candidate log slope, regardless of how fast it changes. The proposed $z_*$ attains this bound on the segment. A spike cannot evade it. The collar square is strictly positive since equality would make the positive radius proportional to a linear function vanishing at the outer endpoint. The stitched test belongs to $H^1_0$, and density applies since each proposed smooth positive radius gives bounded $r''/r$ on the closed interval. Thus the strict inequality at the maximiser really is necessary.

## Sign of the jump and smoothing

Write $D=q f'+z_*f$. On an open segment the equation in the proof gives, for $u=fv$,
$$
(z_*u-u')^2-(1+q)u'^2=-(fD v^2)'-qf^2(v')^2 .
$$
The integrated contribution at a node is therefore $(D^+-D^-)u_i^2/f_i$. Direct differentiation of $(1+q)(2FH\cosh d-F^2-H^2)/L$ in $F$ gives $2D_{\rm left}$ and in $H$ gives $-2D_{\rm right}$. This verifies the jump sign and multiplier without differentiating a variational optimum. Enlarging the collars first is legitimate by continuity of the maximum on the compact simplex. On the original interval $f$ then has positive minimum, making $\|u'\|_2\le C\|v'\|_2$ by the product rule and Poincaré inequality. Hence the negative bound is uniform relative to the derivative norm for every fixed passing $q>0$.

The effect of replacing $z_*$ by $\tilde z$ on the quadratic form is at most
$$
\|\tilde z-z_*\|_2
\left[\|\tilde z+z_*\|_2\|u\|_\infty^2+2\|u\|_\infty\|u'\|_2\right].
$$
The one-dimensional zero-boundary estimate controls both terms uniformly. Interior bump corrections preserve each required log increment exactly and vanish in $L^2$. Thus smoothing does not lose feasibility at a strict pass. Neither endpoint singularities nor a vanishing bump width at a node are needed.

## A separate test for a zero infimum

The distinction between a zero infimum and feasibility at $Q=0$ matters even for two readings. Set $r_0=r_{m+1}=0$ **only for this algebraic test**, leaving the geometric endpoints positive. The infimum is zero exactly when some choice of readings makes the successive secants of this extended list non-increasing. This is a linear feasibility problem in the radii.

Indeed, at fixed strictly positive $w$ the limit as $p\uparrow1$ is
$$
\sum_{i=1}^m w_i c_i,\quad
c_i=\frac1{r_i}\left(\frac{r_{i+1}-r_i}{l_i}-\frac{r_i-r_{i-1}}{l_{i-1}}\right).
$$
If arbitrarily small positive $q$ pass, take a convergent subsequence of their readings in the boxes. The limit is non-positive for every fixed positive $w$, so each $c_i\le0$. Conversely the interior edge term $2FH\cosh[p(\Delta_i-\log(H/F))]$ increases weakly with $p$. At the positive maximiser for any $0<p<1$ the value of $B_p$ is thus at most $\sum_i w_i c_i$. If all $c_i\le0$, at least one is strictly negative since $\sum_i r_i c_i=-r_m/l_m-r_1/l_0<0$. This proves strict passage for every positive $q$.

For readings $1,2$ with unit spacing and unit collars the extended secants are $1,1,-2$. Hence the infimum is zero. But a concave smooth interpolant requires first slope at least $1$, and its left tangent would force the endpoint radius to be non-positive. The $Q=0$ test correctly rejects it. One must not substitute $p=1$ at boundary weights or replace the collar's strict positivity by a weak condition when testing attainment.
