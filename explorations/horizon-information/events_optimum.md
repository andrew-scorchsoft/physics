# How small can the peak future accretion rate be?

This answers the finite-radius question in [the event-horizon note](events.md), under its assumptions. The simple lower bound there gives the leading behaviour. At finite radius two different constraints can set the answer.

## Exact criterion

Fix the same $\Lambda>0$ and a smooth, exactly known, expanding dust record on the entire interval $[0,b]$, with $b>0$ and $R_b<R_N=1/\sqrt{\Lambda}$. This is a finite duration of continuous data. It includes the endpoint derivatives. Discrete or noisy area samples alone do not supply them. Allow the mass at the start to vary, subject to the positivity and smoothness conditions in the note. Require the comparison black hole to settle after finite advanced time to a subextreme static exterior. Impose $0\le m_v\le F$ from the last cut onwards, including that cut. No bound on derivatives of $m_v$ is assumed.

Let $p=R'(b)$, $h(r)=1-\Lambda r^2$ and $J=\int_0^b h(R(\lambda))\,d\lambda$. For a constant rate $F>0$ solve backwards from the limiting radius,

$$
-\frac{dY_F}{dr}=8rF-2h(r)\sqrt{Y_F},\qquad Y_F(R_N)=0.
$$

Define $F_*$ by $Y_{F_*}(R_b)=(Jp)^2$ and $F_b=-J^2 R''(b)/(4R_b)$. Both quantities are invariant under a common positive affine change of parameter.

**A smooth completion exists if and only if $F>\max(F_*,F_b)$.** The right side is an infimum. No allowed completion attains it. The same test for a cap covering the measured interval as well replaces $F_b$ by the maximum of $-J(u)^2R''(u)/(4R(u))$ over $0\le u\le b$, with $J(u)=\int_0^u h(R)\,d\lambda$.

## Proof

**The comparison solution.** Use $x=R_N-r$ as increasing variable. The right side is continuous and nonincreasing in $Y$, extending the square root by zero for negative arguments. A local solution exists, its derivative at every zero is positive and it stays positive for $x>0$. The bound $Y_F\le4F(R_N^2-r^2)$ gives continuation. The squared difference of two solutions for the same $F$ cannot increase, which proves uniqueness even at zero. For $F_2>F_1$ the difference starts increasing and has positive derivative at any zero. Consequently

$$
0< Y_{F_2}(r)-Y_{F_1}(r)\le4(F_2-F_1)(R_N^2-r^2)
$$

for $R_b\le r<R_N$. At $R_b$ the integrated square-root term is $O(\sqrt F)$ as $F\to\infty$ by the upper bound. Thus the solution increases continuously from zero to infinity with $F$, giving a unique $F_*$. The loss to the square-root term is strictly positive, so $F_*$ strictly exceeds the elementary lower bound.

**Necessity.** Write $P=R-\Lambda R^3/3-2m=SR'$. At the last cut $P_b=(J+C)p$ with $C>0$. The initial future flux is $-(J+C)^2 R''(b)/(4R_b)>F_b$. On the part with $P>0$, the identity in the note gives $d(P^2)/dr=2hP-8rm_v$ along the ray. If $P_b^2\ge Y_F(R_b)$ then $P^2-Y_F$ cannot decrease while nonnegative. More explicitly its derivative equals

$$
\frac{2h}{P+\sqrt{Y_F}}(P^2-Y_F)+8r(F-m_v).
$$

An integrating factor gives nonnegativity all the way to any proposed stopping radius $R_f<R_N$. There $P$ would vanish while $Y_F$ is positive, a contradiction. Thus $Y_F(R_b)>(Jp)^2$.

**Sufficiency.** The strict inequalities allow a small $C>0$ giving positive mass, $m_v(b)<F$ and $P_b^2<Y_F(R_b)$. Here $m_v(b)$ is evaluated at $v(b)$. For a cap over the record, uniform continuity on the compact interval also gives $m_v<F$ there. Continue the original smooth mass rate a short distance past the last cut. Blend it smoothly into $F$ with a monotone step flat at both ends. The initial strict inequalities for $P^2$ and radius persist over a sufficiently short transition by continuity.

Once the rate is $F$, the negative difference $P^2-Y_F$ stays at least as far below zero as at the end of the transition. Thus the first zero of $P$ must occur strictly before $R_N$. To see that it occurs at finite $v$, the equations are

$$
\frac{dR}{dv}=\frac{P}{2R},\qquad
\frac{dP}{dv}=\frac{h(R)}{2R}P-2m_v.
$$

The radius cannot grow to $R_N$ while the difference stays strictly negative, and a constant positive rate would make $m$ unbounded if $P$ remained positive forever at bounded radius. At the first zero $v_z$ the derivative of $P$ is $-2F$.

An abrupt stop at $v_z$ would lose smoothness. Instead taper the rate from $F$ to zero over a width $\delta$ starting at $\tau$, using a fixed smooth decreasing step flat at its ends and positive in its interior. For $\tau\in[v_z-2\delta,v_z]$ and sufficiently small $\delta$, all trials stay in $0<R<R_N$ near the transition. With the earliest start, the final $P$ is positive. Indeed the mass stays below the constant-rate trial, the radius stays at least as large by scalar comparison, and $r-\Lambda r^3/3$ is increasing there. With the latest start, $P$ starts the taper at zero and ends negative by the linear equation for $P$. Continuous dependence supplies a start time with final $P=0$. Integrating the same linear equation backwards from this zero gives $P>0$ throughout the taper. The mass then stays constant and the ray stays on the smaller static root. The causal argument in the note identifies this ray as the black-hole event horizon.

## Numerical checks and limits

With $H_\Lambda=1$, $a=1/y$ and starting density parameter $y_0=8$, the two restrictions exchange roles. The values below are numerical checks of the criterion.

| Ending $y$ | Elementary lower bound | $F_b$ | $F_*$ |
| --- | --- | --- | --- |
| 4 | 0.00723881 | 0.01293151 | 0.01271456 |
| 3 | 0.02130297 | 0.00702287 | 0.02211749 |
| 2.8 | 0.32901623 | 0.00522509 | 0.32905070 |
| 2.791 | 3.74610659 | 0.00514232 | 3.74610955 |

Run [events_optimum_check.py](events_optimum_check.py) to reproduce the table. We solved the backward equation and separately integrated the two advanced-time equations forwards with $P_b=Jp$ and constant rate, adjusting that rate until the first zero occurred at $R_N$. The two routes agreed within $4\times10^{-11}$ in these cases. This limiting trial uses $C=0$ algebraically to compute an infimum. It is outside the admissible family.

An exact criterion under bounded observational errors would need to range over the possible slopes and curvatures. A bound on how fast the incoming flux can change would also restrict the smoothing step. Neither question is answered here.

### A conservative check with noisy measurements

At known affine cuts $0=\lambda_0<\cdots<\lambda_j$, suppose $0<L_k\le R_k\le U_k<R_N$. For $0<i<j$, monotonicity and concavity imply

$$
J_i\ge\sum_{k=1}^i(\lambda_k-\lambda_{k-1})(1-\Lambda U_k^2),\qquad
p_i\ge\max(0,L_j-U_i)/(\lambda_j-\lambda_i).
$$

The first bound uses upper radii at right endpoints. The second uses a forward secant. Substitute these lower estimates and $L_i$ for $R_i$ in Proposition 2 of the [main note](events.md). This bounds the peak **after cut $i$**, which might still be before the final observation. The secant gives a rigorous lower bound on the slope without assuming a point estimate. This check need not give the optimal bound over all compatible records.
