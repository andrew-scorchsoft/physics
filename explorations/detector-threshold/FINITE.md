# How large a sample would test the crossing?

D58 · 27 December 2026 · Computer-assisted bounds on the predictions

At $R=4$ the two asymptotically equivalent prescriptions in [G21](../../papers/gravity/gravity-21) give very different finite answers. For example, at $T=100$ its explicit centre lies in $(4.919,4.928)$, while solving its leading standard deviation formula for one gives a rising crossing in $(8.479,8.493)$. Neither interval bounds the actual crossing.

**Finite obstruction.** For every $2\le T\le10^{1120}$, at least one of the following claims fails whenever the explicit centre is admissible.

* At that centre the actual standard deviation of the signed reading is within a factor $e$ of one.
* At the same point the leading standard deviation formula is within a factor $e$ of the actual standard deviation.

For $2\le T\le10^{10}$ at least one error exceeds **five** natural log units. Even a perfect evaluation of the limiting endpoint mass would leave the discrepancy. A simulation should solve the leading formula implicitly if it aims to test that formula near its own crossing.

**Size of that test.** At $\epsilon\le0.01$, a direct sprinkling of the full causal hull needs **over 349 billion points in expectation** even to reach the rising part of the leading formula within a factor $e$ of one. This applies also to the actual unit crossing **if** that formula is accurate there to one e-fold on its rising branch. We have no estimate deciding which extrapolation comes closer to the true crossing at these sizes.

## 1. The error from evaluating the face integrals too early

Use [LOCATION (1)–(2)](LOCATION.md), with $\lambda=\lambda_*$, $\gamma=4\lambda$, $a_0=5\lambda/4$, $a_1=3\lambda/4$. Write $\phi(d)=\exp[-\log^2(d(1-d))]$ on $(0,1)$. Then

$$
 K=\frac{m}{\kappa\lambda^4}
       \left(\frac{\lambda^3}{4\pi}\right)^{1/4}
       \int_0^1\phi(d)^4\,dd,
 \qquad 0.0002310<K<0.0002412.
$$

Indeed the fourth moment of the transverse profile is the square of this last integral. The enclosure uses [the spectral bounds](SPECTRAL.md) $5.23<m<5.46$ and $1.259323971<\lambda<1.259323973$. Define

$$
 I(a,z)=\int_0^1\phi(d)^2 e^{-2azd}\,dd,\quad
 H(z)=\tfrac94\log z-\log[K I(a_0,z)I(a_1,z)],\quad
 P_T(z)=\exp[\gamma z-\log T-H(z)].
$$

$P_T$ is the leading approximation to the standard deviation $\sigma_T$ of the **whole** signed reading. Put $x=\log T/\gamma$ and $Y=x+H(x)/\gamma$, the explicit prediction. Substitution gives the exact identity

$$
 -\log P_T(Y)=H(Y)-H(x)=:\Delta.
$$

In particular the error from the inversion step can be tested separately from any unknown remainder in the variance formula.

Under the probability density proportional to the integrand of $I(a_i,z)$ let $E_i$ and $V_i$ denote the mean and variance of $d$. Differentiation gives

$$
 H'(z)=\tfrac9{4z}+2\sum_i a_i E_i>0,\qquad
 H''(z)=-\tfrac9{4z^2}-4\sum_i a_i^2 V_i<0.
$$

The untilted mean is $1/2$ by symmetry and decreases under tilt. Thus $H'(z)\le 9/(4z)+2\lambda<\gamma$ for $z\ge1$, where $P_T$ increases. At $T=100$ direct interval evaluation bounds $Y$ as above and brackets $\log P_T=0$ by opposite signs.

For the uniform bounds let $H_-,H_+$ use the lower and upper limits of $\lambda$, both with $m=5.46$. At fixed mass $H$ increases with $\lambda$, since $K$ decreases and so do both integrals. At fixed $x,\lambda$ the smallest gap uses the largest mass, since the additive term $-\log m$ cancels in a difference at fixed arguments and increasing $m$ reduces $Y$. On $[a,b]$ with $H_-(a)>0$, concavity bounds the gain from a fixed positive increment below by the gain at $b$. Hence

$$
 \Delta\;\ge\;
 H_-\left(b+\frac{H_-(a)}{4\lambda_{\max}}\right)-H_+(b).
$$

Bisection gives the following bounds on **whole intervals**. The ranges in $T$ follow by combining successive rows and using the bounds on $\gamma$.

| Range of $x$ | Panels | Lower bound for $\Delta$ | Hence also throughout |
| --- | ---: | ---: | --- |
| $[1/8,5]$ | 11 | $10$ | $2\le T\le10^{10}$ |
| $[5,512]$ | 8 | $2$ | $2\le T\le10^{1120}$ |
| $[512,1750]$ | 7 | $1$ | $2\le T\le10^{3828}$ |

At $Y\le T$, the two absolute log errors in the opening claims sum to at least $\Delta$ by the triangle inequality. If $Y>T$ the prescribed point already lies outside the experiment. There is also a version in terms of an actual unit crossing $X_*$, whenever one exists. On these ranges $Y-1/\gamma>1$. If $|X_*-Y|\le1/\gamma$, then monotonicity of $P_T$ above one and of $H$ gives

$$
 \log P_T(X_*)\le\log P_T(Y+1/\gamma)\le-\Delta+1.
$$

So for $\Delta>2$ the formula misses by more than one e-fold at the true crossing, or the proposed centre misses by more than one **limiting** width. This does not assume the limiting slope is the actual finite slope.

**An error-controlled inversion.** For $T\ge2$ start at $Y_1=Y$ and iterate $Y_{n+1}=x+H(Y_n)/\gamma$. The lower endpoint check at $x=1/8$ gives $H(x)>0$ and $Y>1$. Thus $Y_2>Y$ and the increasing map has derivative bounded on $[Y,\infty)$ by $\alpha=1/2+9/(4\gamma Y)<1$. The rising root of the approximation lies in
$$
 [Y_n,\ Y_n+(Y_{n+1}-Y_n)/(1-\alpha)],\qquad
 -\log P_T(Y_n)=\gamma(Y_{n+1}-Y_n).
$$
This bounds the numerical inversion error alone. Check that the root lies in $X\le T$ before using it as a target.

## 2. Necessary sample sizes for the implicit target

Use $L=T/X=\epsilon^{-1/2}$, so $\rho=T^4 L^2=L^6 X^4$ in window units. Choose $L\ge L_0$. To test $|\log P_T(X)|\le1$ on the rising branch one needs $X\ge9/(4\gamma)>0.4$ by the derivative above. This qualification excludes a spurious divergence of the approximation at zero. Also

$$
 \log P_T(X)\le 4\lambda_{\max}X-H_-(X)-\log(L_0 X).
$$

The right side is convex. At $0.4$ and the stated lower endpoint for $X$ in each row it is strictly below $-1$, hence so throughout the intervening interval. The choice $L_0=10$ is an illustrative noise cut, with no assertion that the asymptotic error is small there.

| $L_0$ | Necessary $X$ | Necessary $T$ | Expected points in full hull exceed |
| ---: | ---: | ---: | ---: |
| 1 | $>7.43$ | $>7.43$ | $2.43\times10^5$ |
| 5 | $>7.92$ | $>39.6$ | $4.91\times10^9$ |
| 10 | $>8.13$ | $>81.3$ | $3.49\times10^{11}$ |
| 20 | $>8.33$ | $>166.6$ | $2.46\times10^{13}$ |
| 100 | $>8.81$ | $>881$ | $4.81\times10^{17}$ |

For $L_0=10$, $\rho>4.36\times10^9$. The diamond between the extreme positions at zero transverse displacement alone has volume $\pi 4^4/24$, giving over $1.46\times10^{11}$ expected points. Its interior is in the hull by continuity from the open supports.

For the full hull let $s$ be the first spatial coordinate and $r$ the Euclidean distance of the other two to their unit square. Put $d(s)=(|s|-1/2)_+$. The available lab time has length

$$
 \left(5-\sqrt{d(s)^2+r^2}-\sqrt{d(4-s)^2+r^2}\right)_+ .
$$

This follows by taking the earliest possible source time and latest receiver time, and minimising each spatial distance separately. The transverse area measure has a unit atom at $r=0$ and density $4+2\pi r$ for $r>0$ by the four strips and four quarter circles. Reflect about $s=2$. On $[-1,2]\times[0,2]$ use mesh $1/256$ in both variables. In each cell bound each distance by its largest endpoint value and take the upper radial endpoint. Round each square root upwards to the next mesh unit and use $\pi>3.14$ for the annular areas. The atom uses the exact longitudinal bounds. Doubling the resulting lower sum gives volume above $80.27$, and the table uses only $80\rho$. These are expected process sizes, with no claim about the memory or time complexity of other algorithms.

## Checks and open questions

Run `python explorations/detector-threshold/check_feasibility.py` from the repository root with python-flint 0.9.0. The [certificate](check_feasibility.py) uses 96-bit balls and validated complex quadrature on $[q,1-q]$, $q=2^{-24}$, passing the analyticity test to the logarithm. The omitted tails for power $n$ cost at most $2q\exp(-n\log^2 q)$. A separate floating-point integration after $d=e^{-t}$, splitting at the saddle of the simplified cost, gave the same centres at $T=100$ to the precision displayed. No detector data enter these checks.

The remaining question is a bound for $\log\sigma_T-\log P_T$. One possible comparison for [the projected renewal sum](CENTRE.md#2-the-projected-propagation-density) is to use the same exponential tilt on both sides. At fixed total longitudinal null displacements and step count the limiting projected law then gives two independent uniform simplex vectors. Each finite step inserts a radial truncation factor from the upper limit of the integral in $f_L$. Can the resulting error be controlled after integrating the actual ends? Even an exact central projection would leave the finite-frequency endpoint replacement, transverse overlap and discarded signed chain terms in [the full reduction](REDUCTION.md) to bound.
