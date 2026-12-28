# The coefficient after infinite delay

Use [the short-pulse notation](short.md) and put $H=1+2\eta E$. There is one dimensionless constant $\kappa$ with
$$
0<\kappa<3/160,\qquad
\lim_{d\downarrow0}d^{-3}\mathcal R_\eta
   =\kappa\, B_\eta^2/H^5 .
$$
It is the final remaining energy of a linear characteristic problem of radius one with initial $\psi=-1/(2r^2)$ and no incoming radiation thereafter. The ratio of final to switch-off deficit tends to the same positive number $160\kappa/3$ whenever $B_\eta\ne0$. Finite-time convergence alone gives only one inequality.

## Linearisation on a fixed time interval

Reset time at switch-off. On each fixed $0\le t\le T$, $U/d^{3/2}$ converges uniformly on $0\le x\le1$ to the corresponding variable of the linear problem of radius $H$ with initial $\psi=-B_\eta/(2r^2)$ and no incoming radiation. Indeed $U=r p-\psi$ gives uniform initial convergence to $3B_\eta x^2/2$. The transport equation
$$
(\partial_t-cx^2\partial_x)U=(xc+x^2c_x)U-\int_0^x cU\,dx
$$
has uniformly bounded coefficients from the continuation bounds and outflow or tangency at both ends. Thus $\|U\|_\infty=O_T(d^{3/2})$ by Gronwall. Integrating from infinity gives $D=1+O_T(d^3)$ and $\mu=E+O_T(d^3)$, so $c,c_x$ differ from the linear coefficients by $O_T(d^3)$. Subtract the linear equation using the actual transport speed. The derivative of the smooth limiting solution stays bounded on each fixed interval by differentiating its equation. Gronwall gives the stated convergence. The linear equation extends across $H$ for convenience only.

Write $\delta(t)=E-M(d+t)$ and let $F(t)$ be the exterior energy of the limiting linear solution, with integrand $(1-H/r)\tau^2/4$. Then $\delta(t)/d^3\to F(t)$ since the energy integral in $x$ has integrand $cU^2/(2D)$ and endpoint tending to $1/H$. The same convergence holds for the exterior of any fixed $K>H$, including the squared norm of $p$ in $dr$ since $p=xU-\int_0^x U\,dx$. Thus $\limsup d^{-3}\mathcal R_\eta\le F(\infty)$.

## Why the linear energy leaves each bounded interval

All fields in this paragraph are linear. The horizon identity $F'=-\theta(t,H)^2/2$ follows from the test energy law, so $\theta(t,H)$ is square integrable. Fix $K>H$. On $[H,K]$, $c_r\ge\gamma=H/(2K^2)>0$. Consider $X(t)=\sup_{H\le r\le K} e^{-b(r-H)}|\tau(t,r)|$. Along an outgoing characteristic the weight is nonincreasing. Since $\theta_r=-c\tau/r$, the weighted absolute value of $\theta/r$ is bounded by $|\theta(t,H)|/H+C X(t)/b$. Backward rays stay inside the interval. The damped transport equation for $\tau$ therefore gives
$$
 X(t)\le e^{-\gamma t}X(0)+\int_0^t e^{-\gamma(t-s)}
 \left(|\theta(s,H)|/H+C X(s)/b\right)ds .
$$
Take $C/b<\gamma/2$ and apply Gronwall. The convolution with the resulting exponential tends to zero by splitting the square-integrable forcing into an initial interval and a small tail. Thus $\tau\to0$ uniformly on each bounded exterior interval, including its horizon endpoint. Also $\phi(t,K)\to0$. Integrate $\tau/r$ to a fixed large $L$, then use $|\phi(t,L)|\le C\sqrt{F(0)/L}$ by the exterior energy and $\phi(t,\infty)=0$, and finally let $L$ grow.

## What cannot return after a late reading

Return to either actual evolution and fix any reading time $T$. Let $r(t,y)$ be the outgoing ray from $y\ge K$ at $T$, with $K$ large. Its radius at $T+t$ is at least $K+t/8$, and the Jacobian $J_*=\partial_y r$ is between one and $\exp(C/K)$ by integrating $c_r$. Here $C$ is independent of $T,d,K$. The equation for $p$ gives
$$
 \partial_t(J_*p)=J_*Dm\psi/r^3 .
$$
Since $|\psi|\le C\sqrt{r\delta(T)}$ there by integrating $\tau/r$ from infinity, the right side has $L^2(dy)$ norm at most $C\sqrt{\delta(T)}(K+t/8)^{-2}$. The accumulated change in that norm is at most $C\sqrt{\delta(T)}/K$. At any finite time and lower endpoint $z\ge K$, integration by parts gives
$$
 \int_z^\infty \tau^2\,dr=\int_z^\infty p^2\,dr+\psi(z)^2/z .
$$
Apply this at the moving lower endpoint, use $c/(2D)\ge(1-C/K)/4$ there and change variables from $r$ to $y$. The reverse triangle inequality, followed by $t\to\infty$, gives
$$
 2\sqrt{\mathcal R_\eta}\ \ge\
 (1-C/K)\|p(T,\cdot)\|_{L^2(K,\infty)}-C\sqrt{\delta(T)}/K .
$$
Divide by $d^{3/2}$ and take the lower limit in $d$ at fixed $T,K$. On the right the fields are now linear. For this linear solution $\int_K^\infty p^2\ge4F(T)-4F_{[H,K]}(T)-\psi(T,K)^2/K$. First let $T\to\infty$ using local decay and only then let $K\to\infty$. This proves the reverse inequality without a uniform nonlinear decay theorem.

Finally rescale $r,t$ by $H$ and $\psi$ by $B_\eta/H^2$. The energy rescales by $B_\eta^2/H^5$. The zero-moment case follows from the upper bound. Positivity follows from the escaping band in [the comparison proof](short.md) for any nonzero moment. For the unit problem the initial energy is $3/160$ and the initial horizon $\theta=-\int_1^\infty c_r\psi/r\,dr=1/16$ is nonzero, so strict loss follows. This representation leaves a numerical enclosure of $\kappa$ open.
