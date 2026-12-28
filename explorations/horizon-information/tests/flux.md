# Where does the deficit go?

This consistency check for the [D92 exterior](short.md) reconciles the initial flux question with limiting marginal mass. We make no priority claim for Bondi mass loss. Compare [Luk, Oh and Yang, Definition 1.1 and Remark 1.4](https://arxiv.org/pdf/1702.05717#page=2) on masses along rays and [Dafermos](https://arxiv.org/abs/gr-qc/0403032) on the general horizon bound. Here we use the specific scalar equations and continuation bounds.

Reset time at switch-off. Index outgoing rays by starting radius $y$ on that cut. Escaping rays have $y\in(y_*,\infty)$ for some $y_*\ge R(0)$ since they are exactly those reaching or starting above a fixed large $K$. The condition is open, radial order is preserved and $c\ge1/8$ beyond $K$. A ray caught by $R$ stays inside by comparison because $R'\ge0$. Write $\mu_B(y)$ for the limiting aspect along an escaping ray, which exists by $L\mu\ge0$ and $\mu\le E$. It is nondecreasing in $y$ by radial monotonicity with upper limit $E$ by comparison to the initial cut. Its lower limit is at least $M_\infty$. For self-gravity add $1/2$ to convert gains to masses.

The weighted local decay argument in [the coefficient proof](limit.md) applies with fixed weight $e^{-b(r-1)}$ on $R(t)\le r\le K$. Backward rays stay there, the weight decreases along forward rays, $c_r\ge1/(4K^2)$ and $\int\theta(t,R(t))^2 dt\le2E$. Thus $\tau$ tends uniformly to zero there, $\mu(T,K)-M(T)\to0$ and $\phi(T,K)\to0$ by the same far integral.

Follow the escaping ray through $(T,K)$, extending it backwards to switch-off. Set $g=c/D=1/2-m/r$. Along it
$$
 L(\mu+g\psi^2/(2r))=(L\psi)^2/(2D)+(Lg)\psi^2/(2r)\le CE/r^2 .
$$
Indeed $Lg=mc/r^2-\eta L\mu/r$, $\theta=L\psi-c\psi/r$, $|\psi|\le C\sqrt{Er}$ and $|L\psi|\le C\sqrt E/r^{3/2}$ by the integral equation. The correction comes from the [independent calculation](coefficient.md). Thus $\inf\mu_B\le\mu(T,K)+g(T,K)\psi(T,K)^2/(2K)+CE/K$. Send $T$ and then $K$ to infinity to obtain equality with $M_\infty$.

On any compact subinterval of escaping labels the radii eventually grow at least linearly, uniformly. The Jacobian $J_*=\partial_y r$ has finite positive limit $J_\infty$ since $c_r=O(r^{-2})$. The estimates on $L\psi$ and $\partial_t(J_*p)=J_*Dm\psi/r^3$ give uniform limits $\Psi(y)$ and $\Psi'(y)$ respectively for $\psi$ and $J_*p=\partial_y\psi$. Pass to the limit in $\partial_y\mu=J_* g\tau^2/2$ using $\psi/r\to0$, then exhaust the interval to get
$$
 E-M_\infty=\int_{y_*}^\infty \frac{\Psi'(y)^2}{4J_\infty(y)}\,dy .
$$
This measures scalar radiation in an escaping-ray coordinate. Every outgoing ray escaping from the earlier exterior also intersects the switch-off cut since the speed is bounded. No claim about geodesic completeness, an interior or decay rates follows.
