# D92 · Self-gravity can reduce the final absorption of a spherical pulse

Use the initially Schwarzschild [G29 exterior](../follow-up/absorption/proof.tex), initial radius one, mass $1/2$, $J$ the radiation field incident at past null infinity and $f=J'$. Compare the same incoming data with and without metric response. Read the increase of **outer marginal** mass, or the test-field energy flux through $r=1$, until arbitrarily late advanced time. Write $\mathcal R$ for incident energy minus this limiting gain. No identification with total flux on a completed future null infinity is needed.

## Statement

Fix real $j\in C_c^\infty(0,1)$ with $0<E=\int_0^1 j'^2/2\le1/10$. Put
$$
 J(v)=\sqrt d\,j(v/d),\quad I(t)=\tfrac12\int_0^t j'^2,\quad
 B_\eta=\int_0^1(1/2+\eta I(t))j(t)\,dt
$$
with $\eta=1$ for self-gravity and $0$ for the test field. Both inputs have energy $E$ exactly. For all sufficiently small $d>0$ the solutions exist through every finite time and
$$
 B_\eta\ne0\ \Longrightarrow\ \mathcal R_\eta\asymp_j d^3,\qquad
 B_\eta=0\ \Longrightarrow\ 0\le\mathcal R_\eta=O_j(d^5).
$$

In particular self-gravity can **lower** the final fraction absorbed. Take $j=A b'$ for a smooth positive bump supported inside $(0,1)$, $A>0$ chosen for the energy. Then $B_0=0$ but $B_1=-A^3\int b(b'')^2/2<0$. Conversely normalise $b'+a b$ to the same energy and vary $a$ continuously from zero to a large positive number. The coupled moment changes from negative to positive, so vanishes at some $a>0$ while the linear moment is positive. The comparison works in both directions at the same prescribed energy. The conjecture in [the earlier review](../independent-review/editorial/SENIOR.md) is FALSE. The infima over different pulses in G29 and the long-duration results in [D95](../observers/settled.md) are unaffected.

## Relation to existing results

Both moments are already in [Kehrberger, Theorem 6.1, (6.4) and (6.15)](https://arxiv.org/pdf/2105.08079#page=89). With $w=v/2$ and $G(w)=J(2w)/\sqrt2$ his integral is $d^{3/2}B_\eta/(2\sqrt2)$. His large-radius expansion at fixed data motivates checking what survives at the other end of the exterior. The cubic term also occurs, with time reversed and conventions changed, in [Bizoń et al. (35)](https://arxiv.org/pdf/0812.4333#page=5) for a dispersive tail. Our contribution is the uniform short-duration estimate all the way to the marginal sphere and its use in a comparison at infinite delay. See the [initial search](p92.md) and [follow-up](refshort.md).

## Equations and continuation

Write $L=\partial_v+c\partial_r$, $\tau=r\phi_r$, $\theta=rL\phi$, $\psi=r\phi$, $p=\psi_r$. Use
$$
 D_r/D=\eta\tau^2/(2r),\quad c=D(1-(1+2\eta\mu)/r)/2,\quad
 c_r=Dm/r^2,\quad m=1/2+\eta\mu .
$$
In both problems the energy aspect satisfies
$$
 \mu_r=c\tau^2/(2D),\quad
 \mu_v=(\theta^2-c^2\tau^2)/(2D),\quad L\mu=\theta^2/(2D).
$$
For the test field take $D=1$, $c=(1-1/r)/2$ and integrate the first equation for $\mu$ inward from the incident energy so far. Differentiating it with $\theta_r=-c\tau/r$ and $\tau_v=-(c\tau)_r-\theta/r$ gives the second identity with the correct boundary value at infinity. In the coupled case these are G29. In either case $R=1+2\eta M$, $M=\mu(v,R)$, $M'=\theta(v,R)^2/(2D(v,R))$. Thus $M$ is nondecreasing and $0\le M\le I(v/d)\le E$. The aspect is minimised at $R$ and $(D\mu)_r=(1-1/r)D\tau^2/4$.

G29 restarts with positive inner mass, so we specify the forward start. In $x=1/r$ with $U=r\tau$, integrate $D$ from infinity and $D\mu$ from $x=1$ using the evolving inner value $m_i=\mu(v,1)$. Set $\theta=f+\int_0^x cU\,dx$. Use the G29 compact transport equation for $U$ and $m_i'=(\theta(1)^2-c(1)^2\tau(1)^2)/(2D(1))$, with zero initial data. Iterate with coefficients and source evaluated on the preceding iterate, retaining the new $m_i^2$ in the negative term $-\eta^2 D(1)m_i^2\tau(1)^2/2$. Specifically the transport right side is $(x^2 c_{n,x}+xc_n)U_{n+1}-\theta_n$ with speed $-x^2c_n$. Each inner mass remains nonnegative, so the speed at 1 is outward or tangent even when the input first turns on. At 0 the speed vanishes. On bounded balls with $D$ bounded below, the quadratures and sources are locally Lipschitz in sup norm. Their first spatial derivatives are bounded by the undifferentiated ball bound (use $c_x=-Dm$). Linear transport gives uniform value and first derivative bounds for a sufficiently short interval. Differences are bounded by a constant times the time integral of the preceding difference by the characteristic estimate and scalar ODE comparison. Higher spatial derivatives follow inductively since order $l$ of the coefficients and source needs at most $l-1$ derivatives of $U$. This gives smooth local continuation as in G29. Differentiating the radial constraint shows the residual of the $\mu_v$ equation times $D$ is constant in radius, zero at 1. Hence the integrated incident energy is recovered at infinity.

Bootstrap $D\ge1/2$. Inside $R$ one has $\mu\le2E$ by monotonicity of $D\mu$, and outside $\mu\le E$. Along any outgoing ray from quiet data use $L\tau+c_r\tau=-\theta/r$ and Cauchy–Schwarz to get
$$
 |\tau|^2\le\left(\int D r^{-2} \exp(-2\int_v^{v_{\rm end}}c_r)\,dv\right)
 \int\theta^2/D\,dv\le 2\mu\le4E
$$
since $2c_r\ge D/r^2$. On $r\ge2$, $c/D\ge1/5$, giving $\int_2^\infty\tau^2dr\le10E$. Thus $-\log D\le2E\log 2+5E/2<\log2$. On finite time intervals $\theta$ is bounded by integrating its radial equation using the tail integral just proved. The equation $L(r\tau)=(c/r-c_r)r\tau-\theta$ then bounds $U$ and ensures continuation. No bound on high derivatives uniform in $d$ is required.

## A mass-weighted moment at switch-off

The exact identities
$$
 L\psi=f-\int_r^\infty c_y\psi(v,y)/y\,dy,\qquad
 Lp+c_r p=Dm\psi/r^3
$$
follow from $\theta_r$ and differentiation. On $0\le v\le d$, the first equation along characteristics and Gronwall give $|\psi|\lesssim_j\sqrt d$, then $\psi=J+O_j(d^{3/2}/r^2)$. The second gives $p=O_j(d^{3/2}/r^3)$. Indeed the radii on each ray differ by at most $C d$ by the preceding bounds. Thus $\tau=p-\psi/r=O_j(\sqrt d/r)$, $D=1+O_j(d/r^2)$ and $\mu=I(v/d)+O_j(d/r)$ by radial integration. Substitution in the second transport identity, including the integrating factor $1+O(d/r^2)$ and the ray displacement, gives uniformly for $r\ge1$
$$
 p(d,r)=d^{3/2}B_\eta/r^3+O_j(d^{5/2}/r^4),\qquad
 \psi(d,r)=-d^{3/2}B_\eta/(2r^2)+O_j(d^{5/2}/r^3).
$$
For the second expression integrate from infinity where $J(d)=0$. Consequently
$$
 E-M(d)=\int_{R(d)}^\infty (c/2D)(p-\psi/r)^2\,dr
 =\frac{3B_\eta^2 d^3}{160(1+2\eta E)^5}+O_j(d^4).
$$
Here $R(d)=1+2\eta E+O_j(d^3)$ follows first from the integral bound, and $\int_a^\infty (1-a/r)r^{-6}dr=1/(30a^5)$. For $B_\eta=0$ squaring the improved field estimates gives $O_j(d^5)$ directly. Monotonicity supplies both upper bounds for $\mathcal R_\eta$.

## Energy which cannot return

Assume $B_\eta\ne0$ and put $a=d^{3/2}B_\eta$. Start an outgoing ray at $K$ at switch-off and denote its radius by $q(t)$ at $v=d+t$. Fix $K$ large so $q(t)\ge K+t/8$ since $D\ge1/2$. On the region exterior to this ray put $S(t)=\sup_{r\ge q(t)}|\psi(d+t,r)|$. The first transport equation with $f=0$ gives
$$
 S(t)\le S(0)+C\int_0^t S(u)/q(u)^2\,du,\qquad S(0)\le |a|/K^2
$$
for small $d$, hence $S(t)\le C|a|/K^2$. Each ray starting at $y\ge K$ therefore carries its switch-off value of $\psi$ with a change of at most $C|a|/K^3$ for **all** later times, with absolute constants. Between the rays from $K$ and $2K$ the initial difference has magnitude $(3/8+o(1))|a|/K^2$. Their separation stays between $K$ and $K\exp(C/K)$ by the $c_r$ bound. Fix $K$ sufficiently large and then $d$ sufficiently small. The absolute difference remains at least $|a|/(4K^2)$.

On that moving radial interval $\int p\,dr$ equals the difference, whereas $\int|\psi/r|\,dr$ tends to zero at fixed $d,K$ by the uniform supremum and growing radius. Hence eventually $|\int\tau\,dr|\ge |a|/(8K^2)$. Cauchy–Schwarz and the positive lower bound on $c/(2D)$ give
$$
 E-M(d+t)\ \ge\ \int_{\rm interval}(c/2D)\tau^2\,dr
 \ \ge\ c_* a^2/K^5
$$
for a positive constant $c_*$. Pass to the limit in $t$. This proves the lower bound without neglecting late backscatter. At fixed energy the absorption fractions both approach one, but their small deficits have parametrically different sizes.

The claim concerns the specified mass definition and initially Schwarzschild spherical massless scalar. We do not assign an astrophysical waveform or compute the infinite-delay coefficient here. The numerical work is a check of the mechanism only.

## Two strictly positive strengths

For the zero-mean example compare $j$ and $\lambda j$, $0<\lambda\le1$, under self-gravity. The bounds through switch-off are uniform with $|\psi|\lesssim_j\lambda\sqrt d$, $|p|\lesssim_j\lambda d^{3/2}/r^3$, and the metric errors relative to $1$ and $\lambda^2 I$ for $D,\mu$ gain $\lambda^2$. This follows by keeping the factor $\lambda$ on the incident term in the first Gronwall estimate and squaring in the constraints. Hence the leading moment is $\lambda^3 B_1$ and the error in $p$ is bounded by $C_j\lambda d^{5/2}/r^4$. The fractional deficit is at most $C_j(\lambda^4 d^3+d^5)$ by integration and division by $\lambda^2 E$. At full strength it is at least $c_j d^3$ with $c_j>0$. Choose a sufficiently small fixed positive $\lambda$, then sufficiently small $d$. Increasing strength reduces the fraction absorbed.

For the second, tuned shape, the coupled moment at reduced strength is $\lambda(1-\lambda^2) B_0$, nonzero for every fixed $0<\lambda<1$. Thus increasing strength to the cancellation point increases the fraction absorbed for sufficiently short pulses. These are separate examples with fixed shape within each comparison. They do not order absolute gains.

