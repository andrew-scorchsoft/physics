# Which particle constraints restore uniqueness?

D170 · [Inverse search](PRIOR-INVERSE.md) · [Two-pressure inverse](PAIR.md) · [Independent stress check](PAIR-REVIEW.md)

## Range tests

Fix the lapse and assume $q>0$ off the regular centre. The local energy-weighted mean squared physical speed for massive particles is
$$
 (p_r+2p_t)/\rho=\langle |v|^2/(1+|v|^2)\rangle_{Hf}<1 .
$$
Each pressure is strictly positive wherever a smooth non-negative distribution has nonzero density, since a velocity plane has zero volume. With $E\le E_0\le1$ the ratio is at most $1-N^2/E_0^2$ in matter. An occupied unbound open set with $E>1$ in a global $F(E,L)$ would reach arbitrarily large radius, giving density at least a constant times $r^{-2}$ from a fixed angular momentum window and infinite mass. A trapped disconnected component requires separate analysis.

On the scaled domain in PAIR, for a full distribution of the form $\kappa^{-1/2}(f_0(z)+\ell f_1(z))$ invert the **total** pressures with the same two formulas, taking the upper edge to be $E_0$. Require smooth quotients $V_j$ flat at the upper end, and regular geometry solving the field equations, with $x$ a regular increasing coordinate in $a$. The inverse works directly with zero endpoint jets and is unique in this class by applying the same fractional derivative to a zero output. The necessary and sufficient sign test is
$$
 f_0(z)\ge0,\qquad f_0(z)+\ell_{\max}(z)f_1(z)\ge0,\quad
 \ell_{\max}(z)=\max_{0\le x\le z} a(x)(z-x)/N(x)^2 .
$$
The entire interval occurs and the dependence is affine. For higher polynomial families choose the terms $j\ge2$ freely and subtract their moments first. Positivity then requires testing the whole polynomial. Multiple populations of identical particles add linearly.

For general smooth global functions on a fixed compact invariant rectangle there is an exact infinite feasibility criterion. Assume smooth extendibility to the rectangle including a collar above cutoff where the function vanishes. Require polynomials with uniformly bounded derivatives of each fixed order, non-negative up to $1/n$ on the accessible set, of magnitude at most $1/n$ throughout the collar starting at cutoff, with both pressure errors at most $1/n$ uniformly on the star when integrated below cutoff. Here $n$ indexes the sequence. Necessity follows by polynomial approximation in $C^n$ to arbitrarily small tolerance for each $n$ (extend smoothly with compact support, convolve with a narrow Gaussian, truncate the entire Taylor series on the box). The moments have bounded operator norm on continuous functions by the uniform velocity bound. Conversely Arzelà–Ascoli and diagonal extraction give a smooth limit, with derivatives consistent by integration along coordinate lines, matching signs, collar and pressures. Conservation supplies density as in PAIR. Include all physical invariants below cutoff in the rectangle. This compactness criterion gives neither a finite decision procedure nor a classification of multibranch Jeans states.

## Two notions of isotropy

At fixed $q$ with $0\le q<1$ on the exterior tail, two isotropic finite-mass geometries have identical $y=m/r$. Indeed $S=q-(1+2q)y$, $P=S$, $D=y+r y'$ and $rS'=2P-q(D+S)$ imply for $u=\Delta y$
$$
 (1+q)r u'=[2(1+2q)-2q^2-2r q']u .
$$
Thus if nonzero, $|(1+q)^2u|$ grows with logarithmic rate at least two for $0\le q<1$. This violates finite mass. This is [known perfect-fluid reconstruction](PRIOR-RIGIDITY.md). If both functions depend only on energy, this applies. The radial inversion then recovers each energy dependence on accessible energies under the edge conditions above.

**The converse for the distribution fails.** In the seed of PAIR prescribe radial pressure corrections in units of $\kappa^2$ as $(W_0,W_1,W_2)=\tau (1,-2,1)b(x)$ for a smooth nonzero bump strictly inside $0<x<x_1$. Both the sum and the sum with weights $1,2,3$ vanish. Use the inverses in PAIR, also for $j=2$. The divisions by $a^j$ are regular, the coefficients and scaled first derivatives are $O(|\tau|)$, and positivity and the energy gap persist for small enough amplitude. Conservation gives zero density correction. The entire metric is identical. Yet $f_2(z)\ne0$ for some interior $z$ because $W_2$ is nonzero. Varying $\ell$ on an open interval at that energy detects a quadratic term. [The separate check](PAIR-REVIEW.md) gives a fourth angular moment distinguishing these populations.

This contradicts the necessity direction of Proposition 1 in [Gauy and Ramos-Caro, §III.B, (23)–(25)](https://arxiv.org/pdf/1707.08666#page=5) as a statement about ordinary integrated stresses at $k=1$. The equality imposed separately in each energy slice would be a stronger premise. A power law in angular momentum still implies the corresponding pressure ratio. Constructions using that implication survive. See the check for the coordinate conversion and mass-shell convention. No assertion about a later version or priority.

## Analyticity

If the difference of optical factors is analytic throughout the open common material interval and vanishes beyond its outer edge, then so is the deflection difference **inside** that interval. In squared variables split the Abel integral at an interior point above the query. The upper part is analytic by separation. Substitute $x=t+u^2$ in the lower part, with analytic upper limit and a common complex neighbourhood on its compact integration segment. The identity theorem plus complete inversion forces equality if the deflection difference vanishes on any open inner band. The same conclusion holds if the deflection itself is analytic on all positive impacts. Analyticity confined to the measured region is insufficient. Global analyticity of a nonzero compactly supported distribution through its vacuum boundary is impossible.

Even the interior analytic condition allows arbitrarily accurate imitations of the smooth pair with a **nonvanishing** interior gap. Here are the details for fixed positive parameters in the open small-parameter regime of PAIR. Write $T=(r_s/E_0)^2$. Replace the compact bump $g(t)$ there by
$$
 g_n(t)=\exp[-1/(T-t)^2]\,p_n(t),\quad 0\le t<T ,
$$
zero thereafter. Choose $p_n$ to approximate $g(t)\exp[1/(T-t)^2]$ (extended by zero near $T$) in $C^9[0,T]$ with error $\le 1/n$, by polynomial approximation of its ninth derivative and integration. Lapse and seed geometry are analytic for $0<r<r_s$. Indeed the change to $t=T_Y z$ in the seed integrals of PAIR, with $T_Y=(1-e^{-\kappa Y})/\kappa$, gives holomorphic integrands for complex $Y$ locally about any positive value, dominated using $\Re(1/T_Y)>0$. The analytic ODE theorem then applies off the centre. The split Abel argument gives analytic $\Delta A$ in the open interior and smoothness through the centre and edge. The angular data differ by $O(1/n)$ on the measured band.

To verify sign control use $x_s=x(r_s)$ instead of $x_1$ in the pressure inverse. Through order eight the errors in $g_n$ are bounded by $C n^{-1}\exp[-1/(2(T-t)^2)]$. Translated Abel integration uses only larger arguments and loses one derivative. The algebraic change to $J$ is smooth after cancellation of $R^2$. The pressure expressions and division by $a$ use at most two more derivatives (use $q/a$ at zero). The maps between $a,x,R^2$ have positive derivatives all the way to the edge. Consequently errors in $V_j$ through order five are bounded by $C' n^{-1}\exp[-c/(x_s-x)^2]$ for some $c>0$. Right inversion and one derivative give the same type of bound in $z$ on the coefficients and their first derivatives. This beats the seed's single exponential in $1/(x_s-z)$ and every fixed power. The functions are smooth with zero jets at the edge by the same argument at each order for fixed $n$. They preserve positivity and the energy slope for large $n$, and the field operators and mass projections in STABILITY converge in norm by domination. Choose the original parameters with slack in that estimate. The interior mass difference tends to the nonzero value of the original pair. No uniform complex neighbourhood or analytic norm constraint was assumed. Such a quantitative prior could change the approximation conclusion.
