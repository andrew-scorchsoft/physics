# What can switch when one horizon lies inside another?

**A horizon can mark the start of a cosmological clock.** The geometry can remain regular there. An actual reversal from shrinking to growing spheres along the same light ray is a stronger requirement. We give a sharp lower bound on the curvature needed for repeated reversals, using just ordered radius measurements. No assumptions about the matter enter the bound.

## Three different effects already known

**A change of causal role.** In spherical symmetry let $r$ denote the areal radius, so a sphere has area $4\pi r^2$. For future radial null normals $k,l$ with $k\cdot l=-1$, the two expansions are $\theta_k=2k(r)/r$ and $\theta_l=2l(r)/r$. Hence
$$
(\nabla r)^2=-2k(r)l(r)=-r^2\theta_k\theta_l/2 .
$$
With signature $(-+++)$ a positive sign means one future light direction increases $r$ and the other decreases it. A negative sign makes $r$ a local time coordinate. Both directions then go towards smaller spheres (trapped) or both towards larger ones (anti-trapped). The sign alone misses that distinction. A zero need not change sign. Counting [nested marginal spheres on a slice](nesting.md) gives no rule for alternating between collapse and expansion.

Take the exact subextremal Reissner–Nordström solution, $0<|Q|<M$, in units $G=c=1$. In static coordinates the radial metric is $-f\,dt^2+dr^2/f$ with $f=1-2M/r+Q^2/r^2$. Here $(\nabla r)^2=f$ changes sign twice as $r$ decreases. The roles of $t$ and $r$ interchange twice while there is always one timelike direction. A crossing radial photon obeys $(dr/d\lambda)^2=E^2$ for conserved energy $E\ne0$ and affine parameter $\lambda$. It keeps going in the same radial sense. A neutral radial massive particle instead has $(dr/d\tau)^2=E^2-f$ per unit mass and can turn inside the inner horizon. See [Jacobson](https://arxiv.org/pdf/0707.3222) and [Krasiński, Fig. 4](https://arxiv.org/pdf/2409.03786#page=15). We use the unquotiented geometry. Extending through the inner Cauchy horizon assumes special data. [Luk and Oh](https://arxiv.org/pdf/1702.05715) explain why generic two-ended data in the spherical Einstein–Maxwell–real scalar system admit no $C^2$ future extension.

**A beginning for one family of clocks.** For a simple example take $f=1-H^2r^2$ in de Sitter space. On the expanding side, $r=H^{-1}\cosh(H\tau)$ gives
$$
ds^2=-d\tau^2+\sinh^2(H\tau)\,dt^2+H^{-2}\cosh^2(H\tau)\,d\Omega^2,\qquad \tau>0 .
$$
A fixed comoving cell shrinks to zero volume as $\tau\downarrow0$. Only its longitudinal scale vanishes. The spheres retain radius $1/H$ and the curvature scalar stays $12H^2$. The horizon admits regular crossing coordinates, for example $dv=dt+dr/f$ on one branch. The fixed finite $t$ clocks have $E=0$ and approach the bifurcation sphere as $\tau\downarrow0$. Clocks with nonzero $E$ can cross a horizon branch at finite proper time, with $|t|\to\infty$. The shrinking cell alone does not trace the entire null branch. This is the *null bang* of [Bronnikov, Dobosz and Dymnikova, equations (30)–(31)](https://arxiv.org/pdf/gr-qc/0302029#page=8). [Bronnikov, Dymnikova and Galaktionov, end of §6](https://arxiv.org/pdf/1204.0534#page=19) also model several successive changes of causal role. Neither effect shows that our hot early universe arose at a black-hole horizon. An inextendible singular boundary would require additional physics to continue the clock.

**A reversal of one ray.** Along a radial null geodesic with $r>0$ the sphere's optical shear and twist vanish. The affine Raychaudhuri equation gives
$$
\frac{d^2r}{d\lambda^2}=-\tfrac12 R_{kk}r,\qquad k=\frac{d}{d\lambda},\qquad R_{kk}=R_{\mu\nu}k^\mu k^\nu.
$$
If $R_{kk}\ge0$, a shrinking ray cannot turn outwards before reaching a centre or leaving the regular region. This sign test is known. Crossing a centre in flat space already gives $r=|\lambda|$ in suitable units, so dropping positivity would invalidate the test.

## How much defocusing do finite measurements require?

**Failure tests.** Unknown slopes at every sample, unequal durations, extra oscillations and arbitrarily narrow curvature pulses must all be allowed. A bound independent of the measured contrasts would fail. For example on $0\le\lambda\le1$ take $r=1+n^{-3}\cos(2\pi n\lambda)$ for integer $n\ge2$. There are $n$ dips but $\sup|r''/r|\to0$.

**Claim.** Use one affinely parametrised radial null geodesic in a regular four-dimensional spherical spacetime. Assume $r$ is positive and $C^2$ throughout. Pick $2n+1$ ordered sample points, alternating high and low, starting and ending high. Each high radius must be at least $\rho>1$ times each adjacent low radius. Write $T$ for the affine span between the first and last points and $[u]_+=\max(u,0)$. Then
$$
\boxed{\displaystyle
T\int_{\rm span}[-R_{kk}]_+\,d\lambda\ \ge\ 8n^2 F(\rho)},\qquad
F(\rho)=
\begin{cases}
\rho-1,&1<\rho\le2,\\
(1+\log(\rho/2))^2,&\rho\ge2 .
\end{cases}
$$
The right side is the exact infimum over smooth local geometries given only $T,n,\rho$. The product on the left is unchanged by constant affine rescaling. For example, two dips to half the neighbouring radii require at least 32. With interval-valued samples take the smallest ratio of a high's lower endpoint to an adjacent low's upper endpoint, provided it exceeds one. No differentiation is needed.

This gives a test for a simulated light path. In Einstein gravity $R_{kk}=8\pi T_{\mu\nu}k^\mu k^\nu$ even with a cosmological constant. The integral counts only the negative part of that projection on a finite segment. It says nothing about the signed average along a complete null geodesic or the total energy of the source. A single sign reversal need not create an anti-trapped sphere, since the other expansion is independent.

### Proof and remainder

Between consecutive high samples take a true minimum. It is interior, with zero derivative and radius no greater than the sampled low. Split there and orient each half from that minimum to its high endpoint. Write $L$ for the affine length of one half and rescale it to $0\le x\le1$. With primes for $x$ derivatives put
$$
z=(\log r)',\qquad q=r''/r=z'+z^2=-L^2R_{kk}/2.
$$
Thus $z(0)=0$ and $\int_0^1 z\,dx\ge\log\rho$. Reversing the orientation leaves the Ricci contraction unchanged.

Choose a comparison slope $p$ and weight $w$ as follows.

* For $\rho\le2$, take $c=\rho-1$, $\beta=\rho$, $p=c/(1+cx)$ and $w=(1+cx)(1-x)$.
* For $\rho\ge2$, take $c=1+\log(\rho/2)$, $\beta=2c$, $a=1-1/c$ and $s=[x-a]_+$. Set $p=c/(1+cs)$ and $w=1-c^2s^2$.

In both cases $0\le w\le1$, $w(0)=1$, $w(1)=0$, $p(0)=c$, $\int p=\log\rho$ and $2wp-w'=\beta$. All integrals in this step run from 0 to 1. The function $p'+p^2$ vanishes almost everywhere in the first case. In the second it equals $c^2$ up to $a$, where $w=1$, then vanishes. Hence $c+\int w(p'+p^2)=F(\rho)$.

Subtract $p'+p^2$ from $q$ and integrate the derivative of $z-p$ against $w$. The boundary term is $c$. Completing the square gives the exact remainder
$$
\int [q]_+-F(\rho)
=\int\!\big((1-w)[q]_++w[-q]_+\big)
 +\beta\left(\int z-\log\rho\right)
 +\int w(z-p)^2 .
$$
Each term is nonnegative. In particular an excess of at most $\epsilon$ forces $\int w(z-p)^2\le\epsilon$. Exact equality for a smooth half is impossible since $p(0)=c>0=z(0)$ and $w(0)=1$.

Each half therefore costs at least $2F(\rho)/L$ in the original integral. The $2n$ lengths sum to $T$. Cauchy–Schwarz gives $\sum 1/L\ge(2n)^2/T$, as claimed. With different measured ratios $\rho_j$ for each half the same argument gives $2(\sum_j\sqrt{F(\rho_j)})^2$ in place of $8n^2F(\rho)$.

### Why the constant is sharp

Take equal halves of length $L=T/(2n)$. On the unit half start with $r_*(x)=\exp(\int_0^x p)$ and reflect periodically about the troughs and crests. Temporarily use a contrast slightly above the target. In unit coordinates the second derivative is a measure. Each trough has an upward slope jump $2c$ at radius one. At each crest the jump is negative. The regular positive contribution to $r_*''/r_*$ on each half is zero for the lower branch and $c^2a$ for the upper one. Thus one whole dip contributes $2F$ to the positive part in these coordinates.

Convolve the periodic radius with a smooth nonnegative unit-mass kernel of shrinking support. The radii converge uniformly and stay bounded away from zero. The positive part of the smoothed second derivative is bounded above by the convolution of the positive part of the derivative measure. Dividing by the smoothed radius and integrating over a period therefore gives a limit superior at most $2F$, by uniform convergence of the reciprocal and periodicity. For small enough support the prescribed samples still meet the target. Scale back to $L$, multiply by two for Ricci curvature, then let the excess contrast tend to zero. The lower bound gives the matching limit.

Every smooth profile here is realised locally by
$$
ds^2=-dt^2+dy^2+r(t)^2d\Omega^2,\qquad k=\partial_t+\partial_y .
$$
Both future radial directions have the same sign of expansion, which changes as $r(t)$ turns. This proves sharpness for local geometry with unrestricted stress. It supplies no exterior, fixed matter theory, bound on peak curvature or global event horizon.

The estimate also applies to the square root of the cross-sectional area of an infinitesimal twist-free light beam in four dimensions on a segment free of caustics. The [Sachs equations](https://arxiv.org/pdf/1109.2484#page=7) add $\sigma_{ab}\sigma^{ab}\ge0$ to $R_{kk}$ in the radius equation. Since $[-R_{kk}]_+\ge[-R_{kk}-\sigma_{ab}\sigma^{ab}]_+$ the same lower bound holds. Such a beam and the symmetry spheres need not give the same radius record. An ordinary redshift curve alone supplies neither record.

## Prior work and checks

* [Hochberg and Visser](https://arxiv.org/pdf/gr-qc/9802048) give local throat tests. [Rodrigues and Silva](https://arxiv.org/pdf/2502.00502#page=11) construct multiple throats and horizons and give the radial energy test in (37).
* [Lobo, Rodrigues and Róis, equation (29)](https://arxiv.org/pdf/2611.24965#page=4) evaluate the signed null-energy integral between stationary spheres of an ultrastatic wormhole using the squared logarithmic slope. Here all measured slopes may be unknown and the cost retains only negative curvature contributions.
* [Borissova, Liberati and Visser, §III](https://arxiv.org/html/2606.22404v2) integrate the expansion equation between an extremum and a marginal sphere. [Lobo](https://arxiv.org/abs/2610.27225) separates changes along a ray from changes of the opposite expansion. His [longer treatment, §II.F (32)–(38)](https://arxiv.org/abs/2612.28899) gives radius-weighted integrals and recovery distances from expansion data. [Liu and Soranidis](https://arxiv.org/html/2612.30635v1) exhibit an effective gravity model where positive matter defocuses light and the trapped region can return.
* [Aldana, Caillau and Freitas, §3, Corollary 1 and proof of Theorem A](https://arxiv.org/pdf/1909.05786#page=17) maximise the endpoint of $y''=Vy$ with an integral budget and an auxiliary peak bound. Their Dirichlet data $y(0)=0,y'(0)=1$ differ from the positive minimum with zero slope here.
* **KNOWN.** [Dmitruk and Samylovskiy, equation (1), Theorem 12 and §8](https://www.discuss.wmie.uz.zgora.pl/di/pdfs/1148.pdf) solve the control problem on **one half** with bounded thrust. Set their position to $\log(r/r_{\min})$, velocity to $z$, drag to $z^2$ and thrust to $[q]_+$. Replacing $q$ by $[q]_+$ can only increase the attainable endpoint at the same cost, by comparison in $z'=q-z^2$. Their optimal thrust sequence gives the profile below. Removing the cap recovers the single-half infimum above. We give a direct proof with a remainder and combine the halves into a smooth spacetime estimate.
* On 27 December 2026 we searched web-indexed papers, arXiv full text and targeted GitHub and Zenodo results for null defocusing, trapping persistence, black bounces, multiple throats, averaged energy, optimal potentials, Harnack and Lyapunov inequalities, mixed boundary determinants, quadratic drag and the simplified Goddard problem. We found no earlier example of the sharp repeated-dip bound from finite radius ratios in the sources checked. [reversal_check.py](reversal_check.py) checks the weights, remainder and approach to the bound. No specialist has checked the proof.

## Appendix · A ceiling on peak defocusing

Suppose $-R_{kk}\le 2b^2$ along the ray, with $b>0$ in the chosen affine normalisation. The product $bT$ is invariant if the ceiling transforms with $k$. A short record can now be **impossible**. Set $\bar t=bT/(2n)$ and $t_0=\operatorname{arcosh}\rho$. For every feasible record the sharp bound is
$$
\boxed{T\int[-R_{kk}]_+\,d\lambda\ \ge\ 8n^2\bar t\,J(\bar t)} .
$$
Two dips to half radius with $bT=8$ cost at least $35.45$ in place of $32$.

**Feasibility.** From each true minimum use $x=b|\lambda-\lambda_{\min}|$ on a half of length $t=bL$. Now $q=r''/r=-R_{kk}/(2b^2)\le1$, with primes for $x$. Since $r'(0)=0$,
$$
r(0)\cosh t-r(t)=\int_0^t\sinh(t-x)(1-q)r\,dx\ge0 .
$$
Every half needs $t\ge t_0$, hence $\bar t\ge t_0$. Equality forces the cosh profile on every half. One dip attains it, with $J(t_0)=t_0$. For $n>1$ the nonzero slopes on opposite sides of an internal high point would disagree, so $\bar t>t_0$ is necessary.

**Computing the cost.** For $t>t_0$ choose $0<a<t$ so that
$$
c=\tanh a,\qquad d=\min(t-a,1/c),\qquad g=t-a-d,\qquad
\rho=\cosh(a)e^{cg}(1+cd).
$$
Then $J(t)=a+c^2g$. The comparison radius starts at one, follows $\cosh x$ for time $a$, grows exponentially at logarithmic rate $c$ for time $g$ (possibly zero), then continues along its tangent for time $d$. Its $q_*$ takes the successive values $1,c^2,0$.

**The lower bound.** Let $p$ be this profile's logarithmic slope and put $\beta=c+1/d$. The following weight obeys $2pw-w'=\beta$ and $w(t)=0$.

* On the first piece set $u=\tanh x$ and $w=1+(c-u)(1/d-u)/(1-u^2)\ge1$.
* On the middle piece $w=1$, since a positive duration here requires $cd=1$.
* On the final piece set $s=x-a-g$ and $w=(1+cs)(1-s/d)\in[0,1]$.

Pointwise $[q]_+-q_*\ge w(q-q_*)$. On the first piece this uses $q\le1$, even when $q$ is negative. Integrating by parts as above with $p(0)=z(0)=0$ yields
$$
\int_0^t [q]_+\,dx-J(t)\ge
\beta\log\!\frac{r(t)}{\rho\,r(0)}+\int_0^t w(z-p)^2\,dx\ge0 .
$$

**Why equal lengths win.** Hold $\rho$ fixed and vary $a$ from $t_0$ down to zero. When $\rho\le2\cosh a$, $g=0$ and $d=(\rho-\cosh a)/\sinh a$. Thus $dt/da=-d/c$ and $J'(t)=-c/d$. Otherwise $h=\log(\rho/(2\cosh a))>0$, $t=a+(1+h)/c$ and $J=a+ch$. Here $dt/da=-(1+h)(1-c^2)/c^2$ and $J'(t)=-c^2$. Hence $t$ increases continuously to infinity, giving a unique $a$. Both derivatives of $J$ increase with $t$ and agree at the switch. Convexity and the cost $2bJ(t)$ per half in the original integral give the boxed bound.

**Sharpness.** For $\bar t>t_0$ take equal halves at a slightly larger contrast still below $\cosh\bar t$. Reflect and smooth as above. The only slope jumps are downwards at crests, so $r_*''\le r_*$ as measures. Convolution with a positive kernel preserves that inequality. Uniform convergence preserves the target ratios for small enough smoothing, and the same integral estimate gives the limiting cost as the extra contrast tends to zero. This works for every $n$. As the ceiling is relaxed, $tJ(t)\to F(\rho)$ by the two formulas for $t(a)$ as $a\downarrow0$.

In Einstein gravity the ceiling limits the negative null stress along this ray. The construction still permits large **positive** focusing at the crests. A finite cost here gives no upper bound on the other stresses, the total mass or the response of self-gravitating matter. [peak_check.py](peak_check.py) tests both regimes, the published switching times and smoothing with several dips.

## What remains open

How does the sharp cost change if focusing as well as defocusing has a finite ceiling? Can a stable collapse model approach the bound on a ray accessible to falling observers?
