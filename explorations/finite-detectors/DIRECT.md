# When does a direct signal run out of links?

**D44 · Proposed proof for review · 27 December 2026.** A direct, massless scalar signal in four-dimensional flat spacetime. Both the source and the detector occupy fixed spacetime volumes. Both use the same random points as the intervening space.

There is a sharp distinction between a correct average and a reliable measurement. To receive a nonzero continuum pulse to vanishing relative error, the density must grow faster than distance to the power two thirds, in fixed units. At the borderline, even a detector containing arbitrarily many points can receive **no link at all** with probability bounded away from zero.

**Try to break this first.** Links that share a source or detector point need only three points between them. Even four distinct endpoints need not give independent links. Their empty intervals can overlap, and one endpoint can block another link. The proof bounds both effects. Changing the source to a worldline or a single atom changes the counting problem.

**Credit.** [Dowker, Henson and Sorkin, §§3–4](https://arxiv.org/pdf/1009.3058) already anticipated signal loss for a distant worldline source. [Tsilioukas et al., §IV B, eq. (25)](https://arxiv.org/pdf/2612.35925) give the shell coefficient for one observer and numerical evidence of near-Poisson variance. The question here is the joint limit for **two extended windows**, including the law of the signed reading. We use standard Poisson approximation by coupling. See [the source review](PRIOR.md). No outside specialist has checked this argument.

## 1. Geometry and statement

Use units with light speed one and fix a length unit throughout. Let $A,B$ be bounded Borel sets in $1+3$ dimensions with boundaries of four-volume zero. Translate $B$ by $d=(R+u,R e)$ for a fixed unit vector $e$ and fixed delay $u$. A Poisson process of density $\rho$ fills all spacetime. The relevant region at each $R$ is bounded. Never crop an interval at a window boundary.

For $p=(t,x)\in A$ and $q=(b,y)\in B$, consider sampled points $p,d+q$. Write

$$
r=|R e+y-x|,\qquad T=R+u+b-t,\qquad s=T^2-r^2 .
$$

A direct link requires $T>0$, $s\ge0$ and no other point in the open causal interval (diamond) between the endpoints. For large $R$ the two windows are disjoint and $T>0$. Count each ordered link once. Let $\Xi$ place an atom at each such $(p,q)$, $N=\Xi(1)$, and $Z_h=\Xi(h)$ be the sum of a fixed bounded continuous real weight over those pairs. In particular $h(p,q)=J(p)D(q)$ allows signed source and detector profiles. We take continuous weights on the window closures, extended boundedly and continuously to the ambient space.

Set $L=\rho^{3/2}/R$ and $q_0=(t+e\cdot(y-x)-u,y)$. Define a finite measure by

$$
M(h)=\int_A d^4p\int_{\mathbb R^3}d^3y\,1_B(q_0)h(p,q_0),\qquad
\nu_*(h)=\frac{\sqrt6}{2} M(h).
$$

The geometric overlap $M(1)$ is $\int a(v)b_B(v-u)\,dv$, where $a,b_B$ are the densities of four-volume projected by $v(t,x)=t-e\cdot x$ in the two untranslated windows. A positive overlap requires more than touching at a boundary. In dimensional units $L$ has units of inverse length to the seventh power and $M(1)$ has units of length to the seventh power.

**Proposed theorem.** As $R,\rho\to\infty$ jointly, the exact mean measure $\nu=\mathbb E\Xi$ satisfies $\nu(h)/L\to\nu_*(h)$. For $R$ sufficiently large and $\rho\ge1$,

$$
\begin{aligned}
 d_{\rm TV}(\mathcal L(\Xi),\mathcal L(\Pi_\nu))
 &\le C L^2(\rho^{-1}+R^{-1}),\\
 |\operatorname{Var} Z_h-\nu(h^2)|
 &\le C\|h\|_\infty^2 L^2(\rho^{-1}+R^{-1}).
\end{aligned}
$$

Here $\Pi_\nu$ is a Poisson process of **pairs** with the exact finite mean measure, and total variation is the supremum over events. Constants depend on the fixed geometry. We do not compare in total variation with a measure concentrated on the limiting null surface.

| Limit | What happens |
| --- | --- |
| $L\to0$ | $\Pr(N=0)\to1$. |
| $L\to\ell\in(0,\infty)$ | $N$ tends in law to a Poisson count of mean $\ell\nu_*(1)$. The signed reading tends to a compound Poisson sum with characteristic function $\exp[\ell\nu_*(\exp(i\theta h)-1)]$. |
| $L\to\infty$ | $Z_h/L\to\nu_*(h)$ in mean square. In particular $N/\mathbb E N\to1$ in mean square when $M(1)>0$. |

A signed sum can vanish even with links. A zero overlap gives no positive critical mean at this scaling. We make no claim of a universal cut-off for tangent windows.

## 2. The shell calculation

Summing over $k$ distinct ordered points of a Poisson process inside an expectation amounts to integrating over those points with factor $\rho^k$, inserting them into an independent copy. Indeed, condition on the number $n$ in a bounded region covering all relevant diamonds. The uniform point densities and $n!/(n-k)!$ choices cancel the corresponding factors in the Poisson probability, leaving the law of $n-k$ free points and $k$ intensity measures. This is the multivariate Mecke identity.

A diamond of proper duration $\sqrt{s}$ has volume $c s^2$, $c=\pi/24$, by integrating the spatial balls on the two halves in its rest frame. Thus

$$
\nu(dp\,dq)=\rho^2\,1_A(p)1_B(q)1_{s\ge0}\exp(-c\rho s^2)\,d^4p\,d^4q.
$$

Change detector time $b$ to $z=\sqrt\rho\,s\ge0$. The positive root gives $b=t-R-u+\sqrt{r^2+z/\sqrt\rho}$ and $db=dz/(2T\sqrt\rho)$. Divide by $L$. The remaining factor $R/(2T)$ is uniformly bounded on the bounded spatial projections and tends to $1/2$ for fixed $z$. The time tends to that of $q_0$. The boundary of $B$ is null in these variables by integration in $(t,y)$ for each $x$. Dominated convergence against $\exp(-cz^2)$ gives the claim since its integral on the positive half-line is $\sqrt6$. This also gives $\nu(1)\le C L$. At fixed positive density the same first-moment calculation works as $R\to\infty$.

## 3. Forcing one link

For almost every pair $i$ under $\nu$, remove all points of its open diamond from the original process and insert its two endpoints. Form the resulting pair process and delete the forced pair itself. Call the result $\Xi_i^!$. Outside the diamond the Poisson process is unchanged. By the two-point identity in §2 and independence on disjoint regions, for any nonnegative measurable test $f$,

$$
\mathbb E\sum_{i\in\Xi} f(i,\Xi-\delta_i)
=\int \nu(di)\,\mathbb E f(i,\Xi_i^!).
$$

This defines the reduced Palm law and gives a coupling with the original process. Let $d_1$ count all unmatched atoms, deleting common atoms from both lists first. We claim

$$
B_1:=\int\nu(di)\,\mathbb E d_1(\Xi,\Xi_i^!)
\le C L^2(R^{-1}+\rho^{-1}).
$$

**Four different endpoints.** Every point of a closed diamond lies within the interval of $v$ values at its endpoints, since $v$ is nondecreasing on future causal curves. For pair $i$ this interval starts at $v(p_i)$ and has width

$$
T_i-e\cdot(Re+y_i-x_i)
=\frac{s_i+|(y_i-x_i)_\perp|^2}{T_i+e\cdot(Re+y_i-x_i)}
\le C(1+z_i)/R .
$$

Here the perpendicular projection is relative to $e$. If two such intervals are disjoint, the forced edit can neither change an endpoint nor alter the emptiness of the other diamond. Thus each lost or gained pair with separate endpoints requires

$$
 |v(p_1)-v(p_2)|\le C(2+z_1+z_2)/R .
$$

Bound lost pairs by all overlapping-projection pairs under $\nu\otimes\nu$. Bound gained pairs by all such ordered pairs of distinct links of the same process, using the Palm identity. For this second integral four-point insertion gives density at most $\rho^4\exp[-c(z_1^2+z_2^2)/2]$ on causal pairs. The union has at least half the sum of the two volumes. Endpoint exclusions can only reduce the probability. The same upper bound covers the product measure. Change both detector times as in §2. This costs at most $C L^2$ including intensity, times the Gaussian and bounded source and spatial integrals. For fixed $z_1,z_2$ and the other coordinates, the second source time ranges over length at most $C(2+z_1+z_2)/R$. Integrating gives $O(L^2/R)$, including almost coincident null planes.

**Three different endpoints.** The unedited process almost surely contains neither prescribed endpoint. The edited process can gain links sharing one, but not two, after deleting the forced link. Their integrated expected count equals that of ordered pairs of distinct links sharing an endpoint by the same Palm identity. With a common source, three-point insertion costs $\rho^3$ and the union bound above still applies. Integrate both detector times, each costing $O(1/(R\sqrt\rho))$ against the Gaussian. With a common detector integrate the two source times instead, with the same absolute Jacobians. This gives $O(\rho^2/R^2)=O(L^2/\rho)$ and proves the claim. No independence of overlapping link events was assumed.

## 4. From coupling to the two estimates

For bounded real $h$, expand $Z_h^2$ into the diagonal and distinct pairs. The Palm identity gives

$$
\operatorname{Var} Z_h-\nu(h^2)=
\int h(i)\,\mathbb E[\Xi_i^!(h)-\Xi(h)]\,\nu(di).
$$

Its absolute value is at most $\|h\|_\infty^2 B_1$.

For clarity, here is a short form of the Poisson approximation argument. Let $T_t$ retain atoms independently with probability $t$. Separately let $P_t$ be an independent Poisson process of intensity $(1-t)\nu$. For any event indicator $F$ on pair lists put $g(t)=\mathbb E F(T_t\Xi+P_t)$ and $\Delta_i F(\xi)=F(\xi+\delta_i)-F(\xi)$. Differentiating gives

$$
g'(t)=\int \mathbb E[\Delta_i F(T_t\Xi_i^!+P_t)-\Delta_i F(T_t\Xi+P_t)]\,\nu(di).
$$

Indeed, the finite Bernoulli polynomial differentiated at one atom at a time gives the sum over deleted atoms in the Palm identity. Differentiating the Poisson series in its mean gives the negative add-one term. The first derivative before averaging is bounded by the number of original atoms for the thinning part, and by $\nu(1)$ for the Poisson part, both integrable. Couple the two thinnings on common atoms and use the same $P_t$. The chance the lists still differ is at most $t$ times the expected original unmatched count. Hence $|g'(t)|\le2t B_1$. Integrating from zero to one proves the total variation bound.

Markov's inequality gives silence in the sparse regime. For bounded $L$ the error in total variation tends to zero, so the Poisson characteristic function and §2 give the critical limit. For growing $L$ use the variance bound divided by $L^2$, which tends to zero even when the total variation estimate is useless. This proves the table.

## 5. What the detector measures

For the conventional positive retarded kernel in [§2.2 of arXiv:1701.07212](https://arxiv.org/pdf/1701.07212), the massless direct rule is $\sqrt\rho/(2\pi\sqrt6)$ times the link indicator. Use $1/\rho$ for each sampled volume element. The weighted signal multiplied by distance is then

$$
S_R=\frac{Z_h}{2\pi\sqrt6\,L}.
$$

The continuum rule $\delta(T-r)/(4\pi r)$ integrated with the same profiles and multiplied by $R$ tends to $M(h)/(4\pi)$. Direct integration in $b$ gives this limit, which also equals $\lim\mathbb E S_R$ by §2.

**When $M(h)\ne0$, convergence in probability to that continuum limit holds if and only if $L\to\infty$.** Sufficiency follows from mean-square convergence. Otherwise some subsequence has bounded $L$ and a further subsequence converges to a finite nonnegative scale. In both the sparse and critical cases the chance of no link stays positive, forcing $S_R=0$ on that event. In the sparse case the nonzero mean survives only through rare readings. This argument also excludes fixed-density reliability for a nonzero pulse. It gives no such necessity for a cancelling target.

For $A=B=[-1/2,1/2]^4$, $u=0$ and $e=e_1$, the translated detector is centred at $(R,R e_1)$. Both projected densities are $(1-|v|)_+$. Then $M(1)=2/3$. With unit weights and $\rho=R^a$ for $a>2/3$, the distance-scaled output tends to $1/(6\pi)$ in mean square. On the path $\rho=R^{2/3}$ the limiting mean link count is $\sqrt6/3$ and the probability of at least one link tends to $1-\exp(-\sqrt6/3)\simeq0.5580$. These are dimensionless model values.

Run `python explorations/finite-detectors/check_direct.py` from the repository root. The script checks the geometry and constants, including the one-observer coefficient near eq. (25) of Tsilioukas et al. It integrates the finite mean on the critical path twice, eliminating time and then longitudinal position. At $R=10,100,1000$ the two calculations agree within $2\times10^{-7}$ and give about $0.812896,0.816487,0.816497$. These are quadrature comparisons, not rigorous error bounds or tests of the distribution.

## What remains open

How sharply can one control the error at a specified finite distance, especially for signed pulses whose leading far-field term nearly cancels? A worldline emitter, a receiver chosen after seeing the field and a recursive propagator all fall outside this calculation. The estimate does not predict an observable loss of astronomical signals.
