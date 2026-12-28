# What can hide from every exterior conformal probe?

28 December 2026 · D139 · [Prior work and tests](PRIOR.md). A bulk inverse problem adjacent to Q0984. **No derivation of gravity.** The clocks and field live on an imposed spacetime.

A region can change the rate of an internal clock while returning exactly the same quantum field to an exterior laboratory. In the example the price is negative integrated null curvature. We calculate the smallest possible worst price including *all* displaced light rays. Converting this to a matter energy cost would require extra physics.

## What the observers can do

In four-dimensional Minkowski coordinates with signature $(-+++)$ and light speed one, compare $\eta$ and $g=u^{-2}\eta$ with $u>0$ smooth and $u-1$ compactly supported inside a bounded open convex region $K$ of spacetime. Both are globally hyperbolic and have the same causal order. The proper-time element along a marked coordinate-rest clock at $p$ changes by the factor $1/u(p)$. Treat this clock as a possible *additional* standard. It is absent from the allowed tests. A coordinate-rest trajectory need not be geodesic.

Give the laboratory a test field, the massless conformally coupled free scalar, identically prepared before the disturbance. Use exterior smearings with support outside $\bar K$. In a conformally transported state the field transforms as $\phi_g=u\phi_\eta$ under the common identification. Indeed
$$
(\Box_g-R_g/6)(u\phi)=u^3\Box_\eta\phi .
$$
This preserves the symplectic form as is immediate on a common earlier Cauchy surface. The two-point function acquires one factor of $u$ at each argument. The same holds for all field products under this identification. The causal Green functions agree on exterior arguments as well. These are direct applications of [Pinamonti](https://arxiv.org/pdf/0806.0803#page=8). An early and a late experiment agree even when propagation goes through $K$.

The exterior smeared Weyl operators pull back to the *same* operators on the initial field algebra. Finite sequences of instruments built from these operators, identical ancillary systems and adaptive choices have equal probabilities branch by branch, by multiplying the same operators and taking the same initial expectation. Coherent and mixed incoming preparations do not help. Any fixed finite encoding and readout of this kind has the same communication statistics, and every retained finite register has the same entropy and correlations. For two equiprobable alternatives even unlimited such data give success probability $1/2$.

This gives neither a finite entropy of a local continuum algebra nor equality of microscopic gravitational entropy. A mass term, freely falling massive clocks, volume-labelled events, a holographic dictionary or backreaction of anomalous stress could invalidate the equivalence. This experiment supplies no metric field equation or matter source. Defining a source by $G(g)/(8\pi G_N)$ would assume the desired dynamics.

## Geometric cost

For each unit spatial direction $n$, let $k=(1,n)$ and use $\lambda=t$ on Minkowski null lines $\ell$ of this direction. On the same line in $g$ use the affine tangent $K_g=u^2 k$ agreeing with $k$ at entry, so $ds=u^{-2}d\lambda$. Define
$$
B_n(u)=\sup_{\ell\parallel k}
\left[-\int_\ell {\rm Ric}_g(K_g,K_g)\,ds\right].
$$
Normalisation is part of the question. The conformal change of the connection gives the affine factor above and $\mathrm{Ric}_g(k,k)=2u''/u$ with primes along the original line. For example substituting $\omega=-\log u$ gives $2[(\omega')^2-\omega'']$. Hence the familiar focusing calculation
$$
-\int_\ell {\rm Ric}_g(K_g,K_g)\,ds
=-2\int_\ell u u''\,dt
=2\int_\ell (u')^2\,dt .
$$
There is no endpoint term. The integral has inverse length units. Any nonconstant compact disturbance has a ray with strictly negative integrated Ricci curvature, so the metrics are genuinely distinct. Nonnegative averaged null convergence on every complete ray rules out the disturbance. This independent geometric assumption does not follow from equivalence of probe records.

## Sharp question with all rays included

Fix $p\in K$ and $A>-1$, and require $u(p)=1+A$. Write $h_\pm(n)>0$ for the times to the boundary along $p\pm h_\pm k$. Put $H(n)=1/h_+(n)+1/h_-(n)$. For any nonempty set of directions $S$ and weights $w(n)$ bounded above and below by positive constants on $S$, the sharp infimum over smooth disturbances is
$$
\boxed{\ \inf_u \sup_{n\in S} w(n) B_n(u)
=2A^2\sup_{n\in S} w(n)H(n).\ }
$$
A single smooth sequence approaches the individual directional lower bounds uniformly in **relative** error for $A\ne0$. Thus differently weighted budgets do not frustrate one another in this flat convex case. A slope discontinuity is allowed only in the limiting profile.

**Lower bound.** Along the central line of each direction split at $p$. Each half changes by magnitude $|A|$. Cauchy–Schwarz gives the two costs $A^2/h_\pm$ before the factor two.

**Attack on sharpness.** Independent linear ramps along the central rays do not yet define a smooth spacetime or control displaced rays. Translate $p$ to zero. Write $\rho(x)=\inf\{s>0:x\in sK\}$ for the gauge of the translated body. Convexity and the interior ball about zero give subadditivity, positive homogeneity and Lipschitz continuity. In particular $\rho(\pm k)=1/h_\pm$. On any line in direction $k$, wherever the derivative exists,
$$
-\rho(-k)\le \partial_k\rho \le \rho(k).
$$
The function $f=(1-\rho)_+$ is supported on $\bar K$. On each line it increases then decreases, allowing constant segments, because the gauge is convex and tends to infinity at both ends. Its increase and decrease each have magnitude at most one. Its slope on the rise is at most $\rho(-k)$ and the absolute slope on the fall at most $\rho(k)$. Integrating the squared derivative separately, each integral bounded by the maximum absolute slope times total change, gives
$$
\int_\ell(\partial_k f)^2\,dt\le H(n)
$$
on *every* line. On the central line equality holds.

Shrink $f$ to $f(x/a)$ with $0<a<1$. Its support is now compact in $K$ and the cost bound is $H(n)/a$. Convolve with a nonnegative smooth unit-mass kernel of sufficiently small support. The same bound holds by Jensen and integration over translated lines. Explicitly, differentiate along each line in the one-dimensional weak sense, average those derivatives over translates and use Fubini. Call the result $F$. Take $u=1+A F/F(0)$. As $a\uparrow1$ and the smoothing radius tends to zero, $F(0)\to1$, $0\le F\le1$. Positivity holds eventually even for $A<0$. The extra multiplicative cost is at most $1/(aF(0)^2)$ relative to the lower bound, independent of direction. This proves the formula.

**Example.** In the diamond $|t|+|\mathbf x|<T$ at its centre the cost is $8A^2/T$. A uniform deficit limit $B_n\le b$ forces $|u(0)-1|\le\sqrt{bT/8}$. Conversely equal exterior data permit any smaller change consistent with positivity and the budget. For a proper-time ratio $r$ use $A=1/r-1$.

**What extra information does the work?** Bounding the deficit on one central line controls that point. Controlling every parallel line in one direction controls every interior point. A finite list of lines need not hit a target point. A bump supported away from the list has zero cost on those lines, with no upper bound on $u(p)$ if $p$ is missed. This assumes no uniform regularity cutoff. The cost is *not* measured by the exterior conformal field, even if it crosses those lines. A calibrated clock or volume density at the point would fix its scale directly. Nothing here fixes the cosmological constant, selects attraction or predicts a deviation in nature.

## Try to remove the flat background

**FALSE** that even pointwise nonnegative null curvature generally suffices to exclude this type of probe ambiguity. Take the complete Einstein cylinder $g_0=-dt^2+d\Omega_3^2$ with unit spatial radius. Its Ricci tensor on $k=(1,n)$ for unit spatial $n$ is 2, and its scalar curvature is 6. Take a smooth compact bump $f$ equal to 1 on a smaller open set, and $u=1+\delta f$. For $g=u^{-2}g_0$,
$$
\mathrm{Ric}_{g}(k,k)=2+2u^{-1}\nabla^2_{g_0}u(k,k).
$$
The Hessian on this normalised null bundle is bounded for $f$. Thus sufficiently small nonzero $\delta$ keeps the curvature strictly positive on every null direction. The scalar curvature on the plateau is $6(1+\delta)^2$, which excludes isometry. The metrics are null complete because the affine rescaling is bounded above and below. The exterior free-field equivalence still applies with the same incoming state. Even the Einstein tensors satisfy the dominant energy inequality by continuity, since the reference orthonormal components are $(3,-1,-1,-1)$ with strict margin and the perturbation has compact support. This last check concerns tensors only. We have no realisation in a common matter action. The zero background null curvature in the sharp calculation is a substantive premise.

[Exact box test](check.py) · [Search limits](PRIOR.md). The sharp extension beyond convex supports or with an independently specified, self-consistent matter equation is unresolved here.
