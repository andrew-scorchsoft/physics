# Uniform packet criterion and plumbing controls

Take a compact pole-free momentum chart with submersive total momentum $P\in\mathbb R^{10}$ and spare shape variables $u$. After algebraic differences and physical subtraction, let $f_T(P)=\int du\,h(P,u)J(P,u)C_T(P,u)$ with smooth compact packet $h$, coordinate density $J$ and regulated coefficient $C_T$. Use $\widehat f(X)=\int dP\,e^{iPX}f(P)$.

**Sufficient estimate.** If $f_T$ has common compact support and uniform $H^s$ norm $M$, $s>5$, then Plancherel and Cauchy–Schwarz give for $R\ge1$
$$\int_{|X|>R}|\widehat f_T(X)|\,d^{10}X
\le (2\pi)^5 M\sqrt{\Omega_9/(2s-10)}\,R^{5-s}.$$
At $s=6$ the tail is $O(1/R)$. If $f_T$ also converges distributionally, the Fourier transforms converge pointwise on bounded sets (common compact support), with a uniform bound there by the $L^2$ norm. The uniform tail gives $L^1$ convergence of transforms. Consequently bounded smooth position cutoffs tending to unity can be removed jointly with $T$; the result is $(2\pi)^{10} f(0)$ in this convention, with the continuous representative supplied by the bound. At fixed $T$, no joint uniformity is required. Alternatively uniform $C^{12}$ on the compact support gives Fourier decay by six applications of $1-\Delta_P$ and $O(R^{-2})$ tail. The same applies to phase-stripped transition currents; a polynomial growth factor of degree $\ell$ requires $s>5+\ell$.

This sufficient criterion avoids any large-momentum bound on string form factors. The physical issue is whether the *complete* coefficient in a fixed physical subtraction, not isolated surfaces or moving regulator charts, has the uniform bound.

## Fixed regular sewing

Sen 2104.11109 §4.1 removes the open zero-level terms, treating exceptional states separately; the ordinary positive-level gap is at least 1 in its $L_0=n$ units. On a regular fixed gluing chart with a convergent analytic $q$-series, suppose the momentum $C^6$ norms of coefficients are bounded by $M r^{-n}$ from the Cauchy estimate on $|q|=r$. With $q=e^{-t}$ and $t_0=-\log r$, the integrated massive collar after $S>t_0$ is bounded by
$$\frac{M e^{-\Delta(S-t_0)}}{\Delta(1-e^{-(S-t_0)})}.$$
Finite polynomial powers of $t$ from derivatives retain exponential decay. The estimates can be iterated for independent regular collars. They do not extend automatically to a family approaching spurious poles, vanishing gap, or unmatched retained states. At this order the actual pair-disc dependence on momenta is meromorphic away from its poles; a fixed real timelike channel cannot instead be bounded by an unsubtracted Euclidean Schwinger integral.

For basic closed massless tubes, with $a>0$ the Euclidean proper-time normalisation, the integrated one-tube self-contraction tail in ten dimensions is
$$\int_S^\infty(dt)(4\pi a t)^{-5}=(4\pi a)^{-5}S^{-4}/4.$$
For two closed tubes with integrated loop momentum $q$ and one external mark $p$, completing the square gives
$$\int \frac{d^{10}q}{(2\pi)^{10}}e^{-a[tq^2+u(q+p)^2]}=(4\pi a(t+u))^{-5}e^{-atu p^2/(t+u)}.$$
Continue analytically to null $p$; $p^2=0$ on the physical packet chart, so the last factor is identically one and tangential derivatives preserve it. The integrated tail in the positive quadrant with $t+u>S$ is $(4\pi a)^{-5}S^{-3}/3$. Finite polynomial numerator derivatives are controlled by shifted Gaussian moments when the sewn vertices satisfy the corresponding bounded coefficients. This is a basic kernel estimate, not an evaluation of all physical closed sewing numerators or an arbitrary off-shell derivative bound. In particular raw timelike fixed-channel Schwinger integrals grow, and off-shell thresholds can spoil higher differentiability. Actual fixed pair-disc poles require the analytically continued/Feynman propagator on a pole-free packet support.

At this order first differences cancel source-free vacuum three-hole and one-holed-torus terms. Pair discs have proper-subset closed channels; the one-mark annulus admits the basic integrated loop kernel above. One must keep the full physical projection/ghost/boundary subtraction. Sen 2407.06278 §2 excludes closed degenerations in the Wilsonian vertex and reconstructs them by closed sewing. These estimates suggest a route to uniform $H^6$ at fixed admissible stubs, not a proof of all stubs or all PCO paths. The soft limit is taken only after localising on compact on-shell packets.

**Spectator caveat.** A rigid-angle spectator at a fixed absolute position $Y$ cannot be decoupled uniformly over all $X$ by sending $Y$ to infinity: the region $X\approx Y$ always exists. A co-translated spectator, an algebraic rigid quotient, or an ordered compact-position limit is needed. D407 BOSON uses the coincident spectator gauge insertion. The actual prescribed source/normal-fibre regulator must be shown covariant.

## An actual bare worldsheet warning

Agmon et al. (2.67–70), (2.79–80) give an unprojected logarithmic open-strip term proportional to
$$\log\epsilon\,\sum_{i<j}p_i\cdot p_j=\tfrac12 P^2\log\epsilon$$
for null waves. It vanishes on the exact momentum delta. But take smooth compact $\chi(X/R)$ with $\chi(0)=1$ and $\Box_\eta\chi(0)\ne0$, $\delta_R=(2\pi)^{-10}\widehat{\chi_R}$ and a compact packet $h$ equal to one near zero. Then
$$\int \delta_R(P) P^2h(P)dP=-R^{-2}\Box_\eta\chi(0)+O(R^{-M})$$
for every $M$, by Fourier differentiation and Schwartz tails. A simultaneous path $|\log\epsilon|\propto R^2$ gives an artificial finite term. The physical retained-state projection removes the raw contribution; D407 equal-total replacement also cancels the scalar residue identically before integration because within-group pair sums depend only on its total squared and cross-pair sums depend on the same total. This is not a new physical correction. It explains why imposing momentum conservation before comparing raw simultaneous regulator limits is unsafe. The analogous fermionic residue has not been checked here.

For a coefficient depending jointly on centre and momentum, a uniform $H^6_P$ norm *alone* is not sufficient: take $F_X(P)=(1+|X|)^{-6}e^{-iP\cdot X}F_0(P)$ with smooth compact $F_0$ of nonzero integral. Its $H^6_P$ is bounded but Fourier evaluation at $X$ decays only like $|X|^{-6}$, not integrably in ten dimensions. In an exactly translated atlas with a finite family of bounded local offsets $s$, a sufficient stronger estimate is $H^6_P H^6_s$ on compact offset charts (use a smooth extension or interior cutoffs). Sobolev embedding in the at most ten offset dimensions bounds $\sup_s |\widehat F(X,s)|$ by the $H^6_s$ envelope; weighted Plancherel in $P$ then yields the same integrated $O(R^{-1})$ tail. This handles repeated translated overlapping chart profiles, not arbitrary position-dependent regulator shifts.