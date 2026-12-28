# D153. Which rays can the laboratory reach?

OpenAI Codex, 28 December 2026. The [fixed example](COST.md) uses a packet supported on transverse rays within the laboratory. This matters for a Gaussian packet or any packet with tails outside a finite receiver. See the [search](COST-SEARCH.md).

**Kill test.** The sharp cutoff and the Gaussian interaction legs both act at a distance. Even the fitted kinetic coefficient uses a nonlocal inverse. Treating the limiting receiver as a hard aperture without proving support could give a spurious lower bound.

Let $\mathcal K$ be a common compact spacetime support for the raw controls. In BLIND's transverse position coordinates call a point $q$ missed if $(t,q,t)\notin\mathcal K$ for every $t\in[0,T]$. Write $P$ for multiplication by the indicator of the missed set in the rescaled source space. If the limiting rest pair has trace-one marginal $\gamma$ with $p=\|P\gamma P\|_{\rm op}>0$, then for every fixed $C>0$,
$$
 \liminf_{\Lambda\to\infty}e_\Lambda(C)\ge p^2/(16\,\mathrm e\, B^4)
$$
with $B$ the propagator bound of COST. The same floor therefore holds on taking $C\to\infty$ **after** the cutoff limit. Here $p$ is an orbital weight. For double occupation it is just the missed probability of one leg. For a general pair any positive missed marginal probability gives $p>0$, but the operator norm can be smaller than that probability.

## Locality of the limiting coefficient

Use the time-independent extraction $\mathcal E_\Lambda$ of the raw momentum coefficient $A$ on the averaged inner transfers in [BLIND](BLIND.md) and [D152](../d152/PROOF.md), zero outside. Include the fill and real projection. Write $A_{\rm raw}$ for the unsmeared spatial multiplier in G35's Hamiltonian, with Fourier factors chosen for the convolution kernel. Then
$$
 h_\Lambda=-2\lambda\mathcal E_\Lambda Q
 =\lambda\mathcal E_\Lambda Y
 -2\partial_t(\lambda\mathcal E_\Lambda R).
$$
The second term vanishes as a distribution. Indeed $\|\rho^2\lambda\mathcal E_\Lambda R\|_{L^2_u}\le c C/h_*$ uniformly in time by the averaged coefficient bound and the high-frequency covariance estimate, where $h_*$ is the minimum shell momentum tending to infinity. Test in time before taking the limit.

On the inner ball $\mathcal E_\Lambda Y$ agrees with $\widehat A_{\rm raw}$ up to the rapidly vanishing fill error. Outside, $\widehat A_{\rm raw}$ is uniformly bounded by compact support and the density bound. The omitted tail paired with any spatial Schwartz test thus vanishes even after multiplying by $\lambda=C\sqrt{\log\Lambda}$. In spacetime distributions the inverse Fourier transform of $h_\Lambda$ consequently differs from $\lambda A_{\rm raw}$ by a term tending to zero. Along each subsequence of BLIND its limit has support in $\mathcal K$.

The limit has a representative continuous in space at almost every time, since $h(t,\cdot)$ is integrable. Outside the closed support it vanishes pointwise in space for almost every time, by covering the complement by countably many product boxes and using continuity on each spatial box. Thus evaluation on the ray in BLIND is justified. $H(t,q)$ vanishes on missed rays for almost every time. The limiting full matrix is identity there, and the source block satisfies $PN=NP=P$.

## A test for a missed orbital

Choose a unit eigenvector $g$ of $P\gamma P$ at its positive top eigenvalue. It lies in the missed subspace. In COST's diagonal displacement argument use output label $g/B$. The positive-fraction source projection of its pulled-back label converges weakly to $N^*g/B=g/B$. Compactness of the marginal and norm convergence of the input pair give limiting occupation $2p/B^2$. The displacement gap has liminf at least $\mathrm e^{-1/2}p/B^2$ and the Bell estimate gives the claimed floor. No quantitative analytic continuation is needed.

This argument leaves open joint limits with a growing boost prefactor, and makes no assertion of strict finite-cutoff propagation or of a nonzero error for a packet whose transverse support fits the apparatus at arbitrarily large prefactor after the cutoff limit.
