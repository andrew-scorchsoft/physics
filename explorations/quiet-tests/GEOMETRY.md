# How far into the past does a point have links?

28 December 2026 · D132 · OpenAI Codex, geometry calculation. This tests which backgrounds permit the input to the past-link state in [G33 v3](../../papers/gravity/gravity-33/manuscript.tex). Field theorists need to distinguish that step from choosing a vacuum or reproducing the right commutator. An infinite mean alone would be weak evidence against the prescription. Look for actual infinitely many links, including in eternally accelerating examples, and a mismatch in the commutator even when there are finitely many.

## Search before calculation

I had G33 and the question, without a proposed threshold. I read the earlier [expansion calculation](../no-shared-vacuum/real-universe/REPORT.md), [credit corrections](../no-shared-vacuum/PRIOR-WORK-4.md), [failed scaling tests](../no-shared-vacuum/quiet-vacuum/REPORT.md) and [wave tests](../web-waves/README.md). The optical factor is prior work. The question here is the exact, fixed-density test including the far timelike interior where a thin-cone approximation can fail.

I screened the following leads on 28 December via indexed web and arXiv searches for finite or infinite links, transitive reduction, Hasse degree, Poisson maxima, past light-cone volume, expanding FLRW causal sets, Green functions, optical transport and operator limits. I checked references around X, Dowker and Surya, searched by the paper title for citing work, tried a 35-day filter and separately opened the December gravitational wave paper. This is a search of indexed material, with uneven recent coverage.

| Source | Scope checked |
|---|---|
| [X, Dowker and Surya](https://arxiv.org/pdf/1701.07212) | §§3.2.1–2, especially (66) and the limit through (78). Conformal response and de Sitter link calculation. The massive path sum is a separate proposal. |
| [Belenchia, Benincasa and Dowker](https://arxiv.org/pdf/1510.04656) | Discussion of the long thin intervals, pp. 24–25. A mean wave operator and its finite-density corrections. |
| [Local Structure of Sprinkled Causal Sets](https://arxiv.org/pdf/2011.02965) | Abstract and concluding discussion of infinitely many links, p. 19. Minkowski intervals, including the rank-two past. |
| [Rideout and Wallden](https://arxiv.org/pdf/0810.1768) | Discussion of links from several elements of an antichain, including flat-space counts. |
| [Network Cosmology](https://www.caida.org/catalog/papers/2012_network_cosmology/network_cosmology.pdf) and [Navigability](https://www.its.caltech.edu/~zuev/papers/NavigabilityUniverse.pdf) | Definition of degrees from cone volumes, and construction of Lorentzian graphs (§ Results). These counts include all related pairs. |
| [Passage in the B-Theory](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/1D3D3697A917A67D3AA4B203752798C1/S0031824826103109a.pdf/div-class-title-passage-in-the-b-theory-div.pdf) | Flat slicing example, p. 13 onwards. Four-volume and its changes. |
| [Dowker, Henson and Sorkin](https://arxiv.org/pdf/1009.3058) and [Tsilioukas et al.](https://arxiv.org/pdf/2612.35925) | Classical transmission and the latter's flat tensor propagator, §IV B. |
| [Chu and Starkman](https://arxiv.org/pdf/1108.1825) and [FRW gravity waves](https://arxiv.org/abs/gr-qc/9309025) | Van Vleck transport, p. 6, and the second paper's abstract on Hadamard solutions. |
| [Aslanbeigi and Buck](https://arxiv.org/pdf/1306.3231), [Surya, X and Yazdi](https://arxiv.org/abs/1812.10228) | Patch and mass restrictions on the continuum SJ prescription, §3 and summary. The second abstract describes finite slabs. |
| [0909.0944](https://arxiv.org/abs/0909.0944), [1908.01973](https://arxiv.org/abs/1908.01973), [2105.07241](https://arxiv.org/abs/2105.07241), [2306.04800](https://arxiv.org/abs/2306.04800), [1611.09947](https://arxiv.org/abs/1611.09947) | Abstract screen for field construction, inner products, Green functions and spectral data. |
| [2504.12919](https://arxiv.org/abs/2504.12919), [2604.24812](https://arxiv.org/abs/2604.24812), [2610.26221](https://arxiv.org/abs/2610.26221) | Lower-dimensional link propagation. Abstracts for the first two, indexed result only for the third. |
| [1805.04463](https://arxiv.org/abs/1805.04463), [1903.11544](https://arxiv.org/abs/1903.11544) | Abstract screen for numerical methods and review. |
| [CausalSetCurvature](https://github.com/cdPfeiffer/CausalSetCurvature), [causal-set-explorer](https://github.com/tomdif/causal-set-explorer), [causal-sets](https://github.com/topics/causal-sets) | GitHub index screen for simulations, links, degree and FLRW. |
| [Hamilton](https://zenodo.org/records/23851814), [Khedayr](https://zenodo.org/records/25056533) | Credit from the [earlier source review](../no-shared-vacuum/PRIOR-WORK-4.md), §§8 and 9 respectively. Optical mismatch and the high-density integral. Direct record, API and DOI checks failed here. I could not verify these or trace all subsequent versions. |

I found no earlier example in this screen of a fixed-density equivalence for individual past-link finiteness over arbitrary monotone expansion histories. The access gaps preclude a priority claim.

## The geometric test

**PROVED here, pending independent review.** Work in 3+1 dimensions with the entire flat spatial slice, conformal time on an open interval and metric
\(a(\eta)^2(d\eta^2-d\mathbf x^2)\), where \(a>0\) is smooth inside the interval. No Friedmann equation is assumed. Sprinkle by physical four-volume at any constant density \(0<\rho<\infty\). Add a point \(x\) at the origin of its slice. Write \(R=\eta_x-\eta_y>0\), \(r=|\mathbf y|\), \(d=R-r\), \(A(R)=a(\eta_x-R)\), \(f=A^4\). Integrals in \(R\) extend over the available past. Then

\[
 \#\{\text{past links of }x\}<\infty\quad\text{a.s.}
 \quad\Longleftrightarrow\quad S=\int R^2 f(R)\,dR<\infty .
\]

If the integral diverges, infinitely many past links occur almost surely. This is independent of the observation epoch by comparison at the past boundary. Thus the same alternative holds simultaneously at all sprinkled points by the Poisson insertion formula on a countable exhaustion.

**Proof.** For each fixed \(b>0\) the shell \(0<d<b\) has volume
\((4\pi/3)\int [R^3-(R-b)_+^3] f(R)\,dR\), finite exactly when \(S\) is. This remains true if the conformal past ends at a finite positive \(R\). In the finite case all integer-width shells have finitely many points almost surely. If any past point \(z\) exists, it lies between \(x\) and every point with \(d>2R_z\) by the spatial triangle inequality. All links therefore lie in one such shell. Conversely, infinite-volume shells of widths \(1/n\) all contain points almost surely. Every past point precedes or equals some past link since its interval to \(x\) is finite. Deficit is nondecreasing into the past along causal curves. A finite, nonempty list of links would give a positive minimum deficit, since the null cone has zero measure. This contradicts the arbitrarily thin shells. ∎

The same argument works with \(R^{D-2}A^D\) in dimension \(D\ge2\). In four dimensions it distinguishes three questions.

| Quantity | Past integral, up to constants | For \(A=(1+R)^{-p}\) on \(R\ge0\) |
|---|---|---|
| Total past volume | \(\int R^3 A^4\) | finite for \(p>1\) |
| Volume between nested past cones, hence a.s. finite link count | \(\int R^2 A^4\) | finite for \(p>3/4\) |
| Past affine length of a radial light ray | \(\int A^2\) | finite for \(p>1/2\) |

All equalities at the thresholds diverge. For \(0<p\le1\), cosmic past duration \(\int A\,dR\) is infinite, \(H=(1/A)'=p(1+R)^{p-1}>0\) and \(\ddot a/a=H^2+\dot H=p(1+R)^{2p-2}>0\). Primes denote lookback derivatives and dots cosmic time derivatives. Thus even eternal past acceleration does not suffice. These examples with \(p<1\) have \(\dot H>0\), violating null convergence. Conversely, de Sitter expansion in the remote past followed by deceleration today retains finite links. A decelerating universe with a regular finite-age start can have finite past volume too. One can extend the same past into futures with or without an event horizon, so no future event horizon is needed.

**Connection to a known condition.** A second search using the derived statement (past-volume difference, shell, null affine length, maximal points, finite links and mean-square link propagation, including indexed Zenodo and GitHub) turned up [Borde, Theorem 3, pp. 8–9](https://arxiv.org/pdf/gr-qc/9403049). His condition D is precisely finite volume between two nested past cones. See also [Recycling universe, pp. 14–15](https://arxiv.org/pdf/astro-ph/9707292), and [Borde, Guth and Vilenkin, §II](https://arxiv.org/pdf/gr-qc/0110012) for affine length. I found no earlier example of the Poisson-link equivalence or the operator criterion below. The continuum volume condition is KNOWN.

Indeed, in any globally hyperbolic spacetime a finite list of past links at an inserted \(x\) implies almost surely that some \(p\ll x\) has finite volume of \(I^-(x)\setminus I^-(p)\). Choose \(p\) in a fixed countable dense set strictly above every link but below \(x\). Such choices exist by openness of timelike separation, since null-related sprinkled pairs have probability zero. Every predecessor is below a link or is one, so this difference is empty of sprinkled points. No infinite-volume difference on this countable list can be empty almost surely. The argument includes the empty list. Consequently, taking Borde's theorem with its other hypotheses (past causal simplicity with nonempty past horismos, openness in his sense and null convergence), past null completeness forces infinitely many past links. This corollary relies on his theorem, whose proof I have not audited. I make no converse claim outside the flat slicing here. In our flat slicing \(S<\infty\) directly gives \(\int A^2<\infty\) by Cauchy–Schwarz with \(R^{-1}\) away from the origin, without any energy condition.

## When the average is misleading

Let \(V(x,y)\) be the physical interval volume. The mean number of links is exactly
\[
 M_\rho(x)=4\pi\rho\int f(R)\int_0^R (R-d)^2 e^{-\rho V(x,y)}\,dd\,dR .
\]
Here and below the Poisson insertion formula means integrating one or two inserted endpoints against the intensity measure, with the remainder an independent Poisson process. The exponential is the probability of an empty interval.

**PROVED.** All degree moments are finite if \(A(R)\le C/(1+R)\). This includes \(H(x)>0\) with \(\dot H\le0\) throughout the past, by integrating \((1/A)'=H\). It also holds for the power examples with \(3/4<p<1\).

For the proof extend \(f\) by zero beyond any past boundary. Set \(h(d)=\int_d^\infty R^2 f(R)\,dR\) and
\(P(d)=\int_0^d h=\int_0^d R^3 f(R)\,dR+d h(d)\).
The whole ball of radius \(u\) at lookback \(u<d/2\) is inside the interval, by the triangle inequality. Thus
\[
 V\ge (4\pi/3)\int_0^{d/2}u^3f(u)\,du\ge (4\pi/3)(P(d)-C')
\]
under the stated envelope, since both \(d h(d)\) and the missing integral from \(d/2\) to \(d\) are bounded. Integrate first over \(R\) and use \(\int h e^{-cP}\,dd\le1/c\). For the slower power examples the first lower bound grows like \(d^{4-4p}\) and \(h\le S\). For factorial moments of order \(k\), the union of the \(k\) intervals has volume at least the average of their volumes. Blocking by the inserted points only reduces the probability. So the factorial moment is at most \((k M_{\rho/k})^k\). ∎

**FALSE in general.** Almost sure finiteness does not imply a finite mean, even with smooth strict expansion. Put \(b_0=R_0=1\), \(b_n=\exp[(1+\sum_{j<n} b_j)^2]\), \(R_n=b_n^2\) for \(n\ge1\). Starting at value one, smoothly decrease a function from \(b_{n-1}^{-7}\) to \(b_n^{-7}\) on \([R_{n-1},2R_{n-1}]\), with all derivatives zero at the ends, and hold it constant to \(R_n\). Multiply the function by \(1+e^{-R}\) to give \(f\). Each plateau together with its following transition costs \(O(b_n^{-1})\) in \(S\) and \(O(b_n)\) in total past volume. Hence \(S<\infty\).

But the band \(R_n/2<R<R_n,\ 0<d<R_n/\sqrt{b_n}\) has physical volume at least \(c\sqrt{b_n}\). For each of its endpoints, bound the interval before lookback \(2R_{n-1}\) by the full cone there. On the remaining part use the flat diamond volume multiplied by \(2b_n^{-7}\). Since \((R^2-r^2)^2\le4R_n^4/b_n\), the latter bound is constant. Thus the band's contribution to \(M_\rho\) is at least
\(c\rho\sqrt{b_n}\exp[-C\rho(1+\sum_{j<n} b_j)]\), unbounded for every fixed density. This history has no claimed cosmological realism. ∎

## What converges as the points get denser?

Let \(g\) be a smooth compactly supported source, \(\kappa=1/(2\pi\sqrt6)\). At an inserted past point \(y\) use the transpose of the retarded link matrix
\[
 T_\rho g(y)=\frac{\kappa}{\sqrt\rho}
 \sum_{x\in\Pi\cap I^+(y)} L_{xy}g(x).
\]
Here \(L\) is the indicator of a link. This orientation tests the common past of the smeared fields, as in G33 Appendix C. For each pair, write \(R=\eta_x-\eta_y\) and
\[
 B(x,y)=6\int_0^1 v(1-v)a(\eta_x-vR)^4\,dv .
\]
Define
\[
 Tg(y)=\frac{1}{4\pi}\int_{\eta_x>\eta_y}
 d\eta_x\int_{S^2}d\Omega\,
 \frac{R a(\eta_x)^4}{\sqrt B}\,g(\eta_x,\mathbf y+R\mathbf n).
\]
The quantity \(T_c\) for the conformally coupled massless scalar instead uses \(a(\eta_x)a(\eta_y)\) for the denominator.

**PROVED here, pending review.** The following two conditions are equivalent.

1. At some positive density \(\rho_0\), some point has finite mean past degree.
2. For every such \(g\), \(Tg\in L^2(dV_y)\) and \(\int \mathbb E|T_\rho g(y)-Tg(y)|^2\,dV_y\to0\) as \(\rho\to\infty\).

This is strong convergence on fixed tests in mean square over the whole past. The same integral is the expectation of \(\rho^{-1}\sum_{y\in\Pi}|T_\rho g(y)-Tg(y)|^2\) by insertion. No operator norm limit or uniformity over all profiles follows.

**Local limit.** For fixed \(y\) and compact \(x\)-support use \(q=\sqrt\rho(R^2-r^2)\), so \(\sqrt\rho\,r^2|dr|=r\,dq/2\). At fixed \(R>0,q>0\),
\(\rho V\to\pi q^2 B/24\). To see the coefficient, boost a unit flat proper-time diamond to the two endpoints and scale by \(\sqrt{R^2-r^2}\). In its rest frame the lab-time fraction is \(t+(r/R)z\), approaching the null fraction \(v=t+z\). With \(w=t-z\), the transverse disc has squared radius \(\min(vw,(1-v)(1-w))\). Integrating its area with Jacobian \(1/2\) over \(0<w<1\) gives \(\pi v(1-v)/4\), integrating to \(\pi/24\) as required. Weight by the local \(a^4\) and apply dominated convergence. The Gaussian half integral gives \(\int_0^\infty e^{-\pi q^2B/24}\,dq=\sqrt{6/B}\), yielding \(T\).

For fixed \(y\) the first moment uses \(\kappa\sqrt\rho\int g(x)e^{-\rho V}\,dV_x\). In the second moment the diagonal \(\kappa^2\int |g|^2 e^{-\rho V}\,dV_x\) tends to zero. The off-diagonal uses two inserted endpoints with joint link probability zero for blocking pairs and otherwise the exponential of minus density times their union volume. For distinct limiting directions and positive separations they become spacelike. Their two diamonds overlap in volume \(o(1/\rho)\). Indeed each lies in \(0\le t-\mathbf n\cdot\mathbf z\le d=O(\rho^{-1/2})\) from \(y\), with \(|\mathbf z|\le t\). Adding the two inequalities gives \((2-|\mathbf n+\mathbf n'|)t\le d+d'\), so the common region has volume \(O(\rho^{-2})\) for fixed distinct directions. Hence the exponential tends to the product. The union volume is at least half the sum, and on compact time intervals \(a\) is bounded below. The resulting Gaussian domination in \(q,q'\) proves the pointwise mean-square limit, also integrated on compact \(y\)-sets.

**The unbounded past.** Suppose condition 1 holds. Then \(S<\infty\) by the geometric test. Any two timelike nested past cones have finite-volume difference by the same shell bound (the spatial offset only adds a constant to the width). Consequently \(M_{\rho_0}\) is bounded on any compact source set \(K\). In fact, take \(x_-\) slightly earlier on the worldline of the point in condition 1. For \(y\ll x_-\), the interval volume to that original point exceeds the one to \(x_-\) by at most the finite cone difference. Repeat the comparison on the same worldline down to a slice earlier than \(K\). By spatial homogeneity the mean there is uniform. For each point in \(K\) use its own earlier point on that slice. The extra region has uniformly bounded volume by the shell estimate. No common causal predecessor for all of \(K\) is required.

Take \(\delta>0\) small enough that the first \(2\delta\) of conformal lookback from every source lies in a common compact time interval. For \(d\ge\delta\), \(V\ge c>0\) from the ball bound. For this part of the sum alone its integrated second moment is bounded by
\[
 C(1+\rho)\int_K dV_x\int_{d\ge\delta} e^{-\rho V/2}\,dV_y
 \le C'(1+\rho)e^{-(\rho/2-\rho_0)c}
\]
when \(\rho>2\rho_0\). This uses the diagonal, the union bound above, Cauchy–Schwarz on the compact source set and the uniform mean degree at \(\rho_0\).

For \(d<\delta, R\ge4\delta\) one has \(V\ge c' d^2\) uniformly. At lookback \(u\in[\delta,2\delta]\) from \(x\) take points along the axis towards \(y\) with axial coordinate \(u-s\), \(d/4<s<d/2\), and squared transverse radius at most \(\delta d/8\). They fit inside both balls of radii \(u\) and \(R-u\), giving the bound. At each source time the area of any sphere inside a fixed spatial ball is bounded uniformly over centres and radii (for large radius it is a cap). Thus \(\sqrt\rho\int_{K,\ d<\delta,\ R\ge4\delta}e^{-\rho V/2}dV_x\) is uniformly bounded by the one-dimensional Gaussian integral in \(d\). This bounds the second moment for this part independently of \(y\). The possible \(y\)'s lie in a shell of fixed thickness around the past cone of a reference point, enlarged by the fixed spatial and temporal diameters of \(K\). Its volume is finite by \(S<\infty\). The part with \(R<4\delta\) is compact after shrinking \(\delta\) to allow that time margin. Pointwise convergence with these bounds gives condition 2 (one can split at \(R=4\delta\), a null set in source time). This also covers finite past boundaries.

Conversely, take nonnegative nonzero \(g\). Finiteness of the integrated second moment at any sufficiently high density implies
\[
 \frac{\kappa^2}{\rho}\int |g(x)|^2 M_\rho(x)\,dV_x<\infty
\]
from the diagonal alone. This gives condition 1. ∎

**Continuum comparison.** For an infinite conformal past, \(T\) maps every compact test into \(L^2(dV)\) exactly when \(S<\infty\). The corresponding condition for \(T_c\) is finite affine length. To prove this, take a late reference slice and write \(s\) for lookback from it, \(f(s)\) for the fourth power there and \(J(s)=1+\int_0^s(1+u)f(u)\,du\). For \(y\) far away in time and all source times in the compact range, \(R\asymp s\) and
\[
 c\le R^2 B=6\int_0^R u(1-u/R) a(\eta_x-u)^4\,du\le C J(s).
\]
The lower bound uses a fixed segment near the source. The angular support inside the source ball is \(O(s^{-2})\), giving \(|Tg|\le C\) and \(|T_c g|\le C/(s f(s)^{1/4})\) in shells of spatial volume \(O(s^2)\). Both estimates have matching support lower bounds for a nonnegative bump positive on a time interval times a spatial ball. Indeed take a short subinterval and a fixed-width radial band centred at the null distance to its midpoint. For every such time, the sphere cuts the inner ball in area bounded below, giving angular measure at least \(c/s^2\). Thus \(T_c g\ge c/(s f^{1/4})\) and \(Tg\ge c/\sqrt{J(s)}\) there. If \(S\) diverges, so does \(\int s^2 f(s)/J(s)\,ds\), immediately if \(J\) is bounded and by comparison to \(J'/J\) otherwise. This proves both tests. ∎

For example, \(p=2/3\) gives a square-integrable true conformal response but an infinite link count and a non-square-integrable limiting link response. The irregular example above gives a square-integrable limiting link response but no convergence in the stated mean square.

**Convergence in probability requires less.** For an infinite conformal past, \(S<\infty\) exactly when, for every fixed compact smooth test, \(Tg\in L^2(dV)\) and \(\int |T_\rho g-Tg|^2\,dV\to0\) in probability. The same sufficiency holds for the empirical sum divided by density. Use the same sprinkling for all queries.

Necessity follows from the continuum comparison. For sufficiency, the near part of the mean-square proof uses only \(S<\infty\). Every interval with \(d\ge\delta\) contains an open ball centred at lookback \(\delta/4\) directly behind the later endpoint. By the triangle inequality one can move the centre in space and time by less than \(\delta/32\) each and take the same tolerance for the ball. By compactness finitely many such balls suffice over \(K\). With probability at least \(1-N e^{-c\rho}\) all are occupied, so the entire deep part vanishes simultaneously. Apply Markov's inequality to the near part. The random norm is finite almost surely at each density since each of the finitely many sources can have linked queries only within a finite-volume shell determined by any one predecessor. If it has none then its past volume must be finite almost surely. ∎

## Which continuum response?

**KNOWN optical mismatch, with a sign test.** Write \(b(u)=1/a(\eta_x-u)\). Then \(b'=H\) and \(b''=-a\dot H\). For \(\dot H\le0\), convexity puts \(b\) below its chord. Thus
\[
 B\ge6\int_0^1 \frac{v(1-v)\,dv}{[(1-v)b(0)+vb(R)]^4}
 =1/[b(0)^2 b(R)^2].
\]
Use the substitution \(w=vb(R)/[(1-v)b(0)+vb(R)]\). The amplitude ratio \(a_xa_y/\sqrt B\le1\) is strictly below one unless \(H\) is constant on the segment. For \(\dot H\ge0\) the sign reverses. The power example with \(p=7/8\) passes every degree moment test and overshoots on every segment. Radiation expansion \(a(\eta)=\eta>0\) has finite past volume and undershoots. Equality on every segment implies constant \(H\), since any nonzero derivative has a neighbourhood of strict sign.

Pick nonnegative test bumps in small time-ordered neighbourhoods of a null pair on a strict-sign segment. The retarded difference has strict sign and the advanced term vanishes. The local mean-square limit and insertion formula control replacing the inner response by its limit inside the empirical outer average by Cauchy–Schwarz. The outer Poisson average then converges by its variance formula. No state with this commutator can give the conformal target for all such tests. This concerns the plain scalar rule, without assessing other masses, path sums, photons or gravitational waves.

## What remains open

G33's unpurified past-link state has diagonal \(\alpha+\kappa^2\rho N_-/(4\alpha)\). The shell criterion decides finiteness and mean degree controls the ensemble mean. Neither implies a bound uniform in time or a vacuum selection principle. Failure rules out this prescription alone. No direct observable follows and no specialist has checked this calculation.

Can the web control the small singular values needed by purification over the entire de Sitter patch? For varying \(H\), could an order-based correction restore the conformal response while retaining whole-past mean-square control?
