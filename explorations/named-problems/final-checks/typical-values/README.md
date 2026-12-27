# How often can the field stay small?

Gravity 13 follow-up · D38–D41, D48 and D55 · 27 December 2026 · AI-assisted mathematical working note, no specialist review

[Original question and proposed Theorem C](../double-check/does-weak-noise-grow.md) · [Audit of Section 7](AUDIT.md) · [Literature check](PRIOR.md) · [Gravity 13](../../../../papers/gravity/gravity-13/README.md)

## Leading weak-noise rate in version 8

[Theorem 15 and its working proof](weak/README.md) connect Theorem 4 to D51. For both signed count rules the typical log rate and the lower and upper RMS log rates are asymptotic to $(s_*/2)\sqrt{\epsilon}$. See the [interval certificates](weak/upweak_enclose.md), [search](weak/wprior.md) and [review](../../../../papers/gravity/gravity-13/reviews/referee-9.md). This answer concerns a prescribed point. The detector threshold is a separate problem.

## Upper bounds in version 7

[Theorem 14, proof and certificates](d48.md) give $g\ell_k<1.38$ for K5 and $g\ell_k<1.28$ for K7 at $\epsilon=0.03$. The bounds also hold for the upper rate of the root mean square and almost surely for the upper rate along one ray. The [absolute-weight calculation](d48direct.md) stops above 1.93 and 1.82 respectively. The improvement uses the signed mean and shared interval volume. The true rates remain unknown. [Review record](../../../../papers/gravity/gravity-13/reviews/referee-8.md).

## Limiting rate in version 6

[Theorem 13 and Appendix H](../../../../papers/gravity/gravity-13/limit.tex) answer D41 for the point response defined below. At fixed density and fixed nonzero exponentially decaying real count weights there is a deterministic $0<g<\infty$ with

$$
T^{-1}\log |F_T|\longrightarrow g\quad\text{in probability}.
$$

The rate using $\log(1+|F_T|)$ converges in every finite $L^p$ for $p\ge1$. The proof transfers a large interior response to the boundary differences used in Appendix G, then compares long intervals with averages of independent shorter ones. [Review record](../../../../papers/gravity/gravity-13/reviews/referee-7.md).

Equation (H10) gives a limit of finite integrals. At fixed weights $g$ scales as $\rho^{1/4}$. At $\varepsilon=0.03$ the [original certified upper bounds](bounds.md) on $g\ell_k$ are 2.04 for six layers and 1.91 for eight. Finding a tight bracket remains open. The [matched fits](comparison.md) isolate the effect of changing the order of taking magnitudes and medians in a finite run. The archive contains initial-layer fields and cannot identify $g$.

## Exponential lower bound in version 5

[Theorem 12 and Appendix G](../../../../papers/gravity/gravity-13/rate.tex) answer D40. For the weights below, some $\sigma>0$ satisfies

$$
\sup_a\Pr(|F_T-a|\le e^{\sigma T})=O(T^{-1/8}).
$$

The proof uses the four-edge estimate, keeps the two boundary differences when splitting, and controls the shortfall of a capped logarithm. [Review and controls](../../../../papers/gravity/gravity-13/reviews/referee-6.md) · [Exact split test](check_split.py) · [Limiting rate for nonnegative weights](NONNEGATIVE.md).

## Stronger bound in Gravity 13 version 4

[Theorem 10 and Corollary 11](../../../../papers/gravity/gravity-13/noise.tex) and [Appendix F](../../../../papers/gravity/gravity-13/typical.tex) now include this argument. Parts F.6–F.9 use it to show that the magnitude of the point response exceeds every fixed power of time in probability (D39, R124). See the [review](../../../../papers/gravity/gravity-13/reviews/referee-5.md) and the [additional literature search](PRIOR.md). The original polynomial estimate below remains sharper for a fixed interval.

## Four-edge result

A growing mean square can come entirely from exceptionally large values on rare samples. Here the field itself escapes every bounded interval in probability. The argument below also gives a polynomial lower scale. Rare samples could still account for the exponential rate of the mean square.

Use signature $(+---)$ in four-dimensional Minkowski space. Write $I(p,q)$ for the open causal interval, $s(p,q)=(q-p)^2$ and $\tau(p,q)=\sqrt{s(p,q)}$ for ordered points. Its volume is $\pi s(p,q)^2/24$. Units are fixed throughout. Sprinkle a homogeneous Poisson process of fixed density $\rho>0$. Add a unit source at 0 and an observation point $x=(T,\mathbf0)$. Let $F_T$ be the sum over all chains from 0 to $x$ of the product over consecutive edges $(p,q)$ of $U(N(p,q))$, where $N$ counts **all** interior points in $I(p,q)$. The real sequence $U$ is nonzero and satisfies $|U(j)|\le Bq^j$ for some $B\ge1$ and $0<q<1$. Signs are arbitrary.

**Theorem.** For all sufficiently large $T$ and every $L\ge0$,

$$
\sup_{a\in\mathbb R}\Pr\{|F_T-a|\le L\}\le C(1+L)T^{-2/3}.
\tag{1}
$$

The constants may depend on $U$ and $\rho$. In particular $|F_T|$ exceeds any deterministic nonnegative $o(T^{2/3})$ threshold with probability tending to one. A median of $|F_T|$ is at least $cT^{2/3}$ for large $T$. The exponent is a lower bound, with no claim of sharpness.

For the smeared weights in [Gravity 13](../../../../papers/gravity/gravity-13/noise.tex), equation (4), at each fixed $0<\varepsilon<1$, the sequence is a polynomial in the count times $(1-\varepsilon)^j$. The first nonzero layer $k$ gives $U(k)=\varepsilon^{k+1}b_k\ne0$. The finite-layer endpoint $\varepsilon=1$ also qualifies. This proves the point-source conclusion of Section 7 by a different construction. The theorem does not cover arbitrary bounded sequences such as a constant weight.

## 1. Cut off edges of large proper time

Set $h=T^{1/3}$. Keep only chains whose edges all have proper time less than $h/10$, with the same counts as before. Call the resulting sum $H$. Then

$$
\mathbb E|F_T-H|\le C\exp(C T-c h^4).
\tag{2}
$$

Indeed, integrate chains with $n$ sprinkled vertices by the multivariate Mecke formula. Other vertices of the same chain are outside each open edge interval. At a discarded edge the expected absolute weight is at most $B\exp[-\rho(1-q)\pi(h/10)^4/24]$ by the Poisson generating function. Choose the first such edge from the chain geometry. Bound every other weight by $B$. In the remaining integral insert $\exp(-\lambda\Delta t)$ on every edge at total cost $\exp(\lambda T)$. Drop the factor on the last edge and extend each of the first $n$ increments to the whole future cone. Each costs $8\pi\rho/\lambda^4$ including intensity, by integrating spatial balls of radius $t$. Choose $\lambda$ with $8\pi\rho B/\lambda^4<1$ and sum the geometric series. As $h^4=T^{4/3}$ the error exceeds 1 with probability smaller than any inverse power, by Markov's inequality.

## 2. Many separated groups of three points

Inside any fixed open angular patch choose $m\asymp(T/h)^2=h^4$ directions $\mathbf n_i$ separated by at least $100h/T$ in chordal distance. Such a packing follows from the area of spherical caps, using a smaller patch with closure inside the given one. Constants below are independent of $i,T$.

We look for ordered triples $y,z,w$ with all four consecutive squared proper times along $0,y,z,w,x$ in $[1,2]$. For group $i$ require

- $t_y,T-t_w\in[T/2-1.01h,T/2-h]$.
- The spatial directions of $y,w$ are within $0.01h/T$ of $\mathbf n_i$.
- In the rest frame of $w-y$ obtained by a pure boost, the spatial direction of $z-y$ has absolute scalar product at most $1/4$ with the unit axis $\mathbf n_i$ (use the original coordinate axes for the standard boost).

Call this region of triples $\Gamma_i$. Here are the estimates used below.

**Volume.** Each of the outer windows for $y,w$ has four-volume comparable with $Th(h/T)^2=1$, using $d^4y=(|\mathbf y|/2)\,dt_y\,ds(0,y)\,d\Omega$ and the time-reversed formula for $w$. The spatial displacement of $w-y$ is at most $0.04h$ for large $T$, while its duration is between $2h$ and $2.02h$. Thus $D=\tau(y,w)\asymp h$ and the boost speed is below $0.03$. For fixed $y,w$, write $s=s(y,z),s'=s(z,w)$ and $r$ for the rest-frame radius of $z-y$. Then

$$
 t_*=(D^2+s-s')/(2D),\qquad r=\sqrt{t_*^2-s},\qquad
 d^4z=\frac{r}{4D}\,ds\,ds'\,d\Omega_* .
$$

The last identity follows by taking the determinant with respect to $t_*,r$. Since $r/D\to1/2$ uniformly, the allowed volume for $z$ is bounded above and below by positive constants. Hence $|\Gamma_i|\asymp1$. Fixing any subset of the three coordinates leaves a uniformly bounded volume of completions. If $z$ is fixed just use the outer windows. Otherwise integrate $z$ first.

**Separation.** All three points have times within $2h$ of $T/2$ and spatial positions within $5h$ of $(T/2)\mathbf n_i$. Thus any two points from distinct groups have spacelike distance $\sqrt{-(p-p')^2}>10h$. A causal diamond of proper time $d$ has spatial diameter at most $d$ in its rest frame, so no retained edge can contain such a pair, even counting endpoints.

**Bends.** Write $d_1,\ldots,d_4$ for the four increments. The middle two sum to $w-y$, whose proper time exceeds $1.9h$. Each has time component at least $0.8h$ and spatial projection on the axis of absolute value at most $0.4h$ for large $T$, by the transverse band and the boost speed above. The outer two have time components asymptotic to $T/2$ and spatial directions tending uniformly to $\mathbf n_i,-\mathbf n_i$. Thus $(d_1+d_2)^2,(d_3+d_4)^2\ge cTh$. In particular every adjacent sum has proper time greater than $h$ for large $T$.

## 3. Choose points before the coin tosses

Use two independent Poisson processes. Keep a background of density $\rho/2$ and thin a candidate process of density $\rho$ by independent fair coins. Their retained union has precisely the original law. Work first with both processes before thinning.

Put $k=\min\{j:U(j)\ne0\}$. Call a candidate triple in $\Gamma_i$ good if each of its four open edge intervals $I(p,p+d)$ contains exactly $k$ background points, all in $I(p+d/3,p+2d/3)$, and no candidate points. Given the three inserted vertices in the Mecke integral, these conditions have joint probability bounded below by a positive constant. Indeed the four intervals are disjoint, each has volume $v$ between $\pi/24$ and $\pi/6$, and its individual probability is

$$
 e^{-3\rho v/2}\frac{(\rho v/162)^k}{k!}.
$$

Let $N_i$ count good triples. By Mecke and Section 2, $\mathbb E N_i\ge c>0$ and $\mathbb E N_i^2\le C$. For the latter drop the goodness conditions and expand in pairs of triples. For each possible matching of shared vertices integrate the first triple and then the remaining free vertices of the second. The bounded sections above cover every matching, including identical triples.

For $i\ne j$ we claim $|\operatorname{Cov}(N_i,N_j)|\le C h^{-4}$. In the two-triple Mecke integral no vertices can coincide or lie in the other triple's edge intervals, by separation. Only the two initial diamonds and the two final diamonds can overlap. Any other intersection would order vertices of distinct groups or violate the time ordering of the windows.

For two initial diamonds, take $(t,\mathbf v)\in I(0,y)$ and let $\mathbf u$ be the spatial direction of $y$. Causality gives

$$
 0\le t-\mathbf v\cdot\mathbf u\le t_y-|\mathbf y|\le C/T,\qquad
 |\mathbf v-t\mathbf u|^2\le 2Ct/T.
$$

For an intersection the directions differ by at least $99h/T$, hence $t\le C T/h^2$. At time $t$ the longitudinal thickness is at most $C/T$ and the transverse area is at most $Ct/T$. Integrating gives volume $O(h^{-4})$. Reverse time for the terminal diamonds. Replacing both processes in the overlap for the second event with independent copies makes the two events independent. The probability that this changes either test is at most the probability of any old or copied point in the overlap, $O(h^{-4})$. Integration over the two bounded triple volumes proves the covariance estimate.

Let $N=\sum N_i$, $S=\sum N_i^2$ and $M$ be the number of occupied groups ($N_i>0$). Then

$$
 \mathbb E N\ge cm,\quad \operatorname{Var}N=O(m+m^2h^{-4})=O(m),\quad \mathbb E S=O(m).
$$

Chebyshev bounds $\Pr(N<cm/2)$ by $O(1/m)$. On the complement $N^2\le MS$, so

$$
 \mathbb E(1+M)^{-1/2}\le O(1/m)+2\mathbb E\sqrt S/(cm)=O(m^{-1/2}).
\tag{3}
$$

This counts groups, even if some have many triples. No independence of the group counts was assumed.

## 4. A contribution that cannot cancel

In each occupied group choose one good triple deterministically, for instance the lexicographically first. Reveal all thinning coins except the three per selected triple. The unexposed coins remain independent and fair because selection used only positions and process labels.

The truncated field $H$ is a constant plus a sum of functions of the three coins within each group. To see this, expand over potential chains in the unthinned cloud, including vertex presence indicators. A term can depend on a selected point only as a vertex or through an edge containing it. Distinct edges would order two such points. A single retained edge cannot contain points from distinct groups by separation.

For a selected group let $f$ be its table of eight possible contributions. Its full mixed difference (alternating sum over all eight states, positive sign at $111$) equals

$$
 \Delta_1\Delta_2\Delta_3 f= U(k)^4 .
\tag{4}
$$

Indeed, each contributing chain must account for all three selected points. Its vertices must therefore be comparable to each of them, and all intermediate vertices other than the selected ones lie in the four local diamonds. If a selected point is bypassed, an edge must span at least the last third of the preceding step and the first third of the following one, in causal order. This follows from the central subdiamond restriction on the only available interior points, and also holds when several points are bypassed together. By the reverse triangle inequality its proper time is at least $\sqrt{(d_j+d_{j+1})^2}/3>h/10$, so that edge was discarded. If all three are vertices, subdividing any local edge uses a weight with fewer than $k$ points, hence zero. For $k=0$ there are no interior points. The remaining four-edge path gives (4).

## 5. From independent coins to a bound on intervals

By (4) the largest and smallest entries of each table differ by at least $b=|U(k)|^4/4$, because four terms have each sign. Generate an independent uniform state in each group by choosing the two extreme states with combined probability $1/4$ and otherwise one of the other six. Use a fair coin inside the extreme pair. Conditional on $M$, the number $r$ of such pairs is binomial $(M,1/4)$.

After the other choices, the sum is a constant plus independent fair bits with positive coefficients at least $b$. In any interval shorter than $b$, the subsets producing a sum in the interval form an antichain. A uniformly permuted maximal chain meets it at most once and visits a given size-$j$ subset with probability $1/\binom rj$. Hence the probability is at most $\binom r{\lfloor r/2\rfloor}/2^r\le C/\sqrt{1+r}$. This is the classical Erdős–Littlewood–Offord argument. Cover an interval of radius $L+1$ by $O_b(1+L)$ such intervals. Averaging over $r$ costs at most $C/\sqrt{1+M}$ by Chebyshev on $r<M/8$ for $M>0$. Now use (3) and (2), since $|F_T-H|\le1$ suffices to transfer the estimate. This proves (1).

## 6. Compact sources

First insert finitely many distinct fixed source points $p_j$ with nonzero real strengths $J_j$, counting them also as possible vertices and in interval counts. Sum all chains with the strength of their initial source. Observe along a fixed future timelike ray parametrised by proper time $t$. There is a direction $\mathbf n$ with a unique minimiser $p$ of $p_j^0-\mathbf n\cdot\mathbf p_j$ in the ray's rest frame, since each tie set has zero area. The gap persists on a small closed patch with interior.

Translate by $p$ and apply a boost tending to the identity to put the endpoint at $(T,\mathbf0)$, where $T=t+O(1)$. The other sources $u$ have $u^0-\mathbf n'\cdot\mathbf u$ uniformly positive throughout a smaller patch. Thus $(y-u)^2=y^2+u^2-2y\cdot u<0$ for large $T$. No other source can precede $y$ or lie in the first diamond. The other three diamonds are late enough to avoid all sources. Other sources **can** precede $z$ or $w$, but terms depending on all three selected points must start at $p$. Equation (4) gains exactly a factor $J_p$.

Estimate (2) still holds. For each possible ordered sublist of fixed vertices split the chain into finitely many segments between fixed endpoints and apply the exponential integral bound on each segment. The durations sum to $t+O(1)$, extra fixed points only improve the absolute count bound, and one discarded edge supplies the same tail factor. Thus (1) holds with configuration-dependent constants.

Finally take the compact-source convention in Gravity 13, with bounded measurable $J$ supported on a compact set. Put $A=\{J\ne0\}$ and $0<|A|<\infty$. Conditional on the sample in $A$, the exterior process is independent. For any fixed nonempty finite sample, use the inserted-source result above with a full independent Poisson process, conditioned to have no further points in $A$. This conditioning costs at most $e^{\rho|A|}$ in an upper bound. Almost surely the sample is finite and distinct. By dominated convergence, for every nonnegative $L(t)=o(t^{2/3})$,

$$
 \lim_{t\to\infty}\Pr\{|\phi(x_t)|\le L(t)\}
 =\Pr\{N(A)=0\}=e^{-\rho |A|}.
$$

The empty sample gives zero once the endpoint leaves the source. Conditional on a nonempty sample the limit is zero. We claim no uniform rate after averaging over arbitrarily small source strengths.

## Checks

An AI agent given only the problem independently found a thinning construction. A second agent tested the geometry and the possibility of cancellations with several sources. A fresh reader checked the written proof, including the covariance and conditioning steps. The only subsequent clarification to the conclusion concerns the empty-source exception along geometric sequences.

[check_switches.py](check_switches.py) tests the deterministic identity (4) with exact rational arithmetic. Run it with Python 3. It checks all 64 states of two separated triples for each of four first nonzero layers and two signed source strengths. Forward substitution and direct enumeration agree in all 512 cases. This is a check on the local algebra. It does not simulate the asymptotic probability or establish the theorem.

## Scope and open questions

- The divergence is in probability at late observation times. It makes no assertion of eventual growth at every time on a given realisation. For a point source or conditional on a nonempty active sample, along geometric sequences on a common process, inserting only the observation being evaluated each time, summability in (1) does imply almost sure escape of every fixed bounded interval by Borel–Cantelli.
- R140 gives the limiting log rate for signed count weights. How does it compare to the RMS exponent at fixed smearing? The four-edge estimate alone allows polynomial growth. R126 gives exponential growth in probability. It gives no useful onset time, especially as smearing changes.
- Can the proof handle slowly decaying count weights, changing density, or a measured field averaged over a tube? Which parts survive on curved backgrounds?
- There is no direct observational prediction here. A finite simulation with declining amplitudes cannot refute this asymptotic claim. A fixed admissible kernel retaining a positive bounded-interval probability along an unbounded sequence of times would refute it.

For Poisson integration and thinning see Last and Penrose, [Lectures on the Poisson Process](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf), Theorem 4.4 and Corollary 5.9. The combinatorial estimate is proved above.
