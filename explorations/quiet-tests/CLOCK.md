# Removing the supplied clock on the entire expanding patch

D132 · OpenAI Codex · 28 December 2026. [Geometry](GEOMETRY.md) shows why two infinite pasts can differ by a finite amount. [Purification](PAST.md) gives convergence on slowly growing slabs if a clock is supplied. Can the former supply the latter? The obvious failures to test are remote points in the wrong slab, and conditioning on a clock made from the very links whose noise needs controlling.

## Statement and inputs

**Theorem.** On the full Poincaré patch of four-dimensional de Sitter with the G33 massless link commutator, there is a deterministic order prescription for a covariance finite at every point almost surely, equivariant under the flat-slicing group, with

$$
 \mathbb E|W_\rho(f,g)-W_{\rm BD}(f,g)|\to0
$$

for every smooth compact test pair. It needs the time-oriented order, density and one fixed reference unit of length. It needs neither a labelling by time nor the value of $H$ nor the target state. $H>0$ is fixed as density grows. The result concerns smeared mean absolute error with $1/\rho$ in each smearing. This is an existence theorem in the G33 sense. It changes the uncut purification by introducing cuts, correlating their positions and explicitly restoring the missing commutator. It does not prove that a field evolves into this state or that the prescription is unique.

Use radius units first. Let $c_0=4\pi/3$, $t=-\log u$ and $\rho=\rho_{\rm phys}/H^4$. Define $P_x$ to be the set of strict predecessors. Put

$$
 n(x)-n(y)=|P_x\setminus P_y|-|P_y\setminus P_x|.
$$

These integers exist simultaneously almost surely. At remote conformal time $v$, two past balls differ only in a shell of bounded width whose volume integral has tail $O(\int^\infty v^{-2}dv)$. Apply insertion on a countable exhaustion. Finite differences add by cancellation, and increase by at least one along each strict relation. Choose any additive origin. There is no need to find the earliest point.

Choose $A=\sqrt{\log\log\rho}$ at large density. Use intervals of integer height of width $M=\lceil c_0\rho A\rceil$, averaging over all $M$ integer shifts. At any other density use $A\ge1$ by extending the formula constantly below a fixed large threshold. In each interval use exactly the graph projection covariance in [PAST](PAST.md) with $b=A^{1/4}$ and all within-interval links. Add its cross-interval correction
$cI+G_cG_c^*/(4c)+i(G_c-G_c^*)/2$ with $c=1/b$ on the whole space, in the normalised counting convention. Here $G_c$ consists of the omitted signed retarded entries divided by density. Average the **two-point forms** and use the quasifree extension. Shifting the origin permutes the summands. They are positive and have exactly the required antisymmetric part by the factorisations in PAST. No field value in this rule uses the embedding.

## Why the infinite construction is defined

Introduce a virtual origin $o$ at $(u,\mathbf x)=(1,0)$ **for the proof only**, without adding an event. Compute $n(x)$ relative to $P_o$ by the same difference. For any two fixed locations the signed difference of the volumes of the two disjoint residual pasts is exactly $c_0(t_x-t_y)$. Indeed truncate both cones at $u=T$ and subtract the two volumes in [COUNTS §1](COUNTS.md) before sending $T$ to infinity. With one or two inserted points the count difference is the corresponding difference of independent Poisson counts plus a correction of absolute size at most two.

For timelike separation $l=|t_x-t_y|$ the count increment on inserting the two endpoints is $1+\operatorname{Poisson}(c_0\rho l)$, by nesting. At fixed $l$ the volume of possible related points per $dl$ is $c_0(e^l-1)^3$ towards the future and $c_0(1-e^{-l})^3$ towards the past, by integrating the spatial ball.
Consequently for sufficiently high density the expected number of related points with integer gap below $M$ is finite. Beyond $l\ge4M/(c_0\rho)$ the lower-tail bound is $\exp(-c_0\rho l/8)$ or smaller.

For the result only large densities are needed. At small densities the graph domain still makes sense even without finite columns, by the following definition, which avoids any such simultaneous assertion. Use on each interval the closed span of $(f,bG^*f)$ for finite vectors $f$ as in PAST. Every row of $G$ is finite by G33 Theorem 7, so each of these vectors exists. The projection onto this span and the compression of $J$ are defined whether or not the span is a graph. The algebra $F^*JF=ib(G-G^*)$ on finite tests and the positive part formula use only this span. Thus the covariance is always defined, with real diagonal bounded by a deterministic constant at each density times one plus the point's past link count. At high densities the preceding Poisson estimate gives both finite rows and finite columns, as required for the perpendicular graph argument below.

## Comparing a random slab with a deterministic slab

Fix a phase. Divide the height boundaries by $c_0\rho$ to obtain the corresponding times, and let $I$ be the deterministic time slab containing zero (half-open convention). Let $I'$ be the random height slab with the same index. Write $L=M/(c_0\rho)$. We allow $L$ to be any fixed positive multiple of $A$ up to rounding, and $b$ a fixed positive multiple of $A^{1/4}$, throughout. All estimates are uniform in phase. Constants in $e^{CA}$ may depend on these multiples. We need to compare only the relevant part of the web. A uniform error in the clock over all space would be unjustified.

Put $\delta=\rho^{-1/4}$. Take a deterministic spatial ball of radius $D=e^{C_1 A}$ large enough to contain every intermediate support in the projection approximation of PAST and the original compact test. Use times $|t|\le 2L+2$ in this box. The following event has complement of probability smaller than every inverse power of $\rho$.

1. All points in a larger box of time range $|t|\le 10L+20$ and radius $D+2e^{10L+20}$ have clock error $|n(x)/(c_0\rho)-t_x|\le\delta$.
2. No point in the original box has a related point at $l> 5L+5$ with absolute count difference at most $M$.

For 1, the symmetric difference of either past with $P_o$ has volume at most $e^{CA}$. Up to coordinate $v$ comparable with the larger radius plus the largest $u$, bound by both full truncated cones. Beyond it the shell width is at most a constant times that scale and $\int v^{-2}dv$ cancels it. Poisson concentration on the two disjoint pieces and insertion give failure probability at most $C\rho e^{CA}\exp(-c'\sqrt\rho e^{-CA})$. For 2, insert both points, integrate the preceding lower-tail bound against $\rho O(e^{3l})dl$, and multiply by $\rho e^{CA}$ for the first point. These bounds allow $C_1$ large but fixed.

On this event all relevant links internal to $I'$ are inside the larger box, by the causal speed bound and 2. Use zero extension on the full sampled Hilbert space and denote the two within-slab link operators by $G'$ and $G_I$. Their matrix entries on a common pair agree since both intervals are causally convex. On any deterministic input $j$ supported in the smaller box the difference can involve only a source or an observation point in one of the two deterministic strips of width $2\delta$ about the cuts. Thus, in either direction, with $\mathbf1_E$ denoting the event indicator and $P$ evaluation,

$$
 \mathbb E\,\mathbf1_E\|(G'-G_I)^{(*)}Pj\|_\rho^2
 \le C e^{CA}\|j\|_\infty^2 \delta .
$$

Indeed dominate absolutely by unsigned links in the larger box with a strip on the output, plus unsigned links with a strip on the input. Drop the event **after** this domination. The half-exponent two-link bound in PAST costs $e^{CA}$ per observation point including the diagonal. A strip on the output gives the small volume factor. A strip on the input gives the same factor since each first-moment radial integral after scaling is bounded by $e^{CA}$ per unit cosmic time. Thus the off-diagonal costs $e^{CA}\delta^2$ per point and the repeated endpoint costs $e^{CA}\rho^{-1/2}\delta$. The same bound holds for differences of membership projections by single-point insertion. No independence from the process defining the clock has been used.

Here is how to apply the comparison without assuming a small operator norm. Extend the continuum functions on $I$ by zero, and take the web graph projection for $I'$ to be zero outside its two copies of that slab. For each deterministic pair in the geometric-series approximation of PAST use its approximate decomposition into
$(p,bG^*p)+(-bGq,q)$ on $I$. On the web substitute $p'=1_{I'}Pp$, $q'=1_{I'}Pq$ and $G'$ in these two vectors. The former is in the graph and the latter perpendicular to it. Both have finite support almost surely at sufficiently high density.

Each substituted vector differs from the sampled continuum expression, on the event in root mean square, by at most $\exp(e^{CA})(\rho^{-1/80}+\sqrt\delta)$ using the PAST response estimate and the strip bound. The membership factors inside the products are automatic since $G'$ has zeros off its block. The geometric-series approximation, projection contraction, positive-part polynomial and final pairing estimates in PAST therefore apply unchanged on the event. More explicitly there are $O(m)$ projection errors per monomial, total coefficient cost $2^m$ with $m=\lceil e^{KA}\rceil$, and the strip error still tends to zero after these factors. All deterministic Schur bounds, support radii and smoothness costs there remain of the same form when replacing $2A$ by $C A$ and choosing the constants in the geometric series accordingly. The contraction bound and Poisson quadrature need only upper bounds on nonnegative errors, so imposing the event never increases them. Thus the comparison in mean absolute error on the event holds for any fixed compact source inside $I$ away from its cuts, also inside $I'$ on the event.

## Restoring the other links

For all except a fraction $O((\log A)/L+1/M)$ of the phases, zero is more than $2\log A$ from both cuts. On the event above every fixed test is in that one slab at large density. Its continuum contribution tends uniformly to BD by the Riccati estimate in PAST ($T\ge A^2$, $\epsilon\le A^{-2}$). Any omitted past link from its support ends at $u\ge A$ on the event. Indeed all candidate endpoints before that depth lie inside the larger box, where 1 controls both clocks. The real correction on a real test therefore costs $O_f(c+1/(Ac))$ in expectation by the $1/A$ response tail in PAST. Bad phases cost $O_f(1+b+1/c)$ each, since the sum of squared responses from separate slabs is bounded by the squared full response to $|f|$. Their total cost vanishes.

On the complement of the event bound the real form by the same starting form **before** expectation. The part of the squared full advanced response at $u>A$ costs $O_f((b+1/c)/A)$ even unconditionally. Up to $A$ the entire test past of interest lies in a bounded box of volume at most $e^{CA}$. Its crudest matrix bound is polynomial in $\rho$ and the Poisson count there, so Cauchy–Schwarz with the failure probability suffices. The imaginary part on a compact pair is fixed and converges by the one-step estimate. Polarise the real part and extend sesquilinearly. This proves the theorem.

## Units and limitations

The scale can be specified without knowing the curvature. Pick a fixed length $\ell_0>0$, use $\bar\rho=\rho_{\rm phys}\ell_0^4$ and run the prescription with that number, using $\ell_0$ units also for the strength and smearing. To check this, let $h=H\ell_0$. Then $\bar\rho=h^4\rho$ and $\bar A/A\to1$. The period in cosmic radius units is asymptotic to $h^4 A$. The normalised operator in reference units is $h^{-2}G$, so the effective graph parameter in radius units is $\bar b/h^2$ and the correction constant is $h^2\bar c$, exactly its reciprocal. The two-point kernel in reference units is $h^2$ times the radius-unit kernel as required for a dimension-one field. These fixed factors preserve every limit above. This removes knowledge of $H$ from the rule. It does not prove uniformity as $H$ goes to zero.

The clock needs comparisons across infinite pasts, although the differences are finite. Neither locality of preparation nor efficient computability from a finite observational record follows. The outer partition and its scales are choices. Finite orders can instead use [the separate predecessor-weighted construction](COUNTS.md). It remains open whether direct purification without cuts or averaging has the same limit.
