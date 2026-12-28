# Reconstructing the whole moving field

28 December 2026 · D157 extension. A single regional mean, [studied separately](DYNAMIC-INDEPENDENT.md), may hide local departures. This test asks what it costs to find **every** departure down to a given absolute error. [Pre-calculation comparison](FIELD-PRIOR.md).

## Result and failure tests

Work in a four-dimensional flat chart with $g=\mathrm{diag}(-1,1,1,1)$, unit cube $[0,1]^4$ as target, and fixed laboratory padding, say $[-20,21]^4$. Let $D$ be symmetric, componentwise bounded by one and unit Lipschitz, conserved in distributions. Take the [nine directions and translated ramps](../horizon-information/records/INDEPENDENT.md) at lengths 1 and 2 anywhere they fit. Each scalar reading incurs unknown error at most $\delta\in[0,1]$. Allow $N\ge1$ deterministic, possibly adaptive, queries. The minimax worst-case uniform error in $D^a{}_b$ modulo **one constant** times the identity has order

$$
 \boxed{N^{-1/4}+\sqrt{\delta}} .
$$

This recovers a defect in supplied coordinates. It does not reconstruct a metric, its gauge or matter from raw optical signals. Constants depend on the fixed design. The estimate can be discontinuous across cell boundaries.

Two shortcuts fail. A missed interior conserved bump has zero integral but changes the field. Conversely, estimating the trace-free part pointwise to accuracy $h$ and propagating that bound through the trace estimate can cost $h\log(1/h)$, as [R328](../horizon-information/laws/balance.md) warns. We avoid this loss by measuring each scale directly.

## Lower bounds

Take a compact smooth bump $\psi$ inside a unit four-cube with nonzero mixed spatial derivative. Use the tensor
$D_{11}=\psi_{,22},\ D_{22}=\psi_{,11},\ D_{12}=D_{21}=-\psi_{,12}$, other components zero. It is conserved by commuting derivatives. Allow time dependence. Scale a translated copy to side $h$ and multiply the resulting tensor values by $c h$ for a fixed small $c$ (equivalently scale the potential by $ch^3$). Disjoint copies with coefficients in $[-1,1]$ obey the budgets, and the mixed spatial component cannot be fitted by an identity.

* Pack more than $N$ copies with $h\asymp N^{-1/4}$ in the target. Follow the all-zero transcript. The resulting $N$ linear functionals have a nonzero kernel vector on their span. Normalise the largest absolute coefficient to one. Opposite fields on this vector have identical transcripts, even without error, and their quotient separation is at least a constant times $h$. This is the usual dimension lower bound with conserved inputs.
* A single such bump meets each segment over affine length at most $2h$, so every normalised ramp has absolute size $O(h^2)$. Use $h=c'\sqrt{\delta}$ with sufficiently small $c'$ to permit the same reported zeros. This works even for arbitrarily many starts. The zero-noise term needs no example at $\delta=0$.

A nonzero field compactly supported in the interior cannot be invariant along an entire straight direction. Take the larger lower bound.

## One weighted functional at scale r

Let $q=D(k,k)$ and let $\Phi$ be a fixed Lipschitz weight supported in the centred unit cube $[-1/2,1/2]^4$. For $0<r\le1$, cube centre $c$, we estimate
$\int\Phi(z)q(c+rz)\,dz$. For an integer $M\ge1$ use $O(M^{7/2})$ readings with error

$$
 C_\Phi(r/M+\delta/r).
$$

Use orthonormal Euclidean coordinates $(y,u)$ for $z$, with axis $e=k/\sqrt2$ in $u$. Integrate on $[-1,1]^3\times[-1,1]$, which contains the rotated support. All scaled points are in the padding, including their continuations. Split the transverse cube into $M^3$ cells, the axial interval into $K=\lceil\sqrt M\rceil$ equal bins. Write $w_{ij}$ for the exact integral of the rotated weight on cell $i$ and bin $j$. Use $w_{ij}$ times the **unweighted axial average** of $q$ at the transverse midpoint.

* Changing only the transverse argument of $q$ costs $O(r/M)$ after summing. For the remaining axial integration, subtract the bin mean of $q$ and the bin mean of $\Phi$ at each fixed transverse argument. The integral of the product of the two deviations is bounded by cell volume times $O(r/K^2)$, by their two oscillations. This exact bin mass prevents an $O(1/M)$ error on constant fields.
* Write $W=W_1q$ and $A=A_1q=2W_2q-(W+W(\cdot+k))/2$. Along the physical axial coordinate $s=ru$ one has $q=A-\partial_s W/\sqrt2$. Use the midpoint value of $A$ minus the endpoint difference of $W$ divided by $\sqrt2$ times the physical bin length $2r/K$ (that is, subtract $(W_+-W_-)/(\sqrt2\,2r/K)$). Because $\partial_s A=(q(x+k)-q(x))/\sqrt2$ is uniformly Lipschitz, this midpoint substitution costs $O(r^2/K^2)$.
* The box readings carry bounded total absolute coefficient. Reuse each shared endpoint reading. For each transverse cell the sum of the absolute successive differences of $w_{ij}$, including zero outside the range, is $O(M^{-3}/K)$ by Lipschitz continuity of $\Phi$ (the two end masses have that bound too). Therefore all endpoint errors cost $O(\delta/r)$ after differencing weights, without a factor of $K$. There is no independence assumption on the errors.

This proves the functional estimate. The constants are uniform for a finite family of weights, including signed ones.

## One trace constant on the whole cube

Write $D^a{}_b=S^a{}_b+f\delta^a_b$ with $S$ traceless. The nine contractions recover $S$ by a fixed linear map. Also $\partial_b f=-\partial_a S^a{}_b$. Choose a normalised product bump $\phi$ in the centred cube, for instance products of normalised $(1-4t^2)_+^4$. Let $f_Q$ denote its rescaled mean in a dyadic cube $Q$. For a child $Q'$ use parent coordinates. Its normalised weight minus that of the parent has the form $\operatorname{div} H$ with compactly supported $C^2$ vector $H$ on the parent. Explicitly telescope the difference of products by changing one factor at a time. In each term replace the changed factor (child minus parent) by its primitive from $-\infty$ to the coordinate. Both factors have equal integrals, so this primitive vanishes on the far side. Use that term in the corresponding component of $H$.

Integrate by parts twice, once using conservation. With parent centre $c$ and side $r$,

$$
 f_{Q'}-f_Q=-\int (\partial_a H^b)(z)\, S^a{}_b(c+rz)\,dz .
$$

The scale factors cancel. There are only sixteen child types. Apply the functional rule to each increment, and to the leaf mean of $S$. Sum the increments along each path from the root. This estimates the mean tensor minus $f_{\rm root} I$ throughout the tree. Replacing a leaf mean by any value in a leaf of side $h$ costs $O(h)$.

Take dyadic $h$ and $M=\lceil(r/h)^{9/8}\rceil$ at each level including leaves. Along one path the errors sum to

$$
 O\left(\sum_{r=h,2h,\ldots,1}\left[h(h/r)^{1/8}+\delta/r\right]\right)
 =O(h+\delta/h).
$$

The total reading count is bounded by a constant times

$$
 \sum_r r^{-4} (r/h)^{63/16}
 =h^{-4}\sum_r(h/r)^{1/16}=O(h^{-4}).
$$

Choose $h$ comparable to $\max(N^{-1/4},\sqrt\delta)$, with a sufficiently large constant and dyadic rounding to meet the reading budget. If this exceeds one use zero as estimate. This proves the claimed order. The slow geometric sum makes the constants potentially large.

## Processing, precision and physical resolution

The resource statement counts readings, not their implementation. For accuracy $\eta$, a construction uses $O(\eta^{-4})$ readings with errors $O(\eta^2)$ including digitisation. This tolerance order is necessary in the adversarial absolute error model even with infinitely many starts. Lipschitz continuity makes $O(\eta^2)$ positioning and normalised direction errors sufficient with fixed lengths and padding. Use full-range uniform bins with $O(\log(1/\eta))$ bits. This is a sufficient design. The noise lower bound alone does not exclude adaptive comparisons at bin edges.

For the stated polynomial bump the weights can be generated in bounded real arithmetic per bin up to a fixed design constant. In scaled variables clip each box by the fixed polynomial pieces of the rotated support. The resulting four-polytopes have bounded face count. Enumerate vertices by intersecting four independent planes, triangulate faces and cone to interior centroids, integrate the bounded-degree polynomials by affine substitution and simplex moments. Degenerate zero-volume pieces cost nothing. All normals are fixed algebraic numbers of bounded degree. Dyadic centres and rational grid fractions have logarithmic bit length, so a fixed number of such operations including sign comparisons takes polynomial time in that length and linear space (coordinates can be chosen in a fixed multiquadratic field). Round each final contribution to $O(h^6)$ absolute error before summing. There are $O(h^{-4})$ terms globally, with only polynomially large magnitudes. Thus a depth-first traversal emitting cells uses $O(\log^2(1/h))$ working bits for its stack and $O(h^{-4}\operatorname{polylog}(1/h))$ bit operations. Bin endpoints can be retained from the previous axial bin. The emitted array is additional storage. Disjoint bumps with independent signs give $\Omega(h^{-4})$ bits for a self-contained uniform reconstruction at sufficiently small constant times $h$, by separating the sign patterns in the quotient norm. This does not force comparable streaming workspace.

**Open.** What remains for a single average, curved backgrounds, imperfect optical corrections and a realistic cost of placing probes? The full-field proof deliberately buys many local readings that an optimal mean estimator might avoid.
