# Independent mathematical answer to D215

The practical issue is whether the curvature hypotheses used for geometric learning could control exact ball classifiers. The most direct failure mode of a proposed construction would be an unintended shortcut. Test this by letting the metric only raise lengths, starting with equal cross-distances and unique shortest paths.

## PROVED — a single metric close to flat in dimension four, all positive radii

Fix any finite order k and ε>0. There is a complete smooth metric g on R⁴, arbitrarily close to Euclidean in the uniform C^{k+2} topology, with sup |∇^j Rm|_g and sup |∇^j Ric|_g below ε for 0≤j≤k. For every r>0, open and closed g-balls of radius exactly r both have infinite VC dimension. Given any R>0, there is also a single such smooth metric close to flat on a torus of side 10R giving infinite VC for every 0<r≤R. All these conclusions persist in every dimension above four by taking a flat product.

Write R⁴=R²⊕R². Choose directions u_i in the first unit circle for i≥1, and directions v_j in the second indexed by j=(n,S) with n≥1 and S⊆{1,…,n}. In each circle the directions admit pairwise disjoint open arcs (take angles 2^{-m} in an enumeration). Choose smooth nonnegative angular functions α_i, β_j, each supported inside the corresponding arc and equal to 1 at its direction. On S¹×S¹ set

    F(u,v) = ∑ a_{ij} α_i(u) β_j(v),

where the sum is over i≤n, i∉S, j=(n,S). Choose each coefficient strictly positive so the ℓ-th summand has C^ℓ norm ≤2^{-ℓ}. Then the series converges in every C^m and F(u_i,v_j) is positive exactly for the selected excluded pairs. Put

    f(x,y) = exp(−1/|x|²−1/|y|²) F(x/|x|,y/|y|)

when x,y≠0 and zero otherwise. Derivatives of an angular factor of order p cost at most a constant times |x|^{-p} or |y|^{-p}. The exponential dominates every inverse power at zero, so f is smooth and all derivatives are bounded. Set g=exp(2δf)g_E for δ>0. This metric is uniformly equivalent to Euclidean, hence complete. As δ tends to zero, g converges uniformly in every fixed finite derivative order to the Euclidean metric. Curvature and its j-th covariant derivatives are smooth functions of the metric, its inverse and its derivatives through order j+2, giving the stated bounds by choosing δ small.

Fix r>0 and a=r/√2. Place data at P_i=(a u_i,0) and preliminary centres at Q_j=(0,a v_j). All cross-distances are r before perturbation. The open segment between these endpoints has angular directions exactly (u_i,v_j) everywhere. For i∈S it still has length r. For i≤n outside S the distance becomes strictly greater than r. Indeed, equality would force a minimising g-path (which exists by completeness) to have Euclidean length r by g≥g_E, hence follow the unique straight segment, whose g-length is strictly greater. Now replace Q_j by (0,b v_j) for b<a sufficiently close to a. The finitely many excluded distances remain strictly above r by continuity. Every included segment has unchanged angular directions and length √(a²+b²)<r. This establishes strict shattering for every n and every radius on the same metric.

For the torus take the above f multiplied by a smooth nonnegative cut-off equal to 1 on the Euclidean ball of radius R and zero outside radius 2R, then descend from the fundamental cube by periodic extension. For r≤R all the designated segments lie within radius R and are uniquely shortest in the original flat torus since differences in each coordinate are less than half its side. The proof is unchanged. In a flat product, projecting onto the example cannot lengthen a path and constant extra coordinates realise the original distance.

## PROVED — third dimension with small curvature and first derivatives

For any n one can make a metric arbitrarily C³-close to the flat metric on a fixed three-torus with open and closed radius-one VC dimension at least n. On complete R³ one metric suffices to realise all n. Rescale to change the fixed radius.

Take p(s)=1−√(1−s²), A(s)=(s,0,p(s)), B(t)=(0,t,1−p(t)). Then |A(s)−B(t)|²=1+2p(s)p(t). For n fixed, choose n distinct s_i and 2^n distinct t_j in [h,2h] with gaps ≥h/2^n in either family. Index j by all subsets S_j of [n]. The cross-distances are strictly greater than 1 and at most 1+16h⁴ for h small. In the central slab 1/3≤z≤2/3 the transverse positions of each straight segment are ((1−z)s_i,z t_j)+O(h³) uniformly by linear interpolation in z. Thus for h small depending on n the segments are separated at a common z by at least h/(4·2^n).

For included pairs i∈S_j discount Euclidean lengths in a tube of transverse radius w=h/(32·2^n) about the corresponding segment in the slab. More explicitly choose a smooth bump 0≤χ≤1 supported in (1/3,2/3) and equal to one on [2/5,3/5], and a smooth bump 0≤ψ≤1 supported inside the unit disc, equal to one at zero. Multiply Euclidean lengths by

    λ=1−100h⁴∑_{i∈S_j} χ(z)ψ(((x,y)−L_{ij}(z))/w),

where L_{ij} is the transverse position on the straight segment, and set g=λ²g_E. The supports are disjoint. The C³ norm of λ−1 is O(h⁴ w^{-3}), tending to zero at fixed n. Every included straight segment saves at least 20h⁴, more than its excess above 1.

If an excluded pair had g-distance at most 1, a minimiser would have Euclidean length at most 1/(1−100h⁴)≤1+200h⁴. Every point on such a path has sum of distances to the endpoints at most that value. Its perpendicular distance d to their line satisfies 2√((|A−B|/2)²+d²)≤1+200h⁴ by reflection and the triangle inequality. Thus d=O(h²). In the slab, transverse distance to its own line at the same z is also O(h²) since the line slope is O(h). This is less than w for small h, so no discount can be reached. The original Euclidean distance exceeds 1, a contradiction. The same argument works in a flat torus of side 10 by lifting the path, since no other endpoint translate can be reached at that Euclidean length. On R³ translate the blocks by (10n,0,0) and choose h separately in each with a common small C³ bound and λ≥0.99. No path of g-length ≤1 between paired endpoints can meet an unrelated block. This locally finite union gives a smooth complete metric with uniformly arbitrarily small Rm, Ric and first covariant derivatives, and infinite VC dimension at radius one.

The result addresses the question in Do et al., arXiv 2611.13337v2, p. 12, end of §3.5. It does not determine the two-dimensional case, nor impose any uniform classification margin. Strict gaps can go to zero. No experimental prediction follows from the construction.
