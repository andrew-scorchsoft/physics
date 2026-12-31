# The undeformed k-instanton integral is a divisor sum

**Status.** Written proof by Claude agents. Three separate AI referees attacked the first version ([reports](reviews/)). This version writes in their repairs. A fourth referee then read it cold and asked for [eleven corrections](reviews/proof-final-read.md), made here. The same referee checked the edits and asked for one more sentence in B5, now added. No specialist has checked it.

**31 December, later review.** [Explicit native proof supplements](native/README.md) supply the flexible-chart estimates, auxiliary-first Ward argument, uniform off-level localisation and all-k canonical spinor/Euler normalization requested after PR #154. Five native investigators and fresh cross-reviewers found no fatal defect under the stated corrected H1 and mathematical measure. See the supplements for remaining assumptions. The complete physical action has not been independently established by this mathematical work.

Write σ(k) = Σ_{d|k} 1/d = σ₁(k)/k. The number is not ours. Dorey, Hollowood and Khoze stated it in 2001 ([hep-th/0011247](https://arxiv.org/abs/hep-th/0011247) (1.12), [hep-th/0105090](https://arxiv.org/abs/hep-th/0105090) (4.8)) by indirect arguments. What follows is a direct proof under stated hypotheses.

## 1. Statements

Let M_k be the centred Hilbert scheme Hilb₀ᵏ(ℂ²) with Nakajima's hyperkähler metric g at a fixed nonzero level ζ. Its real dimension is 4(k−1).

**Theorem A.** The Euler form e(g) is absolutely integrable and ∫_{M_k} e(g) = σ(k).

**Theorem B.** Assume H1 below. The undeformed centred k-instanton integral Z_k(ζ) of Scheinpflug, Wang and Yin ([SWY](https://arxiv.org/abs/2602.21281v1), §4 and Appendix C) converges absolutely for every ζ in ℝ³, including ζ = 0. It does not depend on ζ, and

    Z_k = 2^{3k²+6k−3} π^{9k²/2+2k−1} C^{3k²/2} √k Vol(SU(k)/Z_k) · σ(k).

This is SWY (4.23) with p(k), the number of partitions, replaced by σ(k).

**H1.** The integral is over Hermitian X_μ (μ = 1..4, traceless), Hermitian χ_a (a = 1..6), complex w with w̄ = w†, and the odd partners θ (traceless), λ, μ, μ̄. The bosonic action is C·V_ζ with

    V_ζ = Σ_{a<b} |[χ_a,χ_b]|² + Σ_{a,μ} |[χ_a,X_μ]|² + Σ_a |χ_a w|² + Σ_{c=1}^{3} |F^c(X) + ½W^c − ζ^c|²,

where F^c = (i/2)η̄^c_{μν}[X_μ,X_ν] and W^c = w̄τ^c w, with the relative sign of an ADHM moment map and every coefficient as in SWY (C.3), which are exactly those shown. Convergence and independence of ζ need only positive constants compatible with supersymmetry. The prefactor needs these. The fermion bilinear is the one obtained by reducing six-dimensional N = (1,0) gauge theory with adjoint and fundamental hypermultiplets to a point, so S = C·QΨ with Q² a gauge transformation, with the magnitudes of (C.3).

H1 is a hypothesis about an action. (4.11) of SWY, as printed, does not satisfy it. [PHASE.md](PHASE.md) argues that the string amplitudes do. For k = 2, 3 and 4 an exact calculation finds exactly eight constant supercharges ([ward/](ward/)).

## 2. Theorem A

In this section C is a constant, not the coupling.

### A1. A metric that is exactly a product when clusters separate

*Claim.* There are D₁ < D₂ < … and translation-invariant metrics g⁰_k on Hilbᵏ(ℂ²), each of the form k|dc|² + (centred part), such that if the support splits as A ⊔ B with dist(A,B) > D_k then g⁰_k = g⁰_A × g⁰_B.

*Proof.* By induction. Let W′ be the open set where some split has distance > D_{k−1}. Put g = g⁰_A × g⁰_B there. If A|B and A′|B′ are two such splits, any two of the four intersections are more than D_{k−1} apart. By induction both products equal the product over the nonempty intersections, so g is well defined. The centre-of-mass parts agree because |A||dc_A|² + |B||dc_B|² = k|dc|² + (|A||B|/k)|d(c_A−c_B)|². Let D_k = D_{k−1} + 1. The closure of W = {some split has distance > D_k} lies in W′. Choose a translation-invariant smooth cutoff equal to 1 on W and supported in W′, and interpolate with any metric of the stated form. A convex combination of metrics is a metric. ∎

### A2. Its Euler integral, from a closed manifold

*Claim.* e(g⁰_k) has compact support on M_k and ∫_{M_k} e(g⁰_k) = σ(k).

*Proof.* Call a configuration D_k-connected if it has no split at distance > D_k. Off that set the centred metric has a flat factor ℝ⁴ from the relative centre, so the Pfaffian of its curvature vanishes. The centred D_k-connected configurations have bounded support. The Hilbert–Chow map is proper, so they form a compact set.

Take a flat complex torus T of dimension two with injectivity radius much larger than k·D_k. The D_k-components of a configuration on T each lift to ℂ², uniquely up to one translation. Give Hilbᵏ(T) the product of the metrics g⁰ of its components. This is smooth: nearby configurations can only refine the components, and a component of size j ≤ k that splits at distance > D_k ≥ D_j already carries the product metric.

Let K be the fibre over 0 of the sum map Hilbᵏ(T) → T, the generalised Kummer manifold. With m ≥ 2 components, K is locally ℂ^{2(m−1)} × ΠM_{k_i} with a product metric, because the sum condition is linear in the centres. So e = 0 there. With one component of centre c the condition is kc = 0. It has k⁴ solutions, and near each one K is isometric to the D_k-connected part of M_k. Chern–Gauss–Bonnet on the closed manifold K gives

    χ(K) = k⁴ ∫_{M_k} e(g⁰_k).

Finally χ(K) = k³σ₁(k). This is known, and it also follows quickly. Stratify K by partition type. A closed stratum on which points with weights ℓ₁,…,ℓ_n are free to move is a union of tori, so its Euler number is zero unless n = 1. Möbius inversion over coincidences gives χ(K) = k⁴[q^k] log Π(1−qⁿ)^{−1} = k⁴ σ₁(k)/k. ∎

### A3. The comparison with Nakajima's metric

*Input.* Carron ([0811.3870](https://arxiv.org/abs/0811.3870), §4.1(i)) proves the following for Nakajima's metric. Let the points form clusters given by a partition p, with all distances between clusters at least cρ and all cluster diameters at most ερ, where ρ is the size of the whole configuration. Then, in the holomorphic identification that sends a tuple of subschemes to its union,

    g = flat + Σ_A g_A + O(ρ^{−2}),                                               (1)

where g_A is Nakajima's metric on the centred Hilbert scheme of cluster A. (His error is O(σ^{−2}ρ^{−2}), with σ ≥ 1.) Carron prints a fixed separation constant, and with it the regions do not quite cover everything. For example, four collinear points at 0, 0.1, 1 and 1.001 lie in none of them when ε is small. His argument in §4.3 works for any separation cρ, with ε and the size of the excluded compact set depending on c. By pigeonhole, finitely many pairs (c,ε) cover everything outside a compact set, with at least two clusters each time. We use the estimate in that form.

*Derivatives.* The same bound holds for the first two covariant derivatives of the difference. Carron proves only order zero directly, so here is the argument. The metrics g and g_p = flat + Σg_A are Kähler for the same complex structure and Ricci-flat. They have the same holomorphic symplectic form, namely Σ dz_i ∧ dw_i on the dense set of distinct points, hence the same volume form. Both have bounded curvature with all derivatives, uniformly (see B5), so there are holomorphic quasi-coordinates on balls of a fixed radius in which g_p is uniformly equivalent to the flat metric and bounded with all derivatives. By (1) the same equivalence holds for g once ρ is large. On such a ball write ω_g − ω_{g_p} = i∂∂̄u with ‖u‖_{L²} ≤ Cρ^{−2}. Equality of volume forms reads

    0 = det(g_p + ∂∂̄u) − det(g_p) = Σ a^{ij̄} ∂_i∂_{j̄}u,   a = ∫₀¹ cof(g_p + t∂∂̄u) dt.

This is linear and uniformly elliptic in u. The interior Evans–Krylov estimate for the complex Monge–Ampère equation, followed by Schauder estimates, bounds g and then a in every C^l on a smaller ball. Interior Schauder estimates for the linear equation give ‖u‖_{C⁴} ≤ C‖u‖_{L²} ≤ C′ρ^{−2}. ∎

*Iteration.* Apply (1) to the whole configuration, then to each cluster, and so on until every block has bounded diameter. This gives a tree. A node v has q_v ≥ 2 children, which are clusters at mutual distances comparable to a scale s_v, and scales do not increase down the tree. Let V_v be the space of relative positions of the children's centres, of real dimension 4(q_v−1). The dimensions of the V_v, plus those of the blocks at the leaves (the core), add up to 4(k−1). There are finitely many tree shapes. The error at a node of scale s is O(s^{−2}) with two derivatives, and it acts only inside that node. So for a parallel unit field e_a in V_v, the row a of g − (flat ⊕ …) is O(s_v^{−2}), since only v and its ancestors contribute.

*Transgression.* Take the tree threshold larger than D_k/c. The metric g⁰ then has the same flat directions exactly at every node. Put h = (g⁰)^{−1}g. Then h, h^{−1} and two derivatives of h are bounded. Off the core, h is the identity on each V_v up to rows of size O(s_v^{−2}). Let u = h^{1/2}, so that ∇̃ = u∇^g u^{−1} is a g⁰-metric connection with Pf(F_∇̃) = Pf(F_{∇^g}). Let A = ∇̃ − ∇⁰ and let F_t be the curvature of ∇⁰ + tA. In a g⁰-orthonormal frame adapted to the tree, row a of A and of F_t is O(s_v^{−2}) for a in V_v. (The connection also contains derivatives ∇_a h_{bc} with b and c in the core. These are O(s_v^{−2}) too, since the model metrics are invariant along e_a, and only the errors from v and its ancestors depend on that direction.) By antisymmetry an entry (a,b) is at most C·min(s_a^{−2}, s_b^{−2}) ≤ C s_a^{−1}s_b^{−1}, with s = 1 for core directions. Then e(g) − e(g⁰) = dT with

    T = const · ∫₀¹ Pf(A, F_t, …, F_t) dt.

Every one of the 4(k−1) frame indices appears exactly once in each term of the Pfaffian, so |T| ≤ C Π_v s_v^{−4(q_v−1)}. The set where each s_v lies in a given dyadic interval has volume at most C Π_v s_v^{4(q_v−1)}. Let φ_R be a cutoff in the size of the whole configuration, with |dφ_R| ≤ C/R supported where the root scale is comparable to R. There are at most C(log R)^{k−2} dyadic choices for the other scales, so

    |∫ φ_R (e(g) − e(g⁰))| = |∫ dφ_R ∧ T| ≤ C R^{−1}(log R)^{k−2} → 0.

### A4. Absolute integrability

Section B5 shows |R_{abcd}| ≤ C(s_a s_b s_c s_d)^{−1}. Each frame index appears twice in the Euler density, once as a form index and once as a bundle index, so |e(g)| ≤ C Π_v s_v^{−8(q_v−1)} against volume Π_v s_v^{4(q_v−1)}. The dyadic sums converge. With A2 and A3 this proves Theorem A. ∎

(The bounds in A3 alone would leave a logarithmic divergence, so B5 is needed here.)

## 3. Theorem B: convergence

From here on C is always the coupling. The letters c and c′ are positive constants, which may change from line to line. They depend only on k and, from B4 on, also on |ζ|, but never on C. P is a polynomial in rescaled variables. B1 is written at C = 1, and the rescaling in B2 covers every other C.

### B0. Zeros of V₀

*V₀ = 0 if and only if w = 0 and all the matrices commute.* Write w = (I, J†), and rotate so that the complex equation is [B₁,B₂] + IJ = 0. Let S be the span of all words in B₁, B₂ applied to the image of I. Since IJ has rank at most one, J vanishes on S (Nakajima's argument, which does not use stability). S is invariant. The trace of the real equation over S then says that the squared norm of the off-diagonal part of B plus |I|² is zero, so I = 0. The full trace of the real equation gives −|J|² = 0. With w = 0, Σ_c|F^c|² equals Σ_{μ<ν}|[X_μ,X_ν]|² up to a constant, so the X_μ commute. The other terms of V₀ give the rest. ∎

The relative sign of F and W matters here. With the opposite sign V₀ has zeros with w ≠ 0.

### B1a. One scale

**Lemma.** There are constants such that if |(X,χ,w)| = R and V₀ ≤ ηR⁴, the following holds. The k eigenvalue positions in ℝ¹⁰ form clusters of diameter ≤ τR at mutual distance ≥ cR. Each cluster is *near* (|χ| ≤ τR) or *far* (|χ| ≥ cR). There are p near and q far clusters, with (p,q) ≠ (1,0). After a gauge choice, with Y the off-diagonal blocks between clusters,

    V₀ ≥ c[ Σ_A V₀^{(A)} + R²|Y′|² + R²|w_far|² ],   Y′ = Y + S(w_A w_B†),            (2)

where S(w_A w_B†) is linear in w_A w_B† with norm O(1/R), and is present only between near clusters. Moreover, for every k,

    V₀ ≥ c_k |w|⁴.                                                                (3)

*Order of constants.* Assume (3) for all k′ < k. The ratios |x_i − x_j|/R and |χ_i|/R form a finite list. By pigeonhole there is a gap in this list, which fixes c and τ with τ ≪ c ≪ 1, chosen after the c_{k′}. Then choose δ ≪ τ, and last η, by compactness and B0, so that (X,χ,w)/R is within δ of a commuting tuple with w = 0. As X_μ is traceless, a single near cluster would have size o(R), which excludes (1,0).

*Gauge slice.* Between clusters A and B impose x_AB · Y_AB = 0, where x_AB is the difference of centres in ℝ¹⁰. The derivative of the gauge orbit in this direction is |x_AB|² + O(τR²), so the slice is transverse. Its Jacobian is at most c′R² per off-diagonal pair of indices. The integrand is taken in absolute value, so finite multiplicity does no harm.

*The quadratic form.* The part of V₀ linear in Y, squared, comes from T_x Y = (χ_x∧χ_Y, χ_x a_Y − a_x χ_Y, (a_x∧a_Y)⁻). If χ_x ≠ 0, then T_xY = 0 forces Y ∝ x, and the slice gives Y = 0. If χ_x = 0, then χ_Y = 0 and the quaternion a_x ā_Y has zero real part (slice) and zero imaginary part, so Y = 0. Thus |T_xY|² ≥ c|x|²|Y|².

*Errors.* Between near clusters the moment map has the extra source w_A w_B†. The shift S(w_A w_B†), an imaginary quaternion multiple of x/|x|² applied to it, absorbs that source and preserves the slice. The remaining errors are at most τR|Y′|, δR|Y′|, δR|w_far|, and terms whose square is at most (τ² + δ²)|w_near|⁴. The first three are absorbed by the last two terms of (2). The last is absorbed by Σ_A V₀^{(A)} ≥ Σ c_{k_A}|w_A|⁴ over near blocks, which uses (3) only for k_A < k. This proves (2).

*Proof of (3).* For k = 1, V₀ is at least a positive multiple of |w|⁴. For k > 1, if V₀ > ηR⁴ then (3) holds since |w| ≤ R. Otherwise use (2) and (3) for smaller blocks for w_near, and R²|w_far|² ≥ |w_far|⁴ for the rest. ∎

A far block has χ of size R, so its own problem is a pure ten-dimensional su(k_B) problem, treated the same way without w. Also V_ζ ≥ ½V₀ − k|ζ|² for real ζ. For complex ζ the same bound holds for Re V_ζ with ζ replaced by its norm and different constants.

### B1b. The tree

Iterate on each cluster until every block has size r ≤ R₀ or V₀ > ηr⁴. Call those blocks leaves. The depth and the number of tree shapes are finite, so constants stay uniform. Node v has scale s_v ≥ R₀, and scales do not increase down the tree. A near child keeps its χ-centre, which is integrated further down. A far child does not. Then

    V₀ ≥ c[ Σ_leaves r⁴ + Σ_v s_v²(|Y′_v|² + |w_far,v|²) ] − c′.

So under e^{−cV₀} each off-block boson at v is P/s_v, and each far w at v is P/s_v, with Gaussian weight in the rescaled variables.

### B1c. The Pfaffian

Give each odd component a weight:

| Component | Weight |
|---|---|
| off-block θ or λ at node v; μ, μ̄ on a far cluster at v | s_v^{1/2} |
| θ: relative block trace between children of v | s_v^{−3/2} |
| λ: block trace of a far child of v; inside a far block, relative block traces between children of v | s_v^{−3/2} |
| everything inside a leaf, including λ-traces and μ, μ̄ of near clusters | 1 |

The λ-trace of a near child is not a zero mode at v. It is passed down and ends in a leaf with weight 1.

*Claim: every entry of the fermion matrix is at most P × (product of its two weights).*
- *Off-block with off-block.* The third index pair is separated at the higher of the two nodes, or the entry is a difference of positions at a common node. The entries are at most P/s_u ≤ P or c′s_v respectively.
- *Trace with trace.* Tr T[X,T′] = Tr X[T′,T] = 0 exactly, for any X, since block traces commute.
- *Trace T at v with an off-block mode at u.* T commutes with everything inside v's children, so only u = v or u above v can couple. The entry is at most P/s_u ≤ P s_u^{1/2}s_v^{−3/2}, because s_v ≤ s_u.
- *Far λ-trace at u with μ on a far cluster at v.* Here u is v or below it. The entry is w_far ≤ P/s_v ≤ P s_u^{−3/2}s_v^{1/2}.
- *Leaf with anything.* A leaf entry is P. A leaf mode with an off-block mode at v is at most P/s_v.
- *μ̄_i with μ_j, at least one index far.* χ_{ij} is at most c′s_v inside a common far cluster at v, and P/s_v otherwise.
- *Leaf λ or off-block λ with μ.* The entry is w_near, which is polynomial in leaf variables, or w_far = P/s_v.

Hence |Pf| ≤ P × Π(weights), term by term in its expansion.

*Counting.* Per pair of indices split at v: gauge orbit s², 18 transverse bosons s^{−18}, 32 odd modes s^{16}. Total s⁰. Per far fundamental index: s^{−4} from w and s⁴ from μ, μ̄. Total s⁰. The centres then give:

| Node | Volume | Zero modes | Total exponent |
|---|---|---|---|
| p near and q far children | 4(p+q−1) + 6q | −12(p+q−1) − 12q | −8(p+q−1) − 6q ≤ −6 |
| q children inside a far block | 10(q−1) | −24(q−1) | −14(q−1) |

All exponents are negative, so the dyadic sums converge.

**Result.** Z_k(ζ) converges absolutely for all ζ in ℂ³, uniformly on compact sets, with any polynomial insertion in w. So Z_k is entire in ζ. No sign of a *fermion* coupling was used. The sign inside the moment map was used, through B0. Deleting m odd rows costs at most s^{3m/2} at a node.

### B2. Independence of ζ and of C

Under H1, ∂_{ζ^c}S = −C·Q(Tr χ_c), up to normalisation, where χ_c are the three odd auxiliary partners of the moment map, and QS = 0. The vector field Q has zero divergence. So ∂_ζ e^{−S} is a total bosonic divergence plus total Berezin derivatives of the top form. The Berezin derivatives integrate to zero pointwise. What remains is ∂_i J_i, where J_i is a combination of Pfaffian minors with two rows deleted, times e^{−CV}. These minors are polynomials, so singular fermion matrices cause no difficulty.

By B1c two deleted rows cost at most s³ at any node, so J decays with exponent at most −6 + 3 = −3 at every node and is in L¹. For a smooth cutoff at size L, the error is at most (c′/L)‖J‖₁ → 0. Hence ∂_ζZ_k = 0 for all ζ, including 0.

Rescaling (X,χ,w) by C^{−1/4} and the odd variables by C^{−3/8} gives Z_k(C,ζ) = C^p Z_k(1, C^{1/2}ζ) for an explicit p, so the C-dependence is a pure power.

*Moments.* Completing the square in B2 gives ⟨exp(η_c Tr W^c)⟩ = exp(4kCη²) in the variables of SWY (4.11). The four-point moment is 64k²C² times the three pairings, as in (4.20). For the real source printed in (4.18) the exponent is −2kCJ², not +2kCJ² as in (4.19). The fourth derivative is the same.

### B4. Reduction to the level set

Fix ζ ≠ 0 and use the variables of SWY (C.2)–(C.7), where the limit is C → ∞. Write μ for the moment map, l_z(h) for the infinitesimal gauge action on z = (X,w) and L = l_z*l_z. Let ε be small.

*Away from the level set.* The part of the integral with V_ζ > ε is at most C^{const}e^{−(C−1)ε} times a convergent integral, by B1. It tends to 0.

*Near it, L ≥ c and there is no far cluster.* Suppose not, and take a sequence with V_ζ → 0. If it is bounded, its limit has a nontrivial stabiliser with projector P₀, and P₀w = 0. Then tr P₀μ = 0, so |tr P₀(μ−ζ)| = |ζ| rk P₀ ≠ 0, a contradiction. If it is unbounded, a unit h with |l_z h| → 0 has off-block part O(1/s), so some block also has a nearly null vector. Then (2) reduces the question to smaller blocks, with off-block contributions O(s^{−2}) to the block moment maps. A far block B has tr_Bμ → 0, which gives the same contradiction. So V_ζ ≤ ε implies L ≥ c.

*Tube.* Let N = μ^{−1}(ζ). On V_ζ ≤ ε the map dμ has a right inverse of bounded norm, since ⟨I_c l h, I_d l k⟩ = δ_{cd}⟨Lh,k⟩ + O(|μ−ζ|). So each point is z + v with z in N nearest to it and v = Σ_c I_c l_z(k_c) normal to N, with |v| ≤ c′√ε.
- *Size of μ.* μ is quadratic, so μ(z+v) − ζ = (L k_c)_c + q(v). Here |v|² = Σ⟨k_c,Lk_c⟩ ≤ c^{−1}|Lk|², so |q(v)| ≤ c′|v|² ≤ c′√ε|Lk|, and |μ−ζ| ≥ ½|Lk|.
- *Injectivity.* The normal projector P_z = dμ*(dμ dμ*)^{−1}dμ is uniformly Lipschitz in z, because l_z is linear in z and L ≥ c. For z′, z in N, μ(z′) = μ(z) gives |P_z(z′−z)| ≤ c′|z′−z|². If z₁+v₁ = z₂+v₂, project z₁−z₂ = v₂−v₁ with P = P_{z₁}. Since v₁ = Pv₁ and |(1−P)v₂| ≤ c′|z₁−z₂||v₂|, we get |(1−P)(z₁−z₂)| ≤ c′√ε|z₁−z₂|. With |P(z₁−z₂)| ≤ c′|z₁−z₂|² and |z₁−z₂| ≤ c′√ε, this forces z₁ = z₂.
- *Jacobian.* The same Lipschitz bound shows that the Jacobian of (z,v) ↦ z+v is 1 + O(√ε).

*Determinants.* Put N_c = √C·Lk_c for the normal directions and Ξ = √C·L^{1/2}χ. The powers of det L are −3/2 (normals), +1/2 (gauge orbit, which is free, so its volume is Vol U(k)), −3 (χ) and +4 (heavy odd modes). They add to zero. Since L_{z+v} ≥ (1−c′√ε)²L_z, the action is at least c(|N|²+|Ξ|²) uniformly.

### B5. Curvature decay and the dominated limit

*L is coercive.* On N, and near it, ⟨h,Lh⟩ ≥ c(Σ_v s_v²|h_v|² + |h_leaf|²), where h_v is the off-block part at node v. Work down the tree. At a node, |[x_AB,h_AB]|² = |x_AB|²|h_AB|². The cross terms with inner parts of the clusters, and with off-block entries of X of size O(1/s_v), are at most (small)·s_v²|h_v|² + c′s_v^{−2}|h|². They are absorbed once s_v ≥ R₀. Diagonal blocks satisfy μ_A = ζ + O(s_v^{−2}), so the statement for smaller blocks applies to them by stability. For a block of bounded size it is the bound L ≥ c above. ∎

*Horizontal vectors.* Let T_a be a unit translation in V_v, trivial on w. Then l*T_a is off-block of size O(1/s_v), so L^{−1/2}l*T_a = O(s_v^{−2}), and the horizontal projection is e_a = T_a + O(s_v^{−2}). The projections off the three spaces I_c l are bounded in the same way. For any unit vector y tangent to N and horizontal, its off-block part at scale s is O(1/s). The reason is that the three linearised moment maps and the gauge condition are four equations on the off-block part whose symbol is x_AB, of size s, with inhomogeneous terms O(1), which come from δw·w† and from inner parts times off-blocks.

*Curvature.* Let 𝒞(x,y) in g ⊗ (ℝ⊕Im ℍ) have components ⟨h, …⟩ given by the second derivative of (gauge condition, μ) in the directions x, y. For e_a in V_v, commutators with T_a kill everything inside the children of v. So 𝒞(e_a,e_b) is O(1/s_u) in the off-blocks at each node u at or above v, and O(s_v^{−2}) elsewhere. With the coercivity of L, |L^{−1/2}𝒞(e_a,e_b)| ≤ c′s_a^{−2} for every unit horizontal e_b. By symmetry it is at most c′(s_a s_b)^{−1}. The Gauss and O'Neill formulas write R_{abcd} as a sum of three pairings ⟨𝒞,L^{−1}𝒞⟩. So |R_{abcd}| ≤ c′(s_a s_b s_c s_d)^{−1}. Differentiating the same formulas shows that all covariant derivatives of R are bounded. This is what A3 used.

*Domination.* Scale zero modes by C^{−1/4} and heavy odd modes by C^{−1/2}L^{−1/4}. The fermion matrix then has zero–zero entries ≤ P/(s_a s_b), zero–heavy entries ≤ PC^{−1/4}/s_a, and heavy–heavy entries constant + PC^{−1/2}. Here P is a polynomial in |N| and |Ξ|, and s_a is 1 for core directions. *The zero–heavy bound:* for k = L^{−1}N, the off-block equation at a node u reads (at least c s_u²)·k_u = N_u + O(|k|), so |k_u| ≤ c′s_u^{−2}|N| and the off-block part of I_c l_z(k) is O(1/s_u). With the factor L^{−1/4} on the heavy mode the entry is O(s_u^{−3/2}), which is better than needed. The part of e_a beyond T_a adds O(s_a^{−2}). Zero modes also couple to the heavy θ and μ modes through χ = C^{−1/2}L^{−1/2}Ξ. By coercivity the off-block part of L^{−1/2}Ξ at u is at most c′|Ξ|/s_u, and the heavy vectors l_zL^{−3/4} and I_c l_zL^{−3/4} are bounded, so this entry is at most PC^{−1/4}/s_a. Each zero mode occurs once in each term of the Pfaffian, and there are 8 odd zero modes for every 4 bosonic directions. So the normalised integrand is at most P e^{−c(|N|²+|Ξ|²)} Π_v s_v^{−8(q_v−1)}. This is uniform in C ≥ 1 and integrable on N/U(k), whose volume in the dyadic regions is at most c′Π_v s_v^{4(q_v−1)}. Dominated convergence applies, and only the zero–zero block survives in the limit.

### B6. The local density is the Euler form

The tangent space of N/U(k) is S⊗E, with E symplectic of complex dimension 2(k−1). Let K_h(x,y) = ω(x,hy), which is symmetric on E. Integrating out χ gives

    exp(4C S_{ijkl} ψ¹_iψ²_jψ³_kψ⁴_l),   S = the sum of the three pairings of K L^{−1}K, in Sym⁴E.

The Riemann tensor of a hyperkähler metric is ε⊗ε times an element of Sym⁴E. By the Gauss and O'Neill formulas it is a universal multiple of S. Rename (ψ¹,ψ²) as the odd variables that represent the Pfaffian, and (ψ³,ψ⁴) as dx. The two Berezin integrands are then the same polynomial in S. So the fibre integral is a universal constant to the power k−1, times the Euler density. The power is k−1 because both sides are multiplicative on direct sums, whose factors are commuting blocks of eight odd variables. To find the constant, take a unit x and write q = ⟨x,hx⟩ and p = ω(x,hx), with products paired by L^{−1}. The Gauss and O'Neill formulas give sec(x,ix) = 4q² − 2|p|². So R = ±2 ε⊗ε⊗S and e = (2π)^{−2(k−1)} ∫ exp(±2S η¹η²ξ¹ξ²). The ratio of the two integrals is (4C·2π/2)^{2(k−1)}, so

    fibre integral = C^{2(k−1)} (16π²)^{k−1} e(g).

The heavy block has determinant det L > 0 for each internal index in a symplectic frame. Odd blocks of even size commute, and the frames are related by compact symplectic matrices of determinant one. So the phase is constant on N and the sign is +, in the ordering in which each ADHM generator contributes its eight odd modes together. SWY do not state their ordering for k > 1. We take this one, which also makes their own p(k) positive. *Numerical check:* the identity holds pointwise to 9 digits or better at random points for k = 2, 3 and 4 with three separate codes.

*Assembling.* The Gaussians give (π/C)^{9k²/2}(2C)^{8k²}. The zero modes give C^{2k−2}(16π²)^{k−1}. The orbit gives Vol U(k) = 2π√k·Vol(SU(k)/Z_k). The change of variables (C.4) gives 2^{−5k²+8k}C^{−2k²−2k+2}. The fundamentals give β^k with β = 2² · 2^{−8} = 2^{−6}: 2² from footnote 5's d⁴w, and 2^{−8} from rescaling μ, μ̄ so that adjoint and fundamental constraints share one normalisation. Adding exponents:

- of 2: 8k² + 4(k−1) − 6k + 1 − 5k² + 8k = 3k² + 6k − 3;
- of π: 9k²/2 + 2(k−1) + 1 = 9k²/2 + 2k − 1;
- of C: −9k²/2 + 8k² + 2k − 2 − 2k² − 2k + 2 = 3k²/2.

So Z_k = 2^{3k²+6k−3}π^{9k²/2+2k−1}C^{3k²/2}√k Vol(SU(k)/Z_k) ∫_{M_k}e(g). For k = 1 it is 2⁶π^{11/2}C^{3/2}, which agrees with direct integration. With Theorem A this proves Theorem B. ∎

## 4. From the integral to the amplitude

This part is bookkeeping, conditional on SWY's vertices and measures. With generators normalised by Tr T_aT_b = δ_ab the identity generator is 1/√k. The four translations give k², the eight odd partners k^{−4} and the group volume k^{−1/2}. The product is k^{−5/2}, where SWY (4.14) print k^{−7/2}. The four-photon moment gives k² relative to k = 1, and Z_k supplies √k. The powers cancel, so after removing e^{2πikτ} the ratio of leading coefficients is c_k/c₁ = σ(k). It also needs the phase of the time contour to treat all k² modes alike.

## 5. Why the regulated answer differs

SWY deform by ε₁, ε₂ and a mass m, and get p(k), the Euler number of Hilb₀ᵏ(ℂ²). For k ≥ 2 the bulk integral is smaller by a boundary term, p(k) − σ(k). At k = 2 the regulated residue is 2 + m(m−ε)/(2ε₁ε₂) with ε = ε₁+ε₂. At fixed nonzero ε₁, ε₂ it tends to 2 as m → 0. Along other paths it tends to other values. So removing the regulator does not commute with the integral, and the undeformed value 3/2 has to be found directly.

## 6. What the proof relies on

- The [native A3/A4 supplement](native/A3-A4-CHARTS.md) directly expands the variable-separation Carron construction and exact tree bounds. The derivative upgrade uses standard local elliptic theory, not a new theorem about regularity.
- H1, for the action.
- Written arguments read by AI only. The constant in B6 was also checked numerically at k = 2, 3 and 4.
