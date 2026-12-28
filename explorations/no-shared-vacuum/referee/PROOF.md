# On a random web of points, a relativistic field has no finite vacuum of its own

**27 December 2026. Written by the referee, who was told the claim and the draft argument. No fresh reader has checked this version, and no specialist has seen it.** It replaces [the draft](../DRAFT-PROOF.md). It proves more, and it repairs the places where the draft was thin.

## What's proved

ω is a Poisson sprinkling of density ρ in flat D-dimensional spacetime. "Boosts" and "Lorentz" mean the connected group, so no reflections are needed.

A **covariant kernel** gives, for each web ω, a complex number W_ω(x,y) for each pair of points of ω, including x = y. It is positive: Σ c̄(x)c(y)W(x,y) ≥ 0 for finite sums. It is jointly measurable. And W_{gω}(gx,gy) = W_ω(x,y) for every Poincaré transformation g. Finite means that every W(x,x) is a finite number.

**Theorem 1 (rigidity). PROVED.** Let D ≥ 3 and let W be a finite covariant kernel. Then there are constants w ≥ c ≥ 0 such that, for almost every web, W(x,x) = w for all points and **W(x,y) = c for all pairs x ≠ y**, whether timelike or spacelike.

**Corollary 2. PROVED.** Let D ≥ 3. If [φ_x, φ_y] = iΔ(x,y) and a covariant state has finite W(x,x), then Δ = 0 for every pair, almost surely. So any covariant rule that does anything at all has no finite covariant vacuum.

This needs none of these: a mean g that isn't zero, Δ = 0 at spacelike separation, a quasi-free state, a zero mean, or a commutator that's a plain number. For interacting fields, read "Δ" as the expectation value of the commutator.

**Corollary 3 (covariance in law is enough). PROVED.** The same holds if W uses extra randomness, as long as the joint law of (ω, W) is Poincaré invariant. No condition on the average of W(x,x) is needed.

**Corollary 4 (heavy tails don't help). PROVED.** Let D ≥ 3 and let Δ be a covariant rule that isn't almost surely zero. No covariant state on the Weyl algebra of Δ gives φ_x as an operator at all. For all but countably many real s, ⟨exp(isφ_x)⟩ = 0. So it isn't just that the mean square is infinite: φ_x has no probability distribution.

**Theorem 5 (elementary, D ≥ 2). PROVED.** Suppose Δ(x,y) = κ ≠ 0 whenever x is linked to a later y, and Δ = 0 for spacelike pairs. Then for almost every web, **every** state has sup_x W(x,x) = ∞, covariant or not. If W(x,x) is the same at all points, it's infinite.

**Two dimensions, rules with Δ = 0 on links: OPEN.** Neither proof covers them.

## Tools

**Mecke's formula.** E Σ h(y_1..y_k; ω) = ρ^k ∫ E h(y_1..y_k; ω ∪ {y_1..y_k}) dy, summed over distinct points of ω. So an invariant property that holds almost surely for all pairs in ω still holds for all pairs when a point is added at 0. (If N is the invariant exceptional set, then 0 = E #{x in a box : ω ∈ N} = ρ ∫ P(ω ∪ {x} ∈ N) dx, and the integrand is constant.)

**Mixing.** Take K a ball about 0 and B_d a boost by rapidity d. Then |K ∩ B_d K| ≤ C_K e^{-d}, because one null coordinate is squeezed by e^{-d}. The Poisson process is independent on disjoint sets, so a one-parameter group of boosts acts on it by a mixing, hence ergodic, action. In D ≥ 3 the same is true of the boosts that fix a given spacelike line.

Below, vectors v_x satisfy ⟨v_x, v_y⟩ = W(x,y), linear in the second slot (the GNS or Kolmogorov construction, web by web). By positivity |W(x,y)|² ≤ W(x,x)W(y,y).

## Proof of Theorem 1

**Step 1: W(x,x) is a constant.** The function ω → W_{ω∪{0}}(0,0) is invariant under boosts, so it's almost surely a constant, w. By Mecke this holds at every point of ω. So |W(x,y)| ≤ w throughout.

**Step 2: spacelike values are fixed numbers.** Let y, y' be spacelike at distance L. The transformations fixing both contain a one-parameter group of boosts, since D - 1 ≥ 2 space dimensions leave one free. The function ω → W_{ω∪{y,y'}}(y,y') is invariant under it, so it's almost surely constant. The connected Poincaré group carries any ordered spacelike pair at distance L to any other, including the pair swapped (turn by π). So the constant is a function F(L). Swapping and W(y',y) = conj W(y,y') make F real. By Mecke this holds for almost all pairs at once, also with a point added at 0. F is measurable, |F| ≤ w, and nothing else is known about it.

**Step 3: two families of averages.** Put a point at 0. Let T and S be bounded sets of positive length in (0,∞), staying away from 0. Write

- y = τ(cosh r, n sinh r), with τ uniform on T: the future shell. Call the law α_M
- z = σ(sinh r, n cosh r), with σ uniform on S: points spacelike to 0. Call the law β_M

with r uniform on [M, 2M] and n uniform on the sphere S^{D-2}. Both laws have bounded densities, at most C e^{-(D-2)M}/M. (Starting r at 0 would not do: the density blows up there and the diagonal terms below are infinite.)

**Lemma A.** *Draw two independent points, both from α_M, or both from β_M, or one from each. The chance that they aren't spacelike tends to 0. For any measurable F with |F| ≤ w, the mean of F(L) over spacelike pairs is the same in the three cases, up to w·C/M.*

*Proof.* Put q = 1 - cos(angle between n and n'), s = r + r', d = r - r'. Exactly,

    both α:  L² = -τ² - τ'² + ττ'[(2-q) cosh d + q cosh s]
    both β:  L² =  σ² + σ'² + σσ'[q cosh s - (2-q) cosh d]
    mixed:   L² = -τ² + σ²  + τσ [q sinh s - (2-q) sinh d]

with d = r_α - r_β in the last. Here s ≥ 2M and |d| ≤ M. So when q ≥ e^{-M/2}, in every case L² = ½ k q e^s (1 + ε), where k is the product of the two proper lengths, and ε and its derivative in r are at most C e^{-M/2}. The chance that q < e^{-M/2} tends to 0 exponentially. So

    2 log L = r + r' + log q + log(k/2) + η,   |η| and |∂η/∂r| ≤ C e^{-M/2}.

Fix everything but r. The right side is a function of r with slope 1 + O(e^{-M/2}). With r uniform on an interval of length M, its law is within total variation C/M of the law of r + r' + log q, because log(k/2) is bounded and only shifts the interval by a bounded amount. That comparison law is the same in all three cases. ∎

Total variation is what's needed here. It makes the lemma true for every bounded F, however wild.

**Step 4: values from 0 to its future don't fluctuate.** For y in the future of 0 at proper time τ, let G(τ) = E W_{ω∪{0,y}}(0,y), and let R(0,y) = W(0,y) - G(τ). R is covariant, has mean 0 and |R| ≤ 2w.

**Lemma B.** *Let c(y,y') = E[R(0,y) conj R(0,y')], for the web ω ∪ {0,y,y'}. If y, y' are independent with law α_M, the average of |c(y,y')| tends to 0.*

*Proof.* Let e = (1,0,…,0). Choose Lorentz maps Λ_y, depending measurably on y, with Λ_y(τe) = y. Put f_τ(ω) = R_{ω∪{0,τe}}(0,τe). By covariance

    c(y,y') = E[ f_τ(Λ_y^{-1}(ω ∪ {y'})) · conj f_τ'(Λ_y'^{-1}(ω ∪ {y})) ].

For a ball K about 0, let f^K_τ = E[f_τ | ω ∩ K]. It is bounded by 2w, has mean 0, depends only on ω ∩ K, and tends to f_τ in L² as K grows. Averaged over τ in T, the L² error δ_K tends to 0.

*Replace f by f^K.* By Mecke, the averaged error in the first factor is at most

    2w ∫α_M(y) ∫α_M(y') E|f_τ - f^K_τ|(Λ_y^{-1}(ω ∪ {y'})) = 2w ∫α_M(y) E[ |f_τ - f^K_τ|(Λ_y^{-1}ω) · N ],

where N = ρ^{-1} Σ_{y'∈ω} α_M(y'). E N² = 1 + ρ^{-1}∫α_M², which tends to 1. By Cauchy–Schwarz the error is at most 2w δ_K (1 + o(1)). The second factor is the same. This is where the extra point y' is shown to do no harm: averaged over so many places, nobody can tell it was added.

*Use locality.* Let d be the hyperbolic distance between the directions of y and y'. It tends to infinity in probability. Once d is large, y' is outside Λ_y K and y is outside Λ_y'K, so the extra points drop out. The two factors then depend on ω in Λ_y K and Λ_y'K. K is a ball, so these overlap in volume at most C_K e^{-d}. With probability at least 1 - ρC_K e^{-d} the overlap holds no points. So the mean of the product differs from the product of the means, which is 0, by at most C w² ρ C_K e^{-d}. Let M → ∞, then K grow. ∎

Now let A' = ρ^{-1} Σ_{y∈ω} α_M(y) conj R(0,y) v_y, a finite sum. By Mecke,

    E⟨v_0, A'⟩ = ∫ α_M E|R(0,y)|² = average over T of E|R|².

And E‖A'‖² is made of

- spacelike pairs: W(y,y') is the number F(L), so they give at most w × average of |c(y,y')| → 0
- other pairs: at most 4w³ × their probability → 0
- y = y': at most 4w³ ρ^{-1}∫α_M² → 0.

Since |E⟨v_0,A'⟩|² ≤ w E‖A'‖² → 0, the average over T of E|R|² is 0. T was arbitrary, so **W(x,y) = G(τ)** for almost all timelike pairs with y after x.

**Step 5: all the numbers are equal.** Let A = ρ^{-1}Σα_M(y)v_y and B = ρ^{-1}Σβ_M(z)v_z. By Mecke, E‖A - B‖² is (mean of F, both α) + (mean of F, both β) - 2(mean of F, mixed), plus non-spacelike and diagonal terms that tend to 0. By Lemma A it tends to 0. So

    |average of G over T - average of F over S|² = |E⟨v_0, A - B⟩|² ≤ w E‖A - B‖² → 0.

This holds for all T and S, so G and F equal one and the same constant c almost everywhere. F is real, so c is real, and hermiticity gives c for past pairs too. Finally E‖A‖² → c, so c ≥ 0, and |c| ≤ w. ∎

**Corollary 2** follows: iΔ(x,y) = W(x,y) - W(y,x) = c - c = 0.

*The short route.* If you assume the mean g(τ) of Δ isn't zero, steps 1 to 3 and step 5 are enough, with |E Δ(0,A-B)|² ≤ 4w E‖A - B‖². That is the draft's argument with B moved to the spacelike shell around the same point 0, so no second point 0' is needed. Note that g is finite, because |Δ| ≤ 2w.

## Corollary 3

Divide each v_x by its length (leave it 0 if W(x,x) = 0; then Δ(x,·) = 0 anyway). The new kernel W' is at most 1 and its joint law with ω is invariant. Let W̄ = E[W' | ω]. It is positive, finite, and covariant for each g almost surely, which is all the proof uses. Theorem 1 says W̄ is real. Its imaginary part is Δ(x,y)/2 times E[1/√(W(x,x)W(y,y)) | ω], over the event that both are non-zero. That factor is positive wherever Δ isn't zero. So Δ = 0. ∎

So a frame chosen "at random, with no favourites" isn't a way out either.

## Corollary 4

Write U_x = exp(isφ_x). The kernel K_s(x,y) = ⟨U_x* U_y⟩ is covariant and positive with K_s(x,x) = 1. It's always finite. Theorem 1 gives K_s = c_s ≥ 0 off the diagonal. The Weyl relation gives, for x ≠ y,

    ⟨exp(is(φ_y - φ_x))⟩ e^{is²Δ/2} = c_s,   ⟨exp(is(φ_x - φ_y))⟩ e^{is²Δ/2} = c_{-s}.

The two expectation values are conjugates, so c_{-s} = c_s e^{is²Δ(x,y)}. Both are real and not negative. If c_s ≠ 0, then s²Δ(x,y) is a multiple of 2π for every pair. As some Δ isn't zero, that leaves countably many s. For any other s, c_s = 0. So ⟨exp(is(φ_x - φ_y))⟩ = 0 as well.

Next, ⟨U_x⟩ is a covariant function of one point, so it's a constant m_s. With A = ρ^{-1}Σα_M(y)U_yΩ, |m_s|² = |E⟨Ω,A⟩|² ≤ E‖A‖² → c_s = 0. If φ_x were an operator, ⟨exp(isφ_x)⟩ would be continuous in s and equal to 1 at s = 0. It can't be. ∎

**This is sharp.** Covariant states do exist: the state with ⟨exp(iφ(f))⟩ = 0 for every f ≠ 0 works for any Δ. It's the "infinitely hot, infinitely spread" state, with no φ_x in it.

## Theorem 5

**Bound.** For any state and any finite set S of points, Σ_{x∈S} W(x,x) ≥ ½ tr|iΔ_S|, where Δ_S is the matrix of Δ on S. *Proof:* W and its transpose are both positive, so ±iΔ_S = ±(W - Wᵀ) ≤ W + Wᵀ. Take the trace against the positive and negative spectral projections of iΔ_S. ∎ The Sorkin–Johnston state gives equality, so it has the smallest possible average.

**A pattern with no bound.** In null coordinates (u,v) of a plane, for i, j = 1..n take x_i = (i, -i) and y_j = (j + ½, 10n - j). The x's are mutually spacelike, so are the y's, and x_i is before y_j exactly when i ≤ j. All these relations are strict, so they survive a small enough shake of the points, in all D dimensions. The intervals between them fill a bounded region. So with positive probability a sprinkling has exactly these points there and no others, and all the relations are links. By ergodicity under translations, almost every web holds a copy for every n.

On the copy, Δ is κ times the triangular matrix of ones. Its singular values are 1/(2 sin((2k-1)π/(4n+2))), k = 1..n, and these add up to at least (n/π) ln(2n+1). So

    average of W(x,x) over the 2n points ≥ |κ| ln(2n+1)/(2π).

This has no limit. ∎

It covers the relation rule in 2D and link rules in any D. It also covers sums over paths of links, since a link has only one path. It's an existence argument: such patterns are very rare for large n, so it says nothing useful about how fast W grows with the size of a region.

## Fields with spin, and fermions

- **Spinors, vectors and other non-scalar fields at points, D ≥ 3. PROVED.** Suppose φ_x carries a non-trivial irreducible finite-dimensional representation S, so W(x,x) is a positive matrix f(ω) with f(Λω) = S(Λ)f(ω)S(Λ)†. Then f = 0: the field vanishes. *Proof:* let u satisfy S(B_t)†u = e^{λt}u for a boost B_t, with λ ≠ 0. Then X = u†fu ≥ 0 has the same law as e^{2λt}X for all t, so X = 0 and fu = 0. These u, over all boosts, span an invariant subspace that isn't zero, so everything. ∎ No commutator is used, so it covers fermions as well.
- **Fermions with one component, D ≥ 3. PROVED.** {ψ_x, ψ_y†} is itself a covariant kernel. If it's finite, Theorem 1 makes it c for all x ≠ y. So no such rule can carry causal information.

## What this leaves open

1. **How fast must the average of W(x,x) grow with the region?** The bound ½tr|iΔ_S|/|S| is exact for each region, but we have no growth rate for a sprinkling.
2. **Can observables attached to pairs of points be regular in a covariant state?** A timelike pair is only fixed by rotations, so step 2 fails for them. The differences φ_x - φ_y are ruled out by Corollary 4. Larger combinations, and infinite sums that mimic smooth smearing, aren't.
3. **Two dimensions with Δ = 0 on links.** Boosts there form an amenable group. So if such a rule has any translation-covariant state with a finite average W(x,x), averaging it over boosts should give a covariant one (we haven't worked out the details). We found neither an example nor a proof.
