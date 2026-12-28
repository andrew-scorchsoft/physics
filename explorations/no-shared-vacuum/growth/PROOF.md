# How loud must the field be? Proofs

28 December 2026. Written and checked by the same agent. **[A fresh referee](../referee-5/REPORT.md) has since checked every theorem here, and they hold. It lists conditions to add, which aren't made here yet: Theorem 3 is for one fixed blob, not all sizes at once, and Theorem 5 needs four conditions stated.** No specialist has seen them. The order-T result for D = 4 (part of Theorem 1) was also proved separately by [another blind agent](../../points-glow/blind/REPORT.md), with the same method. Neither saw the other's. The numbers that test them are in [REPORT.md](REPORT.md).

## Setting

- The web is a Poisson sprinkling of density 1 in flat D-dimensional spacetime. All lengths are in units of the discreteness length ℓ.
- Δ(x,y) is real and antisymmetric. A = iΔ. A state has W ≥ 0 with W − Wᵀ = iΔ. On a finite set of points Σ W(x,x) ≥ ½ tr|A|, and the Sorkin–Johnston (SJ) state W = (|A| + A)/2 reaches it.
- **Link rule:** Δ(x,y) = κ if x is linked to a later y. In D = 4 the published strength is κ = 1/(2π√6) = 0.0650.
- **Slab** S_T: all of space, for times 0 < t < T. m(T) is the smallest possible average of W(x,x) in the slab: the limit of E tr|A| / 2E(number of points) as the spatial box grows. The limit exists, because cutting a matrix into diagonal blocks can't raise its trace norm. For the same reason, any state on the whole web has a spatial average of at least m(T) for every T, almost surely.
- v = 1/2, π/12, π/24 for D = 2, 3, 4: the volume between two points a proper time τ apart is vτ^D.
- S = ∫₀^∞ exp(−v s^{D/2}) ds = 2, 2.206, √6 for D = 2, 3, 4.

## Theorem 1. The rate for links (PROVED)

As T → ∞, up to a factor 1 + o(1),

| D | m(T) is at least | m(T) is at most |
| --- | --- | --- |
| 2 | 0.707 κ √(ln T) | κ √(ln T) |
| 3 | 0.930 κ √T | 1.317 κ √T |
| 4 | 0.348 κ T | 1.133 κ T |

With the published κ, in four dimensions: **0.0226 T ≤ m(T) ≤ 0.0736 T.**

For a cube of side L (or a diamond or any scaled-up convex body, which contains cubes of size proportional to L), cut it into slabs of thickness T = L/20. Points near the spatial edges cost at most a fixed fraction, below one half. So the least average there also grows at least like a constant times L in D = 4, √L in D = 3 and √(ln L) in D = 2.

### Step 1. Three moments

For the eigenvalues λ of A, λ² = |λ|^{2/3} · |λ|^{4/3}. Hölder, used for the sum and the average over webs together, gives

    E tr|A| ≥ (E tr A²)^{3/2} / (E tr A⁴)^{1/2}.

Cauchy–Schwarz gives E tr|A| ≤ (E number of points · E tr A²)^{1/2}.

### Step 2. The second moment

tr A² = 2κ² × (number of links). A later point at y = x + w is linked to x with probability exp(−V(w)). With w = (t, r n) and s = w² = t² − r², at fixed t we have d^Dw = ½ r^{D−3} ds dt dΩ. So the expected number of links from x to points up to a time t later is, to leading order,

    D = 2: S ln t = 2 ln t,    D = 3: πS t,    D = 4: πS t² = π√6 t².

Points earlier than x are the same. Average over x in the slab, per point:

- D = 2: E tr A² → 4κ² ln T
- D = 3: E tr A² → πS κ² T = 6.93 κ² T
- D = 4: E tr A² → (2π√6/3) κ² T² = 5.13 κ² T²

This gives the right-hand column.

### Step 3. The fourth moment

tr A⁴ is a sum over closed walks of four links, x → y → x' → y' → x. Its terms are at most κ⁴ in size.

**Walks that retrace** (x = x' or y = y'). There are at most 2 Σ_x deg(x)². The mean of deg(deg − 1) is an integral over pairs y, y' of the chance that both are links. That chance is exp(−volume of the union of the two intervals), which is at most exp(−(V+V')/2). It tends to exp(−V−V') when the two links are far apart in rapidity, because the intervals' overlap then shrinks to zero. Almost all pairs are far apart. So E deg² is (E deg)² (1 + o(1)).

**True loops.** All four points differ. The chance that all four pairs are links is exp(−volume of the union) ≤ exp(−(V₁+V₂+V₃+V₄)/4). Put k(w) = exp(−V(w)/4) for w timelike, 0 otherwise, and

    G(z) = ∫ dw k(w) k(w+z),   |w⁰|, |w⁰+z⁰| ≤ T.

The mean number of loops per point is at most ∫ G(z)² dz over |z⁰| ≤ T. Note G(z) = 0 unless |ζ| ≤ 2T, where z = (z⁰, ζ).

**Lemma.** *∫ G² dz is at most C ln T in D = 2, C T (ln T)³ in D = 3, and C T⁴ in D = 4.*

*Proof.* Let ρ = |ζ|, s = w², s' = (w+z)². Then s' − s = z² + 2(w⁰z⁰ − rρ cos θ), with θ the angle between the space part of w and ζ.

**D = 4.** At fixed t = w⁰, ds = −2r dr and ds' = −2rρ d(cos θ). With azimuth φ,

    d⁴w = dt r² dr d(cos θ) dφ = (1/4ρ) dt dφ ds ds'.        (1)

So G(z) ≤ (π/2ρ) · 2T · (∫₀^∞ e^{−vs²/4} ds)² = 24πT/ρ. Then ∫ G² dz ≤ 2T · 4π · 2T · (24πT)² = C T⁴.

**D = 3.** Now d³w = dt ds ds' / (4P) on each of two branches, with P = rρ|sin θ| and P² = (t²−s)ρ² − (tz⁰ + (z²+s−s')/2)². As a function of t this is a quadratic with leading coefficient ρ² − z⁰² = −z².

- *z spacelike, z² = −L².* P² = L²(t−t₀)² − P₀ with P₀ = sρ² + ρ²(z²+s−s')²/4L² ≥ sρ² ≥ sL², and t₀ = z⁰(z²+s−s')/2L². So ∫dt/P ≤ (C/L) ln₊(C(T+|t₀|)/√s). Integrating over s and s', G ≤ (C/L) ln T when L ≥ 1.
- *z timelike, z² = τ².* P² = P₁ − τ²(t−t₀)², so ∫dt/P ≤ π/τ and G ≤ C/τ.
- *|z²| < 1.* Integrate over θ first. As k(w+z) is a bounded function of s' that falls off fast and s' is linear in cos θ with slope 2rρ, ∫k dθ ≤ C(rρ)^{−1/2}. So G ≤ C(T/ρ)^{1/2}. For ρ < 1 use G ≤ CT.

Integrate, with dz = 2πρ dρ dz⁰ and |z²| = |ρ−|z⁰||(ρ+|z⁰|). The first two regions give at most C(ln T)² ∫dρ ln(2+ρ) ≤ C T (ln T)³. In the third, for ρ > 1 the range of z⁰ is at most C/ρ, so it gives C∫ρ dρ (1/ρ)(T/ρ) = C T ln T. The part with ρ < 1 has bounded volume but would give C T². There G(z) ≤ C(T/ρ)^{1/2} still holds, so it gives at most C∫ρ dρ (T/ρ) = CT.

**D = 2.** In null coordinates w = (a,b), z = (p,q), with s = ab and s' = (a+p)(b+q). The Jacobian of (s,s') is |aq − bp| = √(K² − 4z²s), with K = s' − s − z² and z² = pq. So G ≤ C ∫∫ ds ds' k k' / √(K² − 4z²s)₊.

- *|z²| ≥ 1.* Where |s'−s| and s are below |z²|/16, the root is at least |z²|/2. Elsewhere k k' is at most e^{−c|z²|}, and the inverse square root can be integrated, with at most a logarithm. So G ≤ C/|z²|.
- *|z²| < 1.* If z² < 0 the root is √(K² + 4|z²|s). If z² > 0 it's real only for |K| ≥ 2√(z²s). Either way, integrating over s' gives at most C(1 + ln₊(1/(|z²|s))), and G ≤ C(1 + ln(1/|z²|)).

So G ≤ Γ(|pq|), with Γ² ln₊ integrable on (0,∞). Then ∫ dp dq Γ(|pq|)² over |p|, |q| ≤ 3T is at most C ln T. ∎

**So in D = 2 and 3, true loops don't matter**, and E tr A⁴ ≤ 2(E deg²)(1+o(1)) κ⁴ per point. That is 32 (ln T)² κ⁴ in D = 2 and 2(6.93 T)² κ⁴ in D = 3. (In D = 3 the mean number of links is πS t₀ + πS(T−t₀), the same for all x.) Step 1 gives the left-hand column.

### Step 4. The constant in D = 4

Here loops count as much as retraced walks. Scale all positions by T. The bound G² ≤ (24πT/ρ)² is integrable, so dominated convergence applies. For a fixed scaled shape, the four links are far apart in rapidity almost surely, so overlaps vanish and k can be replaced by exp(−V). By (1) the number of common partners of x and x' is then

    g(z) = (π/2ρ) S² × (range of t) = 3π × (range of t)/ρ.

- **Retraced walks:** 2 × 6π² ∫₀¹(u² + (1−u)²)² du = 2 × 6π² × 7/15 = 55.3
- **Two points below, two above.** If x' is a time z⁰ after x, light from both can meet only after t = (ρ+z⁰)/2. With T − t_x = u, the range is u − (ρ+z⁰)/2, for z⁰ < ρ < 2u − z⁰. Such loops give 2 closed walks per ordered choice of (x,x') and (y,y'). Total: 2 · 2 · 9π² · 4π ∫₀¹du ∫₀^u dz⁰ ∫dρ (u − (ρ+z⁰)/2)² = 144π³ · (2/3) · (1/4) · (1/5) = 4.8π³ = 148.8
- **x below y and y', which are below z.** The range of t is ρ, so g = 3π. There are 4 closed walks for each x, z and ordered (y,y'). Total: 4 · 9π² ∫₀¹du ∫₀^u (4π/3)(z⁰)³ dz⁰ = 2.4π³ = 74.4

A loop x < y < y' < x' with x linked to x' can't exist, as y would lie between them. So E tr A⁴ ≤ 278.6 κ⁴T⁴ per point, up to 1 + o(1), and

    m(T) ≥ ½ (5.13)^{3/2} / √278.6 · κT = 0.348 κT.  ∎

## Theorem 2. Two dimensions, Δ = ±½ for every causal pair (PROVED)

*For N points in a causal diamond, let h(N) = Σ_{k=1}^{N} |cot((2k−1)π/2N)|, which is (2N/π)(ln N + O(1)). Then ¼h(N) ≤ E tr|A| ≤ ½h(N). So the least average of W(x,x) lies between (1/4π) ln N and (1/2π) ln N, up to a bounded amount.*

*Proof.* Number the points by u = t + x. Their order in v = t − x is a uniformly random permutation π. Then

    Δ(i,j) = ¼[sgn(j − i) + sgn(π_j − π_i)],

because the two signs agree for causal pairs and cancel for spacelike ones. So A = ¼(H + PHPᵀ), with H = i sgn(j−i) and P the permutation matrix. The eigenvalues of H are cot((2k−1)π/2N). The triangle inequality gives the upper bound. For the lower bound, average over π first. An antisymmetric matrix whose rows and columns are shuffled at random averages to 0. The trace norm is convex, so E tr|H + PHPᵀ| ≥ tr|H + E PHPᵀ| = tr|H|. ∎

## Theorem 3. In the SJ state the noise reaches smooth averages (PROVED, link rule)

Fix a smooth test function f with compact support in the middle of a region of size T. φ(f) = Σ_x f(x)φ_x. The SJ variance is Var = ½ f·|A|f. Write F₂ = ∫f² and d for the mean number of links to a point in the support, to leading order.

*As T → ∞ with f fixed, E Var ≤ ½κ√d F₂ (1 + o(1)). In D = 2 and 3, E Var ≥ (1/√2) · ½κ√d F₂ (1 + o(1)). In D = 4, E Var ≥ c_f T with c_f > 0.*

So the variance has no limit. It grows like √(ln T), √T and T in D = 2, 3 and 4. In D = 2 and 3 the noise is at least 71% of the ceiling on W(x,x) itself, whatever the shape of f, so it's white noise in effect.

*Proof.* The Hölder and Cauchy–Schwarz steps work for the spectral measure of f:

    (E f·A²f)^{3/2} / (E f·A⁴f)^{1/2} ≤ E f·|A|f ≤ (E Σf(x)² · E f·A²f)^{1/2}.

*Second moment.* The terms x = x' in f·A²f give κ² Σ f(x)² deg(x), with mean κ²dF₂. The terms x ≠ x' are bounded by κ²|f(x)f(x')| times the number of common partners. By the bounds on G this integrates to O_f(T) in D = 4, O_f((ln T)²) in D = 3 (near-null pairs give at most O_f(√T)) and O_f(1) in D = 2. All are small next to d.

*Fourth moment.* f·A⁴f is bounded by κ⁴ Σ |f(x)f(x')| × (walks of four links from x to x'). For x = x' step 3 above counts the walks: at most (2d² + o(d²)) in D = 2 and 3, and C T⁴ in D = 4. For x ≠ x', the matrix B⁴ of walk counts is positive, so the count is at most half the sum of the counts from x to itself and x' to itself. That is C T⁴ in D = 4. In D = 2 and 3 a sharper count is needed. Walks that retrace a step need x and x' to have a common partner, so there are O(d) times that number. The rest number at most ∫G(z)G(z'−z)dz ≤ ∫G². Both are o(d²) after integrating against f. ∎

## Proposition 4. Some other state keeps chosen smooth averages quiet (PROVED)

*Let E be a finite set of test functions supported in a fixed bounded region, and δ > 0. For every web there is a state, finite at every point, whose variances on the span of E are those of ½|iΔ_E| + δ, where Δ_E is the commutator matrix of the averages φ(f), f ∈ E.*

*Proof.* Take an orthonormal basis e_1..e_n of the span of E inside functions on the points of the region. Complete it to a basis g_1, g_2, … of all finitely supported functions. Let R be ½|iΔ_E| + δ on E and diag(r_1, r_2, …) on the g's, with no cross terms. Then R + iΔ/2 ≥ 0 if the r's are large enough. Indeed each cross term satisfies |c̄_i c_j Δ(e_i,g_j)| ≤ ε_j|c_i|² + |c_j|²Δ(e_i,g_j)²/4ε_j, and we may pick ε_j with a small enough sum. Terms between two g's are handled the same way, choosing r_1, r_2, … in turn. So W = R + iΔ/2 is a state, finite at every point. ∎

**The point.** Δ_E involves only the points in a fixed region. It doesn't know how big the universe is. So growth of W(x,x) forced by Theorem 1 doesn't force growth in any fixed, finite list of smooth averages. The noise can be put into grainy combinations instead. The price is that W(x,x) at single points gets larger still.

**What it doesn't say.** It covers a finite list. It doesn't say that one state keeps *all* smooth averages quiet everywhere at once. For that the floor is ½tr|PΔP| over the whole space of smooth functions, and we only have numbers for it.

## Theorem 5. In four dimensions, linear growth is the rule, and log growth needs links that never fade (PROVED)

Let Δ be any covariant rule that isn't zero and vanishes at spacelike pairs. Let q(τ) be the average of Δ(0,y)² when y is a proper time τ after 0, and let Q(T) = ∫₀^T q(τ) τ dτ.

*In D = 4, on regions of size T, for large T:*

    c T/√Q(T) ≤ m(T) ≤ C T √Q(T).

- *If Q(∞) is finite, m(T) grows exactly in step with T.* This covers links, the average of the link rule, any smeared version that falls off, and any rule with finite memory.
- *If q(τ) ≤ Cτ^{−2a} with 0 < a < 1, then m(T) ≥ c T^a.* With a = 1 it's at least c T/√(ln T).
- *So growth as slow as ln T needs a rule whose strength doesn't fall as any power of proper time.*

*The same proof gives m ≥ c √(T/Q(T)) in D = 3. In D = 2 it gives m ≥ c ln T/√Q₂(T), with Q₂(T) = ∫₀^T q(τ)(1 + ln(T/τ)) τ dτ.*

*Proof (D = 4).* Upper bound: the measure in step 2 gives E tr A² ≤ C T² Q(T) per point, then use Cauchy–Schwarz.

Lower bound. Choose a bounded window J of values of τ, staying away from 0, and a cap K, so that b(x,y) = Δ(x,y) · 1[τ ∈ J] · 1[|Δ| ≤ K] isn't almost surely zero. Let B = ib. Then:

- tr(AB) = tr B², as b is Δ or 0. Its mean is at least c₀T² per point.
- E tr B⁴ ≤ K⁴ × (closed walks of four steps with every τ in J). The indicator of J is at most a constant times k in step 3, so the lemma applies, and this is at most C T⁴ per point.

Let Π project onto the eigenvalues of B with |β| > Λ. The matrix B(1−Π)/Λ has norm at most 1, so

    tr|A| ≥ tr(AB(1−Π))/Λ ≥ [tr B² − |tr(ABΠ)|]/Λ,
    |tr(ABΠ)| ≤ (tr A²)^{1/2} (tr B²Π)^{1/2} ≤ (tr A²)^{1/2} (tr B⁴)^{1/2}/Λ.

After averaging, the last term is at most C T √Q(T) · T²/Λ per point. Take Λ = C' T √Q(T), with C' large enough that this is at most half of c₀T². Then E tr|A| ≥ c₀T²/2Λ per point, which is c T/√Q(T). ∎

In D = 3 and 2, E tr B² is of order T and ln T per point, E tr B⁴ is at most C T² and C (ln T)², and E tr A² is at most C T Q(T) and C Q₂(T). The same steps finish it.
