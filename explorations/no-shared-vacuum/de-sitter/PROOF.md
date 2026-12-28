# De Sitter space: no finite state with the full symmetry, but finite states with less

> **Checked by [a fresh referee](../referee-3/REPORT.md) on 28 December 2026.** All four theorems hold after small repairs, listed at the end of its report and not made here yet. A state has to be "jointly measurable". Theorem 4 needs density over 0.60 in D = 4, not 0.72. The state in Theorem 3(a) shows that a finite one exists, but it isn't a usable vacuum.

**27 December 2026. Written by the agent who was given the flat-space result. Nobody else has checked it, and no specialist has seen it.**

## Setting

- dS_D is the set X·X = 1 in flat (D+1)-dimensional space, D ≥ 2, radius 1. Write Z(x,y) = X·Y. The pair is timelike if Z > 1, and unrelated if Z < 1. The antipode of x is −x.
- G = SO₀(1,D). The stabiliser of a point o is H = SO₀(1,D−1), which contains boosts.
- ω is a Poisson web of density ρ. Points are ordered by the causal order. A *link* is a related pair with no point of ω between them.
- V(Z) is the volume of the interval between timelike points. It depends only on Z, and V(Z) = c_D ln Z + O(1) for large Z, with c_D = Ω_{D−2}/(D−1), where Ω_{D−2} is the area of the unit (D−2)-sphere. So c₂ = 2 and c₄ = 4π/3. (Put the end points at conformal times ∓a: V = 2Ω_{D−2}∫₀^a dt cos^{−D}t ∫₀^{a−t} sin^{D−2}, and Z = 1 + 2tan²a.) The chance that a pair is linked is e^{−ρV(Z)}.
- The rule Δ is real, antisymmetric, covariant and zero on unrelated pairs. A *state* is W ≥ 0 on the points of ω with W(x,y) − W(y,x) = iΔ(x,y).
- **Link rule:** Δ = ±κ on links, 0 otherwise. In D = 4 this is the conformally coupled massless field of arXiv 1812.10228.
- **Usual rules** (U): Δ(x,y) = κ ≠ 0 whenever y is after x and linked to it. This covers the link rule, ½C in D = 2, and every chain or path sum K(1+cK)⁻¹, because a linked pair has only one path. So it covers all masses in that paper.
- E° is the average over webs with a point added at o.

**Mixing.** Let B^r be boosts about o in the (0,1) plane, and X_± = X⁰ ± X¹, so X_± → e^{±r}X_±. If K is compact and |X_±| ≤ C on it, then z ∈ K ∩ B^rK means that B^{−r}z lies in K with |X_+| ≤ Ce^{−r}. The volume of that part of K tends to 0, so |K ∩ B^rK| → 0. Hence B, and so G, acts on ω by a mixing action. Any function of ω that B leaves alone is constant.

## Theorem 1. No finite de Sitter invariant state (PROVED)

*Let D ≥ 2 and let the rule satisfy (U). (a) On almost every web, every state has sup_x W(x,x) = ∞. (b) If W is a covariant function of the web, W(x,x) is the same number at every point, and it is infinite. (c) The same holds if W uses extra randomness, provided its mean W(x,x) is finite.*

**(a)** This is Theorem 5 of [the referee's proof](../referee/PROOF.md), moved to de Sitter space. Take a small piece of a totally geodesic dS₂ through o, with null coordinates (u,v) in which the order is "both increase". Put x_i = (εi, −εi) and y_j = (ε(j+½), ε(10n−j)), i, j ≤ n. (For smaller second gaps, scale v separately. Only the order matters.) The x's are mutually unrelated, so are the y's, and x_i is before y_j exactly when i ≤ j. These are strict inequalities, so they survive small shifts in all D dimensions. With positive probability the web has exactly these points in the region the intervals fill. By mixing, almost every web holds a copy for every n. All its relations are links.

On the copy, Δ is κ times the triangular matrix of ones, whose singular values are 1/(2 sin((2k−1)π/(4n+2))). For any state on a finite set S, Σ_S W(x,x) ≥ ½tr|iΔ_S|, since ±iΔ_S ≤ W + Wᵀ. So the average of W(x,x) over the copy is at least |κ| ln(2n+1)/(2π), which has no limit.

**(b)** ω → W_{ω∪{o}}(o,o) is invariant under B, so it is a constant w. By Mecke's formula this holds at every point. By (a), w = ∞.

**(c)** Replace W by its conditional mean given ω. It is positive, finite, covariant and has the same commutator. Use (b). ∎

**Remark.** In (b), |Δ(x,y)| ≤ 2w for all pairs. A chain sum with mass has no upper bound over all possible intervals, so it is excluded in one line.

## Theorem 2. Heavy tails do not help the link rule (PROVED)

*Let D ≥ 2. For the link rule, no joint law of (ω, W) is G-invariant with W(x,x) < ∞ almost surely.*

This is [the blind agent's Theorem 1](../blind/REPORT.md), step by step. H_ω, J, the unit vectors u_x and the bound |⟨u_x,Ju_y⟩| ≤ 1 are as there. A *section* is a bounded covariant choice v_x ∈ H_ω. It is the same as a bounded v_o fixed by H. Let 𝒫 project onto the vectors fixed by all B^r, in the space 𝓛 of square-integrable H_ω-valued functions.

**Step 1 (changed).** v_o must be fixed by all of H, not just by B. In D = 2, H = {B^r}. In D ≥ 3, H is simple and not compact, so by the Howe–Moore (Mautner) theorem every vector fixed by B is fixed by H. For K compact in the open future or open past of o, and s covariant with |s| ≤ 1, put (Tv)_o = 𝒫 Σ_{y∈ω∩K} s(o,y)v_y. As before it is a section with |Tv| ≤ ρ|K| sup|v|, and TJ = JT. It is the limit of averages over r → +∞, and over r → −∞.

**Step 2 (changed).** The flat proof uses mass transport for translations. No subgroup of G plays that part, but it isn't needed. For sections u, v, the function φ(x,y) = E^{x,y}[s(x,y)⟨u_x,v_y⟩] is G-invariant. G moves any timelike pair to any other with the same Z and time order. So φ is a function of Z, and

⟨u,Tv⟩ = ρ∫_K φ(o,y)dy = ρ∫_{K'} φ(y,o)dy = ⟨T′u,v⟩,

where K' is the mirror image of K under X⁰ → −X⁰, and T′ uses K' and s′(x,y) = conj s(y,x).

**Step 3 (this is where de Sitter space differs).** Let K be in the future of o, so y_± > 0 on K. For fixed z,

Z(z,B^r y) = −½(e^{−r}z_+y_− + e^{r}z_−y_+) + (terms that don't grow).

If z_+ > 0 or z_− > 0, one of the two limits r → ±∞ gives Z → −∞, so there is no commutator. That leaves z_+ < 0 and z_− < 0. In flat space this is the past of 0 (or contains it). Here it is **the past of o, and also the past of the antipode −o**.

*For the link rule neither part survives.* There Z → ∞ in the other limit, so V → ∞, and the chance of a link tends to 0. More exactly, for compact L avoiding z_± = 0, the mean of Σ_{z∈ω∩L} (1/R)∫₀^R #{y ∈ ω∩B^rK linked to z}dr is at most (1/R)∫₀^R ρ²∫_L∫_K e^{−ρV(Z(z,B^r y))} → 0. (The extra point o can only remove links.) So ⟨u_z, J(Tu)_o⟩ = 0 for **every** z ≠ o.

**Step 4.** ⟨u_z, J(T′Tu)_o⟩ is a limit of averages of Σ_{y∈ω∩B^rK'} s′(o,y)⟨u_z,J(Tu)_y⟩. By step 3 only y = z counts. Any z is in B^rK' only for bounded r. So the limit is 0 for every z, and JT′Tu = 0.

**Step 5.** ‖TJu‖² = ⟨Ju,JT′Tu⟩ = 0, so 0 = ⟨u,JTu⟩ = E°Σ_{y∈K} s(o,y) iΔ(o,y)/√(n_o n_y). Take s = −i sgn Δ. Then Δ = 0. ∎

The proof needs only that Δ(x,y) = 0 when the interval holds more than some fixed number of points.

**Where the flat proof fails for other rules.** Take a rule that doesn't fade with separation, like ½C. In step 4, y runs off to the far past, so −y runs off to the far future, and its past swallows every z with z_± < 0. Step 4 then gives nothing. Theorem 1 still covers these rules when the mean of W(x,x) is finite. *Random W with infinite mean, for rules other than links: OPEN.*

## Theorem 3. Finite states with less symmetry (PROVED)

**Formula.** Let "y is nearer than x" be any strict order on the points by a real number, with no ties. Put L(x,y) = Δ(x,y) if y is nearer than x, and 0 otherwise. Then L − Lᵀ = Δ. For a > 0,

**W = a(1 + iL/2a)(1 + iL/2a)† = a·1 + (i/2)Δ + LLᵀ/(4a)**

is positive with the right commutator, and W(x,x) = a + (1/4a) Σ_{y nearer} Δ(x,y)². If the mean m of that sum is finite, a = ½√m gives mean W(x,x) = √m.

Now let the rule be the link rule. Three choices of "nearer":

| | "Nearer" means | W keeps | Mean W(x,x) finite if |
|---|---|---|---|
| (a) | in the expanding flat patch, "earlier" | all symmetries of flat slicing: space translations, rotations, and the de Sitter time translation t → t+s, x → e^{−s}x | always |
| (b) | whole space: smaller \|X·ξ\|, for a null vector ξ | the same group, on the whole space | ρc_D > (D−1)/2 |
| (c) | whole space: smaller \|X⁰\| | all rotations SO(D), and time reversal in law | ρc_D > (D−1)/2, with one bound at all points |

In (a), W is fixed by the patch's web alone: LLᵀ just counts shared past links. For D = 4, ρc₄ > 3/2 means ρ > 0.36.

*Proof.* For (b), g in the group sends ξ to λξ, so |X·ξ| changes by one common factor and the order is kept. For (a), ξ can be chosen with X·ξ = 1/|η| in the patch, η being conformal time.

Count links to nearer points. Fix x with X·ξ = 1 and write ξ = x + k with k·x = 0, k² = −1. A point z with Z(x,z) = Z and z·ξ = h is z = Zx + ζ, ζ ⟂ x, with time part ζ⁰ = Z − h along k and space part of length R, where R² = (Z−h)² − (Z²−1) = 1 + h² − 2hZ. The volume element is Ω_{D−2} R^{D−3} dh dZ. So the mean number is

ρΩ_{D−2} ∫₁^∞ dZ e^{−ρV(Z)} ∫ dh R^{D−3} 1[R² > 0],

with 0 < h < 1 in the patch and |h| < 1 in the whole space. In the patch, h < Z − √(Z²−1) ≤ 1/Z. For D ≥ 3, R ≤ 1, so the inner integral is at most 1/Z, and e^{−ρV} ~ Z^{−ρc_D} makes the total finite. In D = 2 the inner integral is arcosh(Z/√(Z²−1)), with the same conclusion. In the whole space R² ≤ 2 + 2Z, so for D ≥ 3 the inner integral is O(Z^{(D−3)/2}), which gives the condition. In D = 2 it is arcosh√((Z+1)/(Z−1)), which has only a logarithm at Z = 1 and falls like Z^{−1/2}, so the condition has the same form.

For (c), let x have X⁰ = S ≥ 0, and write z⁰ = Sh. Then ζ⁰ = σ(h − Z) with σ = S/√(1+S²) < 1, so R² = σ²(Z−h)² − (Z²−1) ≤ (Z−h)² − (Z²−1), and dζ⁰ = σdh. For D ≥ 3 the count is at most that of (b). In D = 2 the inner integral is arcosh(σ√((Z+1)/(Z−1))), which also grows with σ. ∎

**Why this fails in flat space.** There is no "nearer" that translations respect with a finite sum, by the blind agent's Theorem 2. The averaging over boosts used there also fails here, since G isn't amenable. So "no finite state can look the same everywhere and at all times" is **FALSE** for flat slices of de Sitter space.

**Corollary (the average stays finite). PROVED.** *Link rule, ρc_D > (D−1)/2. For slabs |X⁰| < X, the SJ state has mean of (1/ρ|slab|)Σ W(x,x) at most √m for every X.* The SJ state has the least ΣW(x,x) of all states, and (c) restricted to the slab is one of them. In flat space the same average goes to infinity.

## Theorem 4. The SJ state blows up at mid-slab (PROVED)

*Link rule, D ≥ 3, ρc_D > D−1 (so ρ > 0.72 in D = 4). Let o be a fixed point and W_X the SJ state of the web in the slab |X⁰| < X, X = tan T. Then W_X(o,o) → ∞ in probability as T → π/2. For every sequence K_X → ∞, with probability tending to 1,*

*W_X(o,o) ≥ X^{(D−2)/2}/√(K_X ln X), and always W_X(o,o) ≤ ½|κ|√n_o, where the mean of n_o grows like X^{D−2}.*

*Here n_x is the number of links of x in the slab.*

**Step 1, any finite web.** ½|κ| n_o/√(Σ_{y linked to o} n_y) ≤ W_SJ(o,o) ≤ ½|κ|√n_o.

W_SJ is the positive part of iΔ, so W(o,o) = ½⟨o||iΔ||o⟩. Let μ be the spectral measure of iΔ at o. Then ∫λ²dμ = κ²n_o, and Jensen gives the upper bound. Also ∫λ⁴dμ = Σ_z|Σ_yΔ(o,y)Δ(y,z)|² ≤ κ⁴Σ_z c(z)², where c(z) counts links shared by o and z. Now c(z) ≤ n_o and Σ_z c(z) = Σ_{y~o} n_y. Hölder gives ∫|λ| ≥ (∫λ²)^{3/2}/(∫λ⁴)^{1/2}, which is the lower bound.

**Step 2, n_o ≥ cX^{D−2} with probability tending to 1.** Take o at X⁰ = 0 (other fixed points are the same). Count only links with Z ≤ 2. With z⁰ = ζ⁰, the mean is 2ρΩ_{D−2}∫₁²dZ e^{−ρV}∫^X R^{D−3}dζ⁰, R² = (ζ⁰)² − Z² + 1, so it is of order X^{D−2}. The chance that o is linked to both y and y' is at most e^{−ρ(V+V')}e^{ρ|I∩I'|}, where I, I' are the two intervals. |I∩I'| is bounded, and tends to 0 when the boosts that carry fixed shapes to I and I' move apart, by the mixing estimate. For two independent points of the shell that happens with probability tending to 1. So the variance of the count is small against its squared mean.

**Step 3, the mean of Σ_{y~o} n_y is at most CX^{D−2} ln X.** The chance that o–y and y–z are both links is at most e^{−ρ max(V,V')} ≤ e^{−ρV/2}e^{−ρV'/2}. For y at X⁰ = S, sum e^{−ρV'/2} over z. Points nearer the throat give at most C, as in Theorem 3(c) (this needs ρc_D/2 > (D−1)/2). For points further out and S ≥ 1, use h = z⁰/S, 1 ≤ |h| ≤ X/S and R² ≤ 1 + h² + 2|h|Z ≤ (4 + 2Z)h², which gives at most C(X/S)^{D−2}. For S < 1, R² ≤ 1 + (z⁰)² + 2|z⁰|Z gives at most CX^{D−2}. The y's near X⁰ = S have density at most CS^{D−3}dS, by R ≤ S. So the sum is at most C∫₀^X S^{D−3}(1 + (X/max(S,1))^{D−2})dS ≤ C'X^{D−2} ln X. The point o itself adds 1 to each n_y.

By Markov, Σ n_y ≤ K X^{D−2} ln X with probability tending to 1. Put steps 2 and 3 into step 1. ∎

**In words.** A point near the middle has about X^{D−2} links, nearly all to points near the slab's edges. Those points have few links of their own. So the point sits at the centre of a star with ever more arms, and the SJ state of a star with n arms has W = ½|κ|√n at the centre.

## What this leaves open

1. **Relation rule in the expanding patch.** For ½C in D = 2, every point has infinitely many ancestors in the patch, so the sum in Theorem 3(a) diverges. Is there any finite state with the flat-slicing symmetries? We expect not, by the usual infrared problem of the massless field (CONJECTURE).
2. **Massive and minimally coupled fields.** Theorem 3 works whenever the mean of Σ_{y nearer} Δ(x,y)² is finite. We haven't shown it for path sums.
3. **Do smoothed fields settle?** Theorem 4 is about the field at one point. It doesn't say that an average of the field over a region blows up.
4. **Is the state of Theorem 3(a) any good?** It has finite W, but nobody has checked whether it looks like the usual vacuum at long distances.
