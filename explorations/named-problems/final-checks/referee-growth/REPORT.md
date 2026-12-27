# Referee report on the growth proof (Theorems A and B, the extensions, Proposition C)

**An AI agent wrote this. No specialist has checked it.** I worked from `GROWTH-PROOF.md` alone, plus [0909.3205](https://arxiv.org/abs/0909.3205) (Theorem 1.1, opened) and [0806.3083](https://arxiv.org/abs/0806.3083) (eqs 3.35 to 3.44, opened). I fixed my verdicts in `VERDICTS-BEFORE-LOOKING.md` before opening anything else. After that I opened `q0031` only for the L=5 weights and what its report says about them. The replacement proofs below are mine, so they are themselves unrefereed.

## Verdicts

| Part | Verdict |
| --- | --- |
| Theorem A | **SURVIVES.** Four small wording faults |
| Smooth sources | **SURVIVES WITH CHANGE.** Must say for which x. Proof written out below |
| Blurring | **SURVIVES WITH CHANGE.** The last step needs boosting too. Proof below |
| Almost surely | **SURVIVES WITH CHANGE.** Only for T ≥ T₀. "Become independent" needs an argument, below |
| Theorem B | **NOT PROVED AS WRITTEN, but true.** Complete replacement proof below. It gives more: growth at every large time, not just a lim sup |
| Proposition C | **SURVIVES WITH CHANGE.** Must say for which x. The average of the massive kernel is asserted, not proved |
| Last paragraph of C (K⁻¹) | **BROKEN** for "k(0) ≠ 0". True if a nonzero diagonal is added |

I found no counterexample to A or B. I did find one to C as worded, and one to its last paragraph.

## Faults, most serious first

1. **B: the operator class and ε are never defined, and the bound on K_m is only asserted.** The bound is true for the right class. See Lemma 1.
2. **B: the step from a divergent transform to a rate in proper time is missing.** The transform is over points x with weight e^{−σt}. At fixed t most points are near the light cone, with small τ. The step can be filled: Eφ² depends on τ only, so the transform is ∫F(τ)·4πτ³K₁(στ)/(στ) dτ/ε, and K₁(στ) ~ e^{−στ}. Divergence at σ then gives lim sup ln F/τ ≥ σ, with no loss. The replacement proof avoids the transform.
3. **B: the lim sup is weaker than what's true.** Lemma 3 gives F(τ) ≥ Ce^{στ} for every large τ.
4. **C, last paragraph: false.** With no diagonal, K is strictly triangular, so on a finite order K⁻¹ doesn't exist, whatever k(0) is. (φ at a minimal element is always 0.) Say: "If a constant d ≠ 0 is added on the diagonal, φ = (d + K)J obeys (d + K)⁻¹φ = J." These weights can't satisfy (H) if k̄ is not identically 0. If they did, Theorem A would make the point-source field grow, but that field is k/d, which is bounded. (N) holds because Ū is the Volterra inverse of k̄.
5. **C: "N(x) grows as a power of time almost surely" is false over all x at a given time.** If J fills space, N(x) is unbounded over each time slice, because there are infinitely many independent regions. With J = 1 and k = 1, φ = N is then unbounded at every t. True versions are below.
6. **Smooth sources: Eφ(x)² no longer depends on τ alone,** so "grows" needs a direction. It's true along every timelike direction, at the same rate σ.
7. **Almost surely: overlapping pasts are not independent.** Small overlap isn't enough without a Borel–Cantelli step. Also Theorem A only starts at large τ, so "every whole T" should be "every whole T ≥ T₀".
8. **B: V ≥ const(mΩ)² holds only for m ≥ 3.** With m−1 whole steps there are m−2 neighbouring pairs, so τ² ≥ 2(m−2)Ω. For m = 1, 2 you need the rapidity argument of Step 3.
9. **B: "stable" is not used.** If ∫τG_reg² dτ is infinite the bound reads +∞ and is still true. The integral must be finite only for the constant to mean something. For the L=5 example I checked that numerically, not by proof.
10. **B: "In 2D the mean square is far below the volume-only value" has no proof or evidence in the file.** Remove it, or say where it's shown. The proof below works in any D ≥ 3, with a different power (see the remark).
11. **A, small points.**
    - Step 0: |φ| ≤ M(1+M)^N, not (1+M)^N.
    - Step 5: it's wrong to say Lorentz invariance enters only there. Steps 2 and 3 use it for the uniform Γ₁, for the small sets, and for the rapidity bound.
    - Step 2: links "that end exactly on z_i" are part of r_i, as its value at the atom. Say so, because c_{i+1} uses it.
    - (H) must hold for every order, not on average.
12. **"The L=5 operator" has six weights** (b₀ to b₅), and `q0031` contains two different members under that name. The paper must print the weights.

## Theorem A, line by line

- **Step 0.** Correct. By Mecke's formula the chain's points can be treated as added points. The intervals between them are disjoint, so counts are independent.
- **Step 1.** Matches Theorem 1.1 of 0909.3205. φ(x) depends only on Π in a region of finite volume and has all moments.
- **Step 2.** Correct. For a chain c with S = c∩{z}, its contribution to D^n is D_{z_{S^c}} of its weight, which is 0 unless each remaining z is inside a link. Every z is inside at most one link, so D splits across links.
- **Step 3.** Correct in every D ≥ 2. Opposite cones have an angle of at least 120° between them, so ζ_i·ζ_j ≥ E_iE_j ≥ E². The endpoint cases (p = ζ_i, q = ζ_{i+1}, q = 0) are covered.
- **Step 4.** Correct. Take θ ≤ ½.
- **Step 5.** Correct. Swapping the cones reflects h, so its mean lies on the time axis. χ_±/W are bounded densities, so the uniform local limit theorem applies in D = 2 as well. The volume W does grow like E^4 (D=4) and ln E (D=2).

## Replacement for Theorem B

**Class.** D = 4. Fix real b₀, …, b_{L−1}, not all 0. For 0 < ε ≤ 1 the link weight is

U_ε(n) = ε Σ_{k<L} b_k C(n,k) ε^k (1−ε)^{n−k}.

Here b_k = −(layer weight k)/a, and ε = (ℓ/ℓ_k)⁴. Use units ℓ_k = 1, so the sprinkling has density 1/ε. Put π_k(V) = e^{−V}V^k/k!, f̄ = Σ b_kπ_k, V(τ) = πτ⁴/24, and r̂ = f̄ + f̄∗f̄ + … (convolution with d⁴x). Then r̂ = aG_reg. It's real-analytic in V and not identically 0. Write F_ε(τ) = Eφ_ε(x)².

**Theorem B′.** Let s* = (4π∫₀^∞ τ r̂² dτ)^{1/2} ∈ (0, ∞]. For every s < s* there is ε₀ > 0 such that, for all 0 < ε ≤ ε₀, F_ε(τ) ≥ C e^{s√ε τ} for all large τ, with C = C(s, ε) > 0. So

lim inf_{ε→0} ε^{−1/2} lim inf_{τ→∞} ln F_ε(τ)/(2τ) ≥ s*/2 = ½|a|(4π∫τG_reg² dτ)^{1/2}.

**Lemma 1 (exact scaling).** E D^n_{z₁…z_n} φ_ε(x) = ε^{n+1} D_n(z₁, …, z_n; x), where D_n does not depend on ε. Hence F_ε = ε² Σ_n ε^n a_n(τ) with a_n = (1/n!)∫D_n² dz ≥ 0.

*Proof.*
- U_ε(n) = ε E b_K with K binomial(n, ε) and b_k = 0 for k ≥ L.
- In an interval of volume V the count is Poisson(V/ε), so E U_ε = εf̄(V). Adding m points shifts n by up to m, so K_m = E Δ^mU_ε = (d/dv)^m [εf̄(εv)] at v = V/ε. That is K_m = ε^{1+m} f̄^{(m)}(V).
- By Step 2 of Theorem A, E D^nφ is a sum over chains from 0 to x. Suppose a chain has s of the z's and k other points. It has k+s+1 links, which jump n−s of the z's in total. The links give ε^{(k+s+1)+(n−s)} and the k integrals over density 1/ε give ε^{−k}. The product is ε^{n+1}.
- By (1) in its full form, F_ε = Σ(1/n!)∫(ε^{n+1}D_n)² ε^{−n}dz. ∎

Since π_k' = π_{k−1} − π_k, we get f̄^{(m)} = Σ_k(Δ^mb)_kπ_k with |Δ^mb| ≤ 2^m max|b|. Only k < L appear, so

|f̄^{(m)}(V)| ≤ B 2^m e^{−V/2}, with B depending only on b.   (B1)

**So all estimates can be made once, at ε = 1.** Uniformity in ε is then automatic.

**Lemma 2 (decoupling).** Fix 0 < α < β, κ ∈ (0,1) and θ ∈ (0,½), and let S = {ζ : α ≤ τ(ζ) ≤ β, |r̂(τ)| ≥ κ}. There is Ω such that, if all ζ_i ∈ S and ζ_i·ζ_{i+1} ≥ Ω for all i, then for every n

|D_n| ≥ (1−θ)^{n+2} Π_{i=1}^{n+1} |r̂(ζ_i)|.

*Proof.* Use (3) of Theorem A at ε = 1, where K_m = f̄^{(m)}(V) and g = r̂.
- *The jump terms.* Let η_m be the supremum of the norms of K_m between regions, over all allowed steps.
  - m = 1: write u = z_i − p, v = z_i + q. The set where τ(p) < δ or τ(q) < δ has measure → 0 as δ → 0, uniformly, and there |K₁| ≤ 2B. Elsewhere p·ζ_i ≤ β², so the rapidity between p and ζ_i is at most R(δ) = arccosh(β²/(αδ)). The same holds for q. The rapidity between ζ_i and ζ_{i+1} is at least arccosh(Ω/β²). So p·q ≥ δ²cosh(arccosh(Ω/β²) − 2R(δ)) → ∞, and τ(u,v)² ≥ 2p·q.
  - m = 2: τ(u,v)² ≥ 2p·ζ_{i+1}, in the same way.
  - m ≥ 3: m−1 whole steps are spanned, with m−2 neighbouring pairs, and all other products are positive. So τ² ≥ 2(m−2)Ω ≥ (2/3)mΩ, V ≥ c m²Ω², and η_m ≤ C2^m e^{−cm²Ω²/2}.
  - So Σ_m η_mb^m → 0 as Ω → ∞, for every b.
- *Induction.* Write X_i = c_i(δ_{z_{i−1}} + r_i) with r₁ = 0, where r_i includes a value at the atom. Suppose ‖r_j‖ ≤ θ₁ for j ≤ i. Then |c_{i+1}/c_i − r̂(ζ_i)| ≤ Γ'θ₁, where Γ' = sup_{τ≤β}|r̂|·(1+V(β))^{1/2}. Choose θ₁ = min(θ, θκ/Γ'). Then |c_{i+1}/c_i| ≥ (1−θ)|r̂(ζ_i)| ≥ (1−θ)κ.
- By (3), ‖r_{i+1}‖ ≤ Σ_mη_mΓ₁(1+θ₁)((1−θ)κ)^{−(m+1)}. This is at most θ₁ once Ω is large.
- Finally D_n = c_{n+2}(1 + r_{n+2}(x)), where r_{n+2}(x) collects links that end on x after jumping. So |D_n| ≥ (1−θ)|c_{n+2}|. ∎

**Lemma 3 (counting).** Let k(ζ) = ε(1−θ)² r̂(ζ)² 1_S(ζ). By Lemmas 1 and 2,

F_ε(x) ≥ ε(1−θ)² Σ_n ∫_{ζ₁+…+ζ_{n+1}=x} Π k(ζ_i) Π 1(ζ_i·ζ_{i+1} ≥ Ω).   (B2)

*Tilting.* For σ, Λ > 0 let S_Λ = {ζ ∈ S, ζ⁰ ≤ Λ} and N = ∫_{S_Λ} r̂² e^{−σζ⁰} d⁴ζ. Let P be the probability measure r̂²e^{−σζ⁰}d⁴ζ/N on S_Λ. On L²(P) let T have kernel 1(ζ·ζ' ≥ Ω), and let δ = P×P(ζ·ζ' < Ω). T is bounded and symmetric. For even j, Jensen's inequality for the spectral measure of T at the constant function 1 gives

⟨1, T^j1⟩ = ∫λ^j dν ≥ (∫λ dν)^j = (1−δ)^j.   (B3)

T need not be positive, because λ^j is convex for even j.

*Limits.* Take Λ = σ^{−2} and σ → 0.
- Since d⁴ζ = τ³dτ sinh²η dη dω, σ²N → 4π∫_{cut}τ r̂² dτ. (Without Λ, the η integral is K₁(στ)/(στ) ~ 1/(στ)².)
- Under P the direction is uniform and independent of τ and the energy e. The law of σe tends to the density we^{−w}.
- ζ·ζ' ≥ ee'(1 − cos χ), with χ the angle between the directions. So δ → 0.

*Blocks.* Let C_± be the set of ζ ∈ S_Λ with energy in [Λ/2, Λ] and direction within 30° of ±x̂. Take Λ ≥ max(2√Ω, 60Ω/α).
- If ζ ∈ C_− and ζ' ∈ C_+, the angle is at least 120°, so ζ·ζ' ≥ Λ²/4 ≥ Ω. So blocks join up freely.
- For any ζ ∈ S_Λ, the directions within 30° of ±x̂ and at least 15° from ζ's own have solid angle bounded below. For ζ' in them, ζ·ζ' ≥ (1 − cos 15°)αΛ/2 ≥ Ω. So T1_{C_±} ≥ c₀ > 0 everywhere on S_Λ.
- T has a non-negative kernel. So for odd K ≥ 3, ⟨1_{C_+}, T^{K−1}1_{C_−}⟩ ≥ c₀²⟨1, T^{K−3}1⟩ ≥ c₀²(1−δ)^K, by (B3).

Let h_K(y) be the integral of Πk(ζ_i) over K steps in S_Λ with sum y, neighbours satisfying the condition, first step in C_+, last in C_−. It's bounded and has compact support, and

∫h_K(y)e^{−σy⁰}dy ≥ c₀² ρ^K, with ρ = ε(1−θ)²(1−δ)N.   (B4)

*Growth.* If ρ > 1, choose an odd K so that (B4) gives Z := ∫h_Ke^{−σy⁰}dy > 1.
- q(y) = h_K(y)e^{−σy⁰}/Z is a bounded probability density with compact support.
- Its mean is (m₀, 0). Reversing the order of the steps and reflecting x̂ maps the block to itself. So do rotations about x̂.
- Joining N blocks in (B2), F_ε(x) ≥ ε(1−θ)² h_K^{∗N}(x) = ε(1−θ)² e^{σx⁰} Z^N q^{∗N}(x).
- Take x = (τ, 0) and N = ⌊τ/m₀⌋. The local limit theorem gives q^{∗N}(x) ≥ cN^{−2}. Since Z > 1, **F_ε(τ) ≥ Ce^{στ} for all large τ.** ∎

**End of proof of B′.** Let s < s*.
1. Choose the cut-offs α, β, κ and then θ with (1−θ)²·4π∫_{cut}τ r̂² dτ > s². This is possible by monotone convergence. This fixes Ω, whatever ε is.
2. Put σ = s√ε and Λ = σ^{−2}. As ε → 0, ρ → (1−θ)²·4π∫_{cut}τ r̂²/s² > 1.
3. So ρ > 1 for all ε ≤ ε₀. Apply Lemma 3. ∎

**Remarks.**
- *Other dimensions.* The same proof works for D ≥ 3, with V = c_Dτ^D, ε = (ℓ/ℓ_k)^D and q^{∗N} ≥ cN^{−D/2}. Now N(σ) ~ ω_{D−2}Γ(D−2)σ^{−(D−2)}∫τ r̂² dτ, where ω_{D−2} is the area of the unit sphere in D−1 space dimensions. So the rate is of order at least ε^{1/(D−2)}. In D = 3 that's ε, not √ε.
- *Free extra facts from Lemma 1.* At fixed τ in units of ℓ_k, F_ε increases with ε, and ln F_ε is a convex function of ln ε. So the growth rate (as a lim sup) is also non-decreasing in ε and convex in ln ε, which simulations can test. This compares different operators at fixed ℓ_k.
- *Why.* φ_ε = ε E[φ₁ on a random subset that keeps each element with chance ε | the full sprinkling]. Checked exactly on 12 small orders (`exact_poset.py`).

## Replacement proofs for the extensions

**Smooth sources.** Let J be bounded, measurable, of compact support and not 0 almost everywhere. Let φ(x) = J(x)/a + Σ_{y≺x}U φ(y), with φ̄ = Eφ. *Claim: for each unit timelike n there are C, τ₀ > 0 with Eφ(y₀+τn)² ≥ Ce^{στ} for τ ≥ τ₀, with the σ of Theorem A.*

- φ̄ is not 0 almost everywhere, because aφ̄ = J + aŪ∗φ̄ would give J = 0. So this need not be assumed. Pick a compact set A₁ of positive volume with |φ̄| ≥ κ' on it, and z₁ ∈ A₁.
- A chain now starts at any y ∈ supp J. If z₁ comes before y, or is unrelated to it, D_{z₁} kills the term. So region 1 is the set of points before z₁ and at or after supp J. It has bounded volume. The sum of pieces reaching u there is φ̄(u), which is bounded. Terms starting at z₁ itself are included, so c₂ = φ̄(z₁) exactly.
- Work in the frame of n. Choose E as in Theorem A, but with the jump sum at most θ/2. Take ζ₂ from the + cone with energy in [E₁, E₁²], and all later steps from the usual sets.
- Jumps out of region 1: write u = z₁ − p. The part with τ(p) < δ has measure → 0. The rest of the p's lie in a compact set inside the open cone, so p·ζ ≥ c(δ)ζ⁰. For m = 1 use p·q as before. For m ≥ 2, τ² ≥ 2p·ζ₂ ≥ 2c(δ)E₁. For m ≥ 3 also τ² ≥ const·m²E². So Σ_mb^mη_m^{(1)} → 0 as E₁ → ∞, by dominated convergence. Choose E₁ to make it at most θ/2.
- Step 4 now runs from c₂. In Step 5, z₁ and ζ₂ shift x by a bounded amount, which the local limit theorem allows. ∎

**Blurring.** Let Φ_τ = ∫h(x)φ(x+τn)dx with h continuous, of compact support and not 0. *Claim: EΦ_τ² ≥ Ce^{στ} for large τ, with the same σ.*

- The last factor becomes H(z) = ∫h(x)g(x−z)dx, which is continuous. |g| ≤ Ce^{cτ}, so for k deep enough in the forward cone the Laplace transforms exist, and that of H is ĥ·g̃. Both factors are analytic on a connected open set and neither is 0, so H is not 0. (This is simpler than the support theorem.)
- Pick a compact A₂ of positive volume with |H| ≥ κ'' on it, and require z_n ∈ A₂ + τn. Terms with x not after z_n are 0.
- The last region is bounded in the frame of n. So the argument above, reversed in time, works if ζ_n has energy in [E₂, E₂²] with E₂ large. Jumps ending in supp h then add at most (κ''/2)|c_{n+1}|. ∎

**Almost surely.** *Claim: there is T₀ such that, with probability 1, for every whole T ≥ T₀ there are infinitely many elements x with τ(x) ∈ [T, T+1] and φ(x)² ≥ ½Ce^{σT}.*

- Fix T ≥ T₀, so Eφ² ≥ Ce^{στ} > 0 on [T, T+1]. Let R be a compact set of positive volume in that shell. Let Q be the number of x ∈ Π∩R with φ(x)² ≥ ½Eφ(x)². By Mecke and Paley–Zygmund, EQ ≥ ∫_R (Eφ²)²/(4Eφ⁴)dx > 0. Also EQ² ≤ |R| + |R|². So P(Q ≥ 1) ≥ (EQ)²/EQ² =: p > 0.
- Take boosts Λ_j with R_j = Λ_jR disjoint, and let P_j be the past of R_j back to 0. The overlap |P_i∩P_j| → 0 as the relative boost grows. (By Step 3, points with τ(u) ≥ δ after 0 are within a fixed rapidity of R_i. The rest have small volume.) So choose the Λ_j one at a time with |P_j ∩ ∪_{i<j}P_i| ≤ 2^{−j}.
- Let A_j' be the event Q ≥ 1 computed using only the points in P_j' = P_j \ ∪_{i<j}P_i. The P_j' are disjoint, so **the A_j' are exactly independent**. P(A_j') ≥ p − 2^{−j}, so infinitely many occur.
- The true event differs from A_j' only if Π meets the overlap, with probability at most 2^{−j}. That happens finitely often. Take the intersection over whole T ≥ T₀. ∎

The warning that this says nothing about growth is right, and should stay.

## Proposition C, corrected

Let |k| ≤ k₀ and |J| ≤ J₀, with J = 0 before time 0. Let V(x) be the volume of the past of x back to time 0, and N(x) the number of elements in it.
- Eφ(x)² ≤ k₀²J₀²(V + V²), for every x. In the frame where J starts, V ≤ const·t^D.
- Almost surely, for each p, |φ(x)| ≤ const·t^D for every x with |x⃗| ≤ t^p and t large. (Cover the region by polynomially many unit cells. Poisson tails are exponentially small in t^D.) This is not true for all x at once.
- If J has compact support, |φ(x)| ≤ k₀J₀N(supp J) for all x and all time. This is the cleanest statement.
- *Massive kernel.* f(0) = −m²/(8π), so k is bounded, with k(0) = 1/(2π√6) − m²/(8π) at density 1. The average needs a line of proof. With n Poisson of mean V = πτ⁴/24, τ_n − τ = O(1/τ), so E f(n) → f(τ) for large τ. For τ of order 1 the error is O(m⁴) when m is small. I checked the link constant: ∫₀^∞e^{−πs²/24}ds = √6, giving δ(s)/(2π) with s = τ².

## Numerical checks (my own code)

| Check | Result | File |
| --- | --- | --- |
| Smeared field = ε·E[sharp field on a thinned order], exact fractions | Exact on 12 of 12 orders, 4-layer weights | `exact_poset.py` |
| Lemma 1: E D_zφ_ε/ε² is the same for all ε. Direct simulation in 4D, L=5, against integration | Gap 0: −0.2066 ± 0.0031 (ε = 0.25), −0.221 ± 0.009 (ε = 0.5), integral −0.2039. Gap 1: 0.0807 ± 0.0047, integral 0.0791. At ε = 1 the runs are too noisy to test anything | `jump.py`, `jump_repeat.py` |
| Lemma 2, n = 1: jump part over r̂r̂ | −2.37, −0.47, −0.18, −0.044, −0.0090, −0.0016, −0.0003 at rapidity gap 0 to 6 | `jump.py` |
| σ²N(σ) over its limit | 0.901, 0.981, 0.9975, 0.9996 at σ = 0.3, 0.1, 0.03, 0.01 | `count.py` |
| δ for Ω = 10 | 0.21, 0.030, 0.0030, 0.0002 at the same σ | `count.py` |
| Overlap of the pasts of two points at τ = 4, as a share of the volume | 0.26, 0.046, 0.0070, 0.00096 at rapidity gap 1 to 4 | `count.py` |
| The constant, from the exact power series of r̂ with 1,000 digits | **1.2869** (∫τr̂² = 0.52713 up to τ = 8, with the last unit adding 0.00003) | `const.py`, `count.py` |

- The first run of Lemma 1 at gap 0, ε = 0.25 was 2.5σ off (−0.2227 ± 0.0075). A repeat 6 times as long, with new seeds, is 0.9σ off. I kept both.
- 1.29 is right for β = (125/32, −1505/32, 1255/8, −1055/4, 230, −80), α = −119/32. It's not the constant for other L=5 members.
- The 4-layer operator has a growing average, so its integral diverges and the bound is +∞, as fault 9 says.

## What I could not check

- The size of ε₀, below which the bound is useful. The proof gives none. Since δ for Ω = 100 is still 0.30 at σ = 0.1, it's likely to be very small. **The √ε law should not be quoted as a bound at any particular ε.**
- The growth rate itself. I didn't simulate Eφ² at large τ.
- The matching upper bound. It's rightly labelled CONJECTURE.
- That ∫τG_reg² dτ is finite for the L=5 member. I have numbers to τ = 8, not a proof.
- My replacement proofs. Nobody has refereed them.
