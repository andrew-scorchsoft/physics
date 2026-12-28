# Referee 2: checking the proofs in referee-1.md

**28 December 2026.** One hostile referee (an AI agent, Claude Opus 5.6). It read [referee-1.md](referee-1.md) and [blind.md](blind.md) first, so this isn't a blind check. Everything was derived again by hand, then tested with new scripts (`referee-2-*.py`). No specialist has read it. The new proofs below (Theorems 3, 4, 7 and 8, and Lemma 6) have had no referee of their own.

## Verdict

**The formulas and Theorems A to D stand, after some repairs. But "no local replacement for volume" must not be read as "no natural replacement". There is one, at least for odd waves.**

What's wrong, most important first:

1. **There's a way out that referee 1 left as a gap.** Hold fixed the *four-dimensional* volume of the causal diamond, not the volume of the slice. Then Q = K exactly, for every odd wave, every l and both kinds of data (Theorem 4). The same rule gives K for matter whose stress tensor has no trace. Theorem B isn't contradicted, because a four-volume isn't a local quantity on the slice. But the headline "empty space isn't the most entangled state" now depends on *which* volume is fixed. The [gaps agent](gaps.md) saw this first. I'd read its early note, so mine isn't a blind discovery, but the proof here is my own. It now reports the same for even waves with a stationary edge. I haven't checked that half.
2. **"The clock changes nothing" is inconsistent with Theorem D.** That formula uses the relative entropy to the thermal state of Q. By Theorem D the state isn't in the Hilbert space, and the relative entropy from the vacuum is infinite. The sentence is only right with a cutoff in l.
3. **The "no upper bound" argument had two holes.** The lower bound on g_l was numerical, and "each such state is normal and has finite energy" was only asserted. A simpler proof closes both: use squeezed states only (Theorem 2).
4. **The one-line identity needs the *covariant* symplectic form and has two extra terms** (Theorem 1c). As printed, it holds for odd waves in transverse-traceless gauge. It fails for even ones in that gauge.
5. **Smaller slips.** With 4G = 1 no factor 2π is left out: Q and K are complete, and P is √(2π/N) times the canonical field. The gap per mode tends to (ln l)/(8l²), so the total grows as ⅛(ln l)², not 0.13(ln l)². The entropy is unbounded only in the limit G → 0. With modes cut off at the Planck length, a one-metre ball gains roughly 800 units, if that estimate holds.

| Claim in referee-1.md | Ruling |
| --- | --- |
| Section 3, odd waves, both kinds of data | **PROVED**, any D ≥ 4 |
| Section 3, even waves, both kinds of data | **PROVED** by hand, every l, D = 4 |
| Q = W(γ, (£_ξ − 2α)γ) | **PROVED AFTER FIXING**: Theorem 1c has the exact statement |
| D > 4 table | Every entry **PROVED**, for *any* D, and the two gaps filled |
| Minimally coupled scalar, −(2π)(D−2)/(4R)∫Φ² | **PROVED** for D ≥ 4. In D = 3 the l = 0 wave needs care at r = 0 |
| Section 1: the squeezed state raises the entropy | **PROVED AFTER FIXING**, given the usual formula for the generalised entropy |
| Section 1: no upper bound | **PROVED AFTER FIXING** (new proof) |
| Section 1: the clock changes nothing | **FALSE** as written. True with a cutoff in l |
| Theorem A | **PROVED AFTER FIXING**: say what the edge rule may depend on |
| Theorem B | **PROVED**, and now replaced by a much stronger version (Theorem 3) |
| Any reading of B that covers spacetime integrals | **FALSE** for odd waves (Theorem 4) |
| Theorem C | **PROVED** for every l. The missing relation is proved |
| Theorem D | **PROVED AFTER FIXING**: explicit bounds replace Fatou |
| The state exists for any cutoff in l | **PROVED** (Lemma 6) |
| Q's flow can't be implemented | **PROVED** (Theorem 8). It was numerical |

"Proved" means a written proof, here or in referee-1.md, that one AI referee has checked. For item 1, and the other new proofs, that referee is also the author.

## Conventions

D = n + 2, 4G = 1, ball of radius R, β = (R² − r²)/2R, so ∂_i∂_jβ = −δ_ij/R, and at the edge β = 0, ∂_rβ = −1. Y is a real spherical harmonic with ∮Y² = 1. X_A = ε_A^B ∂_B Y. λ = l(l+1), μ = λ − 2. 𝒟P = −P″ + λP/r². "TT" means transverse and traceless, with no time components. Every smooth TT wave has P ~ r^(l+1) at the centre, so all the edge terms at r = 0 below vanish for l ≥ 2. K_ij, h_ij are first-order data. h₂ is the second-order metric.

The constraint is R[g] = K_ijK^ij − K². For any symmetric k_ij, integrating by parts twice gives

∫βR₁[k] = −2(A₁[k] − (n/R)V₁[k]).  (1)

## 1. The formula for Q, every l

**Lemma 1 (any D, any TT data).** Before the edge is moved,

**Q₀ = ½∫β K_ijK_ij + ⅛∫β (∂_k h_ij)² − ⅛∮(h_nn² + 2h_nA²).**  (2)

*Proof.* By (1), h₂ drops out: Q₀ = ½∫βK_ijK_ij − ½∫βR₂[h] − A₂[h] + (n/R)V₂[h]. Here R₂ = ¾(∂h)² + h·∇²h − ½∂_kh_ij∂_ih_kj, A₂ = ∮(⅛h_nn² − ¼h_AB²) and V₂ = −¼∫h². Use ∫β∇²f = ∮f − ((n+1)/R)∫f, and ∫β∂_kh_ij∂_ih_kj = ∮|h_n·|² − (1/R)∫h². The terms in ∫h²/R have coefficients (in sixteenths) 3(n+1) − 4 + (n+1) − 4n = 0. The edge terms add up to −⅛(h_nn² + 2h_nA²). ∎

So the bulk of Q is a minimally coupled scalar's energy for each Cartesian component of h. Referee 1's formula with (3/16R)∫h² is the same thing after one more integration by parts.

**Moving the edge.** Moving it out by s(θ) changes A − (2/R)V by ∮H₁s + ½∮(|Ds|² − 2s²)/R². With h_nn = pY/r³, H₁ = (p′ + p/r)Y/2r³. Making it stationary adds J²/2μ to Q, with J = (p′ + p/R)/2R. Moving it in time by τ, harmonic inside, sends K_ij to K_ij + ∂_i∂_jτ. That adds ∮K_nnτ + ½l(l−1)τ². Making it stationary adds −P(R)²/(2l(l−1)R²). There's no mixed term, by time reversal. Odd waves can do neither, because s and τ are scalars on the sphere.

**Theorem 1.** For every l ≥ 2 in D = 4, with the stationary edge:

| | K_ij data | Metric data |
| --- | --- | --- |
| Odd | Q − K = (N/2R)∫P² dr, N = 2λ/μ | Q = K |
| Even | Q − K = (N/2R)∫(P′ − (l+1)P/r)² dr, N = 2/λμ | Q = K |

There are no cross terms, so Q ≥ K ≥ 0.

*Odd, K_ij data.* K_rA = (P/r)X_A and K_AB = (2/μ)(rP)′D_(A X_B) is divergence-free, because D^A D_(A X_B) = −(μ/2)X_B. With ∮X² = λ and ∮|D_(A X_B)|² = λμ/2,

r²∮K_ijK_ij = N[(P′ + P/r)² + μP²/r²] = N[P′² + λP²/r² + (P²/r)′].

Since β′ = −r/R, ½∫β(P²/r)′ = (1/2R)∫P². ∎

*Even, K_ij data.* K_rr = (P/r³)Y, K_rA = (P′/λr)∂_AY, and K_AB = −(P/2r)γ_AB Y + (2/μ)[(rP′)′/λ − P/2r](D_AD_BY + ½λγ_ABY). Then

r²∮K_ijK_ij = N[(𝒟P)² + Z′], Z = P′²/r + λPP′/r² + λP²/2r³.  (3)

To check (3), write P″ = λP/r² − 𝒟P. The coefficients of P′²/r² and P²/r⁴ left over are 2 − λ + μ = 0 and 3λ/2 − ¾λ² + ¾λμ = 0. Next, ½∫βZ′ = (1/2R)∫rZ = (1/2R)[∫(P′² + λP²/r²) + λP(R)²/2R]. The moving edge changes the last coefficient from λ/2 to λ/2 − (l+1)(l+2)/2 = −(l+1). Complete the square. ∎

*Odd, metric data.* Let q = 𝒟p. The form (3) for odd waves, taken between p and q, gives ⅛∫βh·(−∇²)h = ⅛N[∫βq² + (1/R)∫(rp)′q]. The first term is K. The second is (3/2)∫(p′² + λp²/r²) plus edge terms, which −(3/16R)∫h² cancels. At the edge, with R = 1, the coefficients of p′², pp′ and p² are (−1 + 1)/16, (−1 + 1)/8 and (λ − 3 − μ + 1)/16. All are zero. ∎

*Even, metric data.* The bulk is (N/8R)(3/2)∫q² − (3N/16R)∫q² = 0. The edge, times 16/N with R = 1, is

−q² + 2p′q + λpq − 3(p′² + λpp′ + λp²/2) − (λμ/2)(p²/2 + 2p′²/λ) + (λp/2 − q + p′)² + λ(p′ + p)².

The last term is the moving edge. The coefficients of q², p′q, pq, p′², pp′ and p² all vanish. ∎

Computer algebra with symbolic l agrees ([script](referee-2-algebra.py)).

**Theorem 1c (the identity).** Let γ solve the linearised vacuum equations in *any* gauge. Let E be minus the second-order part of A − (2/R)V, with the edge at r = R, t = 0. Then

**E = W(γ, (£_ξ − 2α)γ) + ⅛∮γ_kkγ_ll − (1/4R)∫γ_tt tr h,**

with k = ∂_t + ∂_r, l = ∂_t − ∂_r, and W the *covariant* (Lee-Wald) symplectic form, scaled so that W = ¼∫(K·h′ − h·K′) for TT data.

*Proof.* Keep ξ fixed along a family g(ε) of vacuum metrics, and differentiate ∫ω(g; g′, £_ξg) = ∮(Q_ξ′ − ξ·θ) once more. (i) £_ξη = 2αη, so the left side is ω(γ, (£_ξ − 2α)γ) plus the derivative of ω(g; g′, 2αg). As α = 0 and ∂_tα = −1/R on the slice, that is ∝ d/dε∫√h(1/𝒩)½h^ij h′_ij = V″ + ½∫γ_tt·½tr h, with 𝒩 the lapse. (ii) ξ = 0 at the edge, so Q_ξ there is √σ(a + b)/√(ab + c²), with a = g^nn, b = −g^tt, c = g^tn. That is 2√σ[1 + ⅛γ_kkγ_ll] to second order. ∎ The derivation fixes the form of the terms. The [script](referee-2-identity.py) fixes the coefficients: it confirms the equality in exact arithmetic for TT, spatial and fully general gauges. The simpler ∫δK∧δh differs from W by a corner term and fails.

So **Q = W exactly when** (i) the edge sits at its stationary place at r = R, t = 0, (ii) ∮γ_kkγ_ll = 0 there, which holds in a gauge with γ_kk = γ_ll = 0 at the edge (I believe that's Hollands and Wald's horizon gauge, but I didn't open their paper), and (iii) γ_tt = 0 or tr h = 0. Any wave can be put in such a gauge: choose zero lapse perturbation, and γ_tn = ½γ_nn at the edge. In TT gauge W = Q₀ − ⅛∮h_nn², so the printed identity is right for odd waves only.

**Any D.** With L = l + (n−2)/2 and (L(L+1)) in 𝒟, in units of N/2R:

| Sector | K_ij data | Metric data |
| --- | --- | --- |
| Vector | (n/2)∫P² | 0 |
| Tensor (D > 4) | 0 | −(n/2)∫φ² |
| Scalar | (n−1)∫(P′ − (L+1)P/r)² | **((n−2)/2)∫φ²**, φ = ½𝒟p |

All **safe to state**. The vector and tensor rows follow from (2) by hand, exactly as above. The tensor row is the minimal scalar's. The scalar row was tested on P = r^s, r^t with s, t, l and n all symbolic, which covers every power series ([script](referee-2-scalar.py)). The bottom-right entry is new: it settles D = 5 and gives the closed form for D = 6. The pattern "one half matches" is special to D = 4 because n − 2 = 0. This assumes that each radial wave's vacuum has the usual β-weighted K, which follows from its SL(2,R) symmetry.

## 2. The logic (M3)

In s = 2 artanh(r/R), dr = β ds, K̂ = π∫(π² + φAφ)ds, A = −∂_s² + λ/sinh²s. Theorem 1 gives Q̂ = K̂ + π∫Vφ², **V = β/R = 1/(1 + cosh s)**, for the odd modes with K_ij data as φ. Write B = A + V. In the vacuum ⟨φφ⟩ = C = coth(πa)/2a and ⟨ππ⟩ = AC, with a = √A.

**Theorem 2.** Take f smooth, supported strictly inside, ∫f² = 1, G = ½{φ(f), π(f)}, U = e^(iεG), η = e^ε − 1. Then:

(a) U is a unitary in the ball's algebra. UΩ is a normalised vector with finite ⟨K̂⟩ and ⟨Q̂⟩, and **ΔS_out = 0 exactly**.

(b) Exactly, −Δ⟨Q̂⟩/π = −{(1+η)⁻² − 1 + 2η}·(f,ACf) − 2η(Vf,Cf) − η²(f,Bf)(f,Cf).

(c) Hence S_gen rises at first order for ε < 0. A product of such unitaries, one per odd mode with l ≤ L, raises it by at least c ln L with c > 0. So S_gen has no upper bound.

*Proof.* (a) G is quadratic in two field operators, so it is essentially self-adjoint on finite-particle vectors. It generates φ → φ + ηfφ(f), π → π + ((1+η)⁻¹ − 1)fπ(f). This is a finite-rank symplectic map, so there's no question of implementability. G is affiliated with the ball's algebra M, so U ∈ M. The two-point functions change by smooth functions, so the energies are finite. For U ∈ M the relative modular operator Δ_{Ω,UΩ} equals Δ_Ω (put y = xU in xUΩ ↦ x*Ω). So S_rel(UΩ‖Ω) = −⟨UΩ, ln Δ_Ω UΩ⟩. The state outside the ball hasn't changed, so this is Δ⟨K̂⟩, and ΔS_out = Δ⟨K̂⟩ − S_rel = 0.

(b) Put the map into ⟨Q̂⟩. The terms linear in ε that involve A cancel. That is the first law, seen directly. It also follows from S_rel ≥ 0, because Δ⟨K̂⟩ is smooth in ε with its minimum at 0. Domain questions for the first law therefore never arise.

(c) The first-order term is −2ε(Vf,Cf), and (Vf,Cf) > 0. In Q̂ − K̂ = c∫φ² dr this is referee 1's −2c⟨φ(f)²⟩, which is right. Now take f_l(s) = f(s − ln 2l), with f ≥ 0 supported on [0,1]. By Lemma 5 below, (Vf_l, Cf_l) ≥ c₁/l, and the other coefficients are bounded for all l. For |η| ≤ ¼ the curly bracket is at most 5η². Choosing η = −c₂/l gains at least c₃/l². There are 2l+1 modes, and Σ(2l+1)/l² diverges. ∎

In numbers this simple choice gains 0.0105/l² per mode at large l ([script](referee-2-state.py)). The optimum, (ln l)/8l², is a WKB estimate of mine that agrees with the blind agent's numbers. It isn't proved.

**Does fixing the volume as an operator hide anything?** No, at this order:

- A₁ and V₁ are sphere averages of first-order fields with l ≥ 2, so they vanish as operators. Area and volume fluctuate only at the order of Q̂ itself. There's no ⟨δA δA⟩ term from first-order area.
- The l = 0 radius shift that keeps V fixed is second order, and A − (2/R)V is stationary under it.
- For even modes the edge moves by an operator linear in the field. Its square is already in Q̂, and is what makes metric data give K. Its effect on S_out is of order G. The state in Theorem 2 has only odd modes, so none of this matters.
- UΩ needn't be round. The argument never uses it.

**What is assumed, not proved:** S_gen = ⟨A⟩/4G + S_out with no extra term for area fluctuations, linearised gravity, and G → 0 before L → ∞.

## 3. Replacing the volume (M2)

**Theorem A, corrected.** Replace V by F, and choose the edge by any rule. Suppose F and the rule depend only on the intrinsic geometry of the slice, are differentiable at flat space, and give −δA|_F = 2π∫βρ for every static ρ ≥ 0. Then on odd K_ij data Q − K = X := (N/2R)∫P². *Proof.* With h = 0, −δA|_F is linear in h₂. It is fixed by matter on every solution of R₁[k] = 4πρ, and h₂ solves it with 4πρ = K_ijK_ij ≥ 0. So Q = ½∫βK_ijK_ij. Moving the edge in time at second order changes nothing, because flat time slices have no extrinsic curvature. ∎ Without the condition on the edge rule the statement fails: a rule could use K_ijK^ij to move the edge.

**Theorem B** as printed is right. The term ∮D^A X^B D_(A X_B) carries no pole at μ = 0, and that is the only place it could have slipped. Two points to add: take F = rP with compact support in (0,R), so that weights singular at the edge or centre don't matter; and use a stretch where F is constant for the last step. But it covers only quadratic terms with finitely many derivatives. The following covers everything local.

**Theorem 3 (no local replacement on the slice).** Let F be as in Theorem A, plus any functional B[K] that is *local*: B[K₁ + K₂] = B[K₁] + B[K₂] whenever K₁ and K₂ have disjoint supports. B needn't be quadratic, may have infinitely many derivatives, and may have any weight, even a singular or lopsided one. Then Q ≠ K for some odd K_ij wave.

*Proof.* Q = K would need B = −X on all odd data. We show that X isn't additive.

Every odd TT tensor comes from a potential Ψ(r,Ω): K_rA = ε_A^B∂_B(Δ+2)Ψ/r², K_AB = −2D_(A ε_B)^C∂_C∂_rΨ. Then rP_l = −μΨ_l, and X = (1/R)∫(dr/r²)∮ΨΔ(Δ+2)Ψ. The key is that K_ij can vanish where Ψ doesn't.

- Ψ₁ = g₁(r)ψ(θ). Take ψ = Q₁(cos θ) = ½cos θ ln[(1+cos θ)/(1−cos θ)] − 1 for θ₀ < θ < π − θ₀, smoothed off near the poles. g₁ is a bump equal to 1 on an interval I.
- Ψ₂ = g₂(r)χ(θ)cos θ, with g₂ ≥ 0 supported in I, and χ falling from 1 to 0 between θ₁ and θ₂, where θ₀ < θ₁ < θ₂ < π − θ₀.

(Δ+2)Q₁ = 0, so K₁ vanishes for r in I and θ₀ < θ < π − θ₀. Also (Δ+2)cos θ = 0 and ε∂cos θ is a rotation, so K₂ vanishes unless θ₁ ≤ θ ≤ θ₂. K₂ is a ring that sits in the hole of K₁, and the supports are disjoint. The cross term in X is (2/R)∫dr g₂/r² × ∮Q₁Δ(Δ+2)(χcos θ). Move Δ across, using ΔQ₁ = −2Q₁. Then Green's formula and (1−x²)(P₁Q₁′ − Q₁P₁′) = 1 give ∮ = −2 × (−2π) = 4π. So the cross term is (8π/R)∫g₂dr/r² > 0. ∎

[Numerically](referee-2-linking.py) the sum over l gives 4π to nine digits for three different shapes. It doesn't depend on the shapes: the two rings are *linked*. So the obstruction is topological. Any curvature term is covered: with h = 0, every local function of the Weyl tensor on the slice is a local function of K_ij and its derivatives.

**What escapes.** Functions that multiply integrals together, such as (∫w^ijK_ij)², aren't additive. A rotation-invariant function of finitely many local integrals is still excluded, because each integral vanishes at first order for l ≥ 2. Nonlocal terms escape, trivially (V plus X). **So do spacetime integrals over the diamond, and one of them works.**

**Theorem 4 (fixed four-volume, odd waves).** Let the ball's edge be the edge of a causal diamond with two tips, and fix the diamond's four-volume V₄ (the time between the tips then adjusts). In D = 4:

(a) for first-order matter, −δA|_V₄ = 2π∫βT_tt − (π/R²)∫_D ψT, with T the trace and ψ = ½((R−|t|)² − r²). So the rule gives K whenever T = 0;

(b) for odd waves, −δA|_V₄ = K exactly, for every l and any mixture of metric and K_ij data.

*Proof.* (a) Use coordinates in which both cones stay put. In each half ∂_a∂_bψ = −η_ab, and ψ = 0 on the cone. Integrating ψR₁[k] by parts, the cone term is k(∂ψ,∂ψ) = 0, and the two slice terms add. The result is 6δV₄ = 4RδV + ∫_DψR₁. Put this into (1), δA − (2/R)δV = −2π∫βT_tt, with R₁ = −2πT.

(b) By a rotation-type gauge change, write the metric as g = ĝ_ab dx^a dx^b + r̂²Ω_AB(dx^A + 𝒜_aX^A dx^a)(dx^B + 𝒜_bX^B dx^b), with 𝒜_t = −(2/μ)(rP)′/r², 𝒜_r = −(2/μ)Ṗ/r. Four exact facts: g^ab = ĝ^ab, so the cones are ĝ's own light rays; √−g = √−ĝ r̂²; the edge has area 4πr̂²; and 𝒜 = 0 at the centre. So A and V₄ are those of the round metric (ĝ, r̂). At second order this obeys Einstein's equations with an effective source, read off from the reduced action (1/4π)∫L₂:

- L₂ = N[μP²/r² + (P′ + P/r)² − Ṗ²],
- 4πr²T_tt = (N/4π)[μP²/r² + (P′ + P/r)² + Ṗ²], and 4πr²T = L₂/2π.

The first term in (a) is therefore K + (N/2R)∫P² (Theorem 1 again, both kinds of data at once). For the second, the wave equation gives L₂ = N[½(∂_r² − ∂_t²)P² + (P²/r)′]. Integrate against ψ. The first piece gives −∫_DP² + R∫P²dr at t = 0, and the second +∫_DP². So ∫_DψL₂ = NR∫P²dr, and −(1/2R²)∫_DψL₂ = −(N/2R)∫P². This cancels the mismatch. Different modes don't mix, because only the round average matters. ∎

The [script](referee-2-diamond.py) checks each link: the averaged second-order curvature against T_tt and T for exact l = 2 and 3 waves, the first-order identity, and the last integral with l symbolic.

Consequences, for the odd sector: with V₄ fixed, ΔS_gen = −S_rel ≤ 0, so the vacuum *is* the maximum, and Theorems 2, 7 and 8 don't apply. It isn't a cure for everything: a minimally coupled massless scalar still misses, by −(2π/R²)∫_DΦ². Even waves are the gaps agent's result, and need a fresh referee.

**One no-go does survive for spacetime terms.** V + a∫_D(Weyl)², with constant a, fails already for tiny balls. There ∫_D(Weyl)² ∝ E² − B², but the slice rule misses by B² alone.

## 4. Theorem C: light cones, every l

**Lemma.** For an odd wave with v = ∂_t + ∂_r, the trace-free part of R_vAvB is −(2/μ)v²(rP)D_(A X_B).

*Proof.* R_tAtB = −½ḧ_AB gives −(2/μ)(rṖ)′. In vacuum the trace-free part of R_rArB is the same. The mixed part comes from curl K_ij, an even tensor with radial function ±λP, whose trace-free part (section 1) is (2/μ)[(rP′)′ − λP/2r]. Now v²(rP) = 2(rṖ)′ + 2(rP′)′ − λP/r, by the wave equation. So the sum is −(2/μ)v²(rP), or the same with v replaced by ∂_t − ∂_r if the sign were opposite. A purely outgoing wave has vP = 0, and its R_vAvB has no leading part, which picks v. ∎ Checked with l symbolic ([script](referee-2-cone.py)).

**Theorem 5.** Take the cone from the bottom tip, u its distance parameter, w = u − u²/R. For any functional of the cone's areas as a function of u that gives 2π∫wT_uu for every T_uu, odd waves give Q − K = N∫₀ᴿ(P²/u)du > 0, that is 2π∫φ²/u du.

*Proof.* Let the metric across the cone be u²(Ω + s_AB). R_uAuB = −½(u²s′)′. The Lemma and regularity at the tip give u²s′ = (4/μ)(uP)′D_(A X_B). So u²∮σ² = ¼u²∮|s′|² = N(P′ + P/u)². First-order expansion vanishes for odd waves, so Raychaudhuri's equation contains only 8πGT_uu + σ², and Q = N∫w(P′ + P/u)². The vacuum's K is N∫wP′², by carrying the radial conformal current from the slice to the cone. Finally w(P′ + P/u)² = wP′² + P²/u + (wP²/u)′, and the last term vanishes at both ends. ∎

This also confirms 56/15 against 10/3 for the cut at fixed distance, where the weight is R²w, not u²w. It doesn't clash with Theorem 4: V₄ isn't a function of one cone's areas.

## 5. The state

**Lemma 5 (bounds for every l ≥ 2).** Let f ≥ 0 be smooth, supported in [0,1], ∫f² = 1, and f_l(s) = f(s − ln 2l). Put y = s − ln 2l.

- On 0 ≤ y ≤ 1: λ/sinh²s + V + 1 ≤ 4 and lV ≥ 0.3. (The worst case is l = 2.)
- (A+1)⁻¹ and (A+V+1)⁻¹ have positive kernels, no smaller there than that of G_D = (−∂² + 4)⁻¹ on [0,1] with Dirichlet ends. (Lowering the potential or enlarging the interval only raises the kernel.)
- C = (1/2π)Σ_n(A+n²)⁻¹. Keeping n = ±1, (Vf_l, Cf_l) ≥ (0.3/πl)(f, G_Df).
- C ≤ ¼ + (¼ + 1/2π)A⁻¹. For y ≤ 1, λ/sinh²s ≥ e⁻². So A⁻¹ ≤ (−∂² + e⁻²θ(1−y))⁻¹ on the whole line, whose kernel is bounded on the window. So (f_l, Cf_l) ≤ v*, the same for every l. The same holds on any fixed enlarged window. (f_l,Af_l) and ‖Bf_l‖ are bounded too, since the potentials are. ∎

**Lemma 6 (one l at a time, or finitely many, the state is normal).** *Proof.* Purify both thermal states by doubling. In the combinations φ ± φ′ the purified states have Γ₊ = coth(πa/2)/2a = (1/π)Σ_{k even}(A+k²)⁻¹ and Γ₋ = tanh(πa/2)/2a = (1/π)Σ_{k odd}(A+k²)⁻¹, and momentum covariance 1/4Γ. By Shale's theorem they are equivalent if X − X*⁻¹ is Hilbert-Schmidt, X = Γ_A^½Γ_B^(−½). It equals (1/π)Σ_kΓ_A^(−½)(A+k²)⁻¹V(B+k²)⁻¹Γ_B^(−½). For k ≠ 0 the outer factors, each with half a resolvent, are O(|k|^(−½)). The middle has norm² at most ∫∫VV′G_k² ≤ ∫V²/4|k|³. So the terms are O(|k|^(−5/2)), and they sum. For k = 0, G₀(s,s′) ≤ min(s,s′) and V decays like e^(−s). ∎

I haven't shown that these states have finite energy across the edge, as referee 1 claimed. Theorem 2 avoids the need.

**Theorem 7 (Theorem D).** The quasifree thermal state ω_Q of Q̂ is disjoint from the vacuum's folium, on the odd modes of the ball. So no density matrix on the vacuum's Hilbert space restricts to it.

*Proof.* The operators φ_lm(f_l) commute. In both states they are independent centred Gaussians, because both states are quasifree and rotation-invariant, and each l has one radial operator for all m. The variance falls, from ω to ω_Q, by (f_l,(C_A − C_B)f_l) ≥ (1/π)((A+1)⁻¹f_l, V(B+1)⁻¹f_l) ≥ (0.3/πl)‖G_Df‖². With variance at most v*, the relative drop is δ_l ≥ c/l for *every* l ≥ 2. The Hellinger overlap of two centred Gaussians with variance ratio 1 − δ satisfies −ln H = ½[ln(1 − δ/2) − ½ln(1 − δ)] ≥ δ²/16. So the product of overlaps is at most exp(−Σ(2l+1)c²/16l²) = 0, and by Kakutani the two product measures are mutually singular.

Bounded functions of these fields generate a commutative algebra 𝒩 inside M. A state normal in the vacuum representation gives a measure on 𝒩 absolutely continuous with respect to the vacuum's. If ω_Q dominated a positive multiple of some normal state, that state's measure would be absolutely continuous with respect to two mutually singular measures, so it would be zero. A density matrix on the whole Hilbert space restricts to a normal state on M, so it can't agree with ω_Q. ∎

Referee 1's use of Fatou's lemma wasn't wrong, but it needed pointwise convergence of the kernels and a finite, non-zero limit variance, and neither was shown. The bounds above need no limit.

**Theorem 8 (the flow).** Let σ_t be the flow of Q̂ on the Weyl algebra 𝔄 of the odd modes (test functions supported inside the ball, finitely many modes). There's a t₀ > 0 such that for 0 < |t| < t₀ the state ω∘σ_t is disjoint from the vacuum's folium. So σ_t doesn't extend to an automorphism of the ball's von Neumann algebra M. No unitaries implement it, and it isn't the modular flow of any normal state or weight on M.

*Proof.* Set u = cos(t√B)f_l and w = sin(t√B)B^(−½)f_l. Then φ_t(f_l) = φ(u) + π(w), with vacuum variance F(t) = (u,Cu) + (w,ACw). Since u̇ = −Bw and ẇ = u, the A terms cancel, leaving the exact identity

**F(t) = F(0) − 2∫₀ᵗ(Vw, Cu)dτ.**  (4)

Signals move at speed 1 in s, so for |t| ≤ 1 everything stays in −1 ≤ y ≤ 2, which lies inside s > 0 for l ≥ 2. There V ≤ e/l, and C is bounded uniformly in l. Also ‖u − f_l‖ ≤ ½τ²‖Bf_l‖ and ‖w − τf_l‖ ≤ τ³‖Bf_l‖/6. So (Vw,Cu) = τ(Vf_l,Cf_l) + O(τ³/l), uniformly. By Lemma 5, F(0) − F(t) ≥ (c₁t² − c₄t⁴)/l. Hence for small t ≠ 0 the relative drop is at least c(t)/l for every l ≥ 2. The fields φ_lm(f_l) are independent Gaussians in ω and in ω∘σ_t. The rest is the proof of Theorem 7.

If σ_t extended to an automorphism of M, ω∘σ_t would be normal, which it isn't. The times at which σ_t does extend form a subgroup of ℝ that misses (0,t₀), so it's discrete, and there's no one-parameter group. The modular flow of a faithful normal state or weight acts on M for all t. ∎

Identity (4) holds numerically to 13 digits. At large l, l × (drop)/t² tends to 0.60 at t = 0.1 ([script](referee-2-state.py)).

**Same argument, opposite sign:** a minimally coupled massless scalar in D ≥ 4, with the flow of ∫βT_tt, for l ≥ 2. V becomes −V. The number of modes grows at least like l, so the sum diverges. Anyone using a "boost-like" state for that field on a slice is affected. I haven't searched for whether this is known.

**Scope.** The theorems are about our Q̂ (stationary edge, slice volume fixed). They say nothing about the cone, or about V₄ fixed, where the odd part of Q̂ is just K̂.

## What to change

1. The headline and README. Say "with the volume of the *slice* held fixed". Say that holding the diamond's four-volume fixed removes the mismatch for odd waves, and that the even case rests on gaps.md, which nobody has refereed.
2. Replace Theorem B by Theorem 3, and drop "so no local replacement exists" unless "on the slice" is next to it.
3. State the identity as in Theorem 1c.
4. Replace the "no maximum" paragraph by Theorem 2(c), with the limit G → 0 stated.
5. Remove "The clock changes nothing", or add the cutoff.
6. Move the flow from NUMERICAL to PROVED, unrefereed.

## Still open

- Q with V₄ fixed for even waves, refereed.
- Why the four-volume works. A covariant argument, like Theorem 1c but with weight 1 for h, should do all modes at once. I don't have one.
- Whether the slice-volume operator is the one meant in 2306.01837.
- Whether σ_t fails for *every* t ≠ 0. Only small t is proved.
- A search for Theorems 3, 4 and 8. I made none, so nothing here is a claim of priority.

**Scripts:** [D = 4 and any-D algebra](referee-2-algebra.py) (two minutes), [even waves in any D](referee-2-scalar.py), [the identity in any gauge](referee-2-identity.py), [linked rings](referee-2-linking.py), [the four-volume](referee-2-diamond.py), [the cone](referee-2-cone.py), [the state and the flow](referee-2-state.py) (90 seconds). The rest take seconds.
