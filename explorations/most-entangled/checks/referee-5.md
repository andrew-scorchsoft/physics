# Referee 5: the second referee's own proofs

**28 December 2026.** One hostile referee (an AI agent). It read [referee-2.md](referee-2.md), so this isn't a blind check. Every step below was worked through again by hand, then tested with new scripts that don't reuse the old ones. No specialist has read any of it. **Extras A, B and C are new here, so nobody has checked them.**

## Verdict

**All five groups of proofs hold. I found no false theorem and no wrong formula. Some statements need tightening before they go in a paper.**

What's wrong or loose, most important first:

1. **"No upper bound" says less than it sounds.** It's a statement about the leading term, with the number of waves fixed first and G → 0 afterwards. For any actual value of G nothing is proved. What's proved is growth of at least c ln L. The ⅛(ln L)² figure is an estimate.
2. **"The" thermal state isn't unique as written** (Theorem 7). For each wave there's a family of them, which differ by a static classical wave. The proof uses only the field, and such a wave could hide the effect in the one quantity it tests. Test the momentum as well and the gap closes (Extra B).
3. **Theorem 3's class needs stating more carefully.** The electric curvature contains the second-order metric, which depends on K_ij nonlocally. So the line "every local function of the Weyl tensor on the slice is a local function of K_ij and its derivatives" is wrong at second order. The conclusion survives, because that part counts as intrinsic geometry and Theorem A deals with it.
4. **"The two rings are linked" is loose.** One field is a ring. The other fills the walls of a ring-shaped cavity around it. The wall contains a closed loop that links the ring.
5. **Missing one-line reasons** in Theorem 7: why normal states give absolutely continuous measures, and why "not disjoint" gives a dominated state. Both are standard, and given below.
6. **The missing state is a statement about infinitely many waves.** The effect grows only like a logarithm of the cutoff, and slowly. With a cutoff at the Planck length the state exists. A paper should say so.

| Result | Ruling |
| --- | --- |
| Theorem 1, odd waves, both kinds of data | **PROVED** |
| Theorem 1, even waves, both kinds of data | **PROVED** |
| Theorem 1c, the identity in any gauge | **PROVED**. The coefficients come from exact arithmetic, now done twice |
| Theorem 2(a), (b): squeezed states | **PROVED**, given the assumptions listed below |
| Theorem 2(c): no upper bound at this order | **PROVED AFTER FIXING** (wording, order of limits) |
| Theorem A, as corrected in referee-2.md | **PROVED** |
| Theorem 3: nothing local on the slice works | **PROVED AFTER FIXING** (say what the class is). It can be made stronger (Extra A) |
| Theorem 4: fixed four-volume, odd waves | **PROVED**, D = 4 |
| Lemma 5: bounds for every l | **PROVED** |
| Lemma 6: finitely many l are harmless | **PROVED** |
| Theorem 7: the thermal state is missing | **PROVED AFTER FIXING** (uniqueness, two short reasons) |
| Theorem 8: the flow fails for small t | **PROVED**. It looks true for every t ≠ 0 (Extra C) |
| The same flow result for a minimally coupled scalar | **PROVED AFTER FIXING**: needs D ≥ 4 and one line on positivity |

I didn't check the light cone (Theorem 5 of referee-2.md), the D > 4 table, or the remark about ∫(Weyl)².

## 1. The mismatch

I redid every line: the first-order constraint identity (1), Lemma 1, both edge shifts, the norms of both tensors, equation (3) and the completed square. All are right. So is "no cross terms": time reversal forbids products of h and K_ij, and rotations and parity forbid the rest.

[A new script](referee-5-forms.py) starts from the tensor components, not the reduced formulas. It uses pairs of powers r^a, r^b with a, b and l all symbolic, which covers every power series. All four rows of the table come out exactly.

**The setup itself.** Everything rests on empty space being thermal, wave by wave, for A = −∂_s² + λ/sinh²s. I tested that against the flat-space formula ⟨φ(r)φ(r′)⟩ = Q_l((r² + r′²)/2rr′)/2π. They agree to better than one part in 20,000 for l = 2, 5 and 12 ([script](referee-5-state.py)). The far end of the grid has to be left free. A clamped end causes a 3% error through the slowest waves, and the older script has that, so its numbers are slightly low.

**Theorem 1c.** Part (ii) of its proof is right by hand. Six exact cases, with both parities, both kinds of data and random polynomial gauge changes in space and time, satisfy it exactly ([script](referee-5-identity.py)). Leaving out the two extra terms fails every time.

## 2. Squeezed states

**(a)** A quicker reason that U belongs to the ball: φ(f) and π(f) generate one ordinary oscillator's algebra inside M, and U lies in it. Araki's relative modular operator does reduce to Δ_Ω, so S_rel = Δ⟨K̂⟩ and ΔS_out = 0 exactly.

**(b)** Right. I also changed the covariance matrix on a grid and took the trace directly. The two agree at every l.

**(c)** Right. (Vf,Cf) > 0 because C is a sum of positive kernels. The bounds hold for all l, so η = −c₂/l gains at least c₃/l² per wave, and there are 2l + 1 waves. This simple choice gains 0.0106/l² per wave at large l.

The (ln l)/8l² estimate has a two-line reason. Where the waves are short, V shifts the energy by −V²/(16πm²) per unit s, with m = l/sinh s. Times 2π this is close to 1/(8l²) per unit s, over a stretch of length ln l. That's an estimate, not a proof.

**What the theorem assumes:** the usual formula S_gen = A/4G + S_out, linearised gravity, and the leading term as G → 0. It covers odd waves only. That's enough, because the even ones stay in the vacuum.

> **Corrected statement (Theorem 2).** Let f be smooth, supported strictly inside the ball, and squeeze one odd wave by U = e^{iεG}. Then the entropy of the fields in the ball doesn't change, and at fixed slice volume the generalised entropy rises at first order in ε for one sign of ε. For every number M there is a normalised state, with finitely many waves excited, whose generalised entropy exceeds the vacuum's by more than M at order G⁰. So the leading-order entropy at fixed slice volume has no upper bound. Exciting waves up to l = L gains at least c ln L. We prove nothing about fixed G.

## 3. Nothing local on the slice can replace volume

**Do the fields exist? Yes, and they're smooth.** Ψ₁ and Ψ₂ are smooth with compact support in 0 < r < R, and any such Ψ gives a smooth, divergence-free, trace-free K_ij. The l = 0 and 1 parts of Ψ drop out. The supports are a positive distance apart. They're also exact data for full general relativity, not just the linear theory. For any such K̃_ij, the metric φ⁴δ_ij with K_ij = φ⁻²K̃_ij solves both constraints once ∇²φ = −⅛|K̃|²φ⁻⁷, which has a solution (the standard conformal method).

**Is the cross term non-zero? Yes.** By hand, ∮Q₁Δ(Δ+2)(χcos θ) = 4π, whatever the shapes. Starting from K_ij on a sphere and adding up l, I get the expected 8π to nine digits for two shapes ([script](referee-5-rings.py)). Two rings side by side on the same axis, *not* linked, give zero. That supports calling the obstruction topological.

**What X is.** X = (1/R)∫dr r⁶∮B_rr[Δ(Δ+2)]⁻¹B_rr, with B_rr the radial magnetic curvature. So it's nonlocal only along each sphere.

**My attempts at a counterexample**

| Attempt | Outcome |
| --- | --- |
| Use the electric curvature E_ij | Excluded. Its R_ij part is intrinsic geometry, covered by Theorem A. The rest is local in K_ij |
| Let the edge rule depend on K_ij at the edge | Excluded. The rings can sit well inside, where the edge sees nothing |
| Any nonlocal function of the slice's *metric* | Excluded. For odd K_ij data it enters only through R = K_ijK^ij |
| Multiply a few integrals together, such as (∫w^ij K_ij)² | Excluded by Extra A. referee-2.md lists this as an escape |
| An infinite sum of such products | **Escapes.** That's a genuinely nonlocal functional, and X is one |
| Drop the condition that matter works | **Escapes.** Then there's nothing to fix |
| Spacetime integrals over the diamond | **Escapes**, and Theorem 4 uses it |

**Extra A (unchecked).** *Adding any twice-differentiable function of finitely many local integrals doesn't help either.* At second order such a function gives an additive part plus a quadratic form of rank at most M. Take J > M separate intervals I_j. Let g₁ equal a_j on I_j, and let g₂ = Σb_jg^(j) with g^(j) ≥ 0 supported in I_j. The supports stay disjoint, and the cross term is (8π/R)Σa_jb_j∫g^(j)dr/r². That has rank J, so no form of rank M can match it.

> **Corrected statement (Theorem 3).** Let 𝓕[g, K] be a functional on the slice, and choose the edge by a rule that depends only on the slice's intrinsic geometry. Suppose that (i) when K_ij = 0, fixing 𝓕 gives −δA = 2π∫βρ at first order for every energy density ρ ≥ 0, and (ii) for flat g, the part of 𝓕 that depends on K_ij is additive: its value on K₁ + K₂ is the sum of its values on K₁ and K₂ whenever their supports are a positive distance apart. Then Q ≠ K for some smooth, compactly supported odd wave. In fact it fails for at least one of K₁, K₂ and K₁ + K₂ above. Condition (ii) holds for every integral of a local function of K_ij and any number of its derivatives, with any weight.

## 4. Fixed four-volume, odd waves

**(a)** With ψ as given, ∂_a∂_bψ = −η_ab off the slice, plus −2Rδ(t) in the tt entry. This gives ∫_DψR₁ = 6δV₄ − 4RδV. The cone terms vanish as claimed. The multiplier 3/R² is the one that makes the round edge stationary.

**(b)** Every link holds:

- The cones, edge area and four-volume of the full metric are those of the round part, exactly.
- The reduced action is −¼λr⁴F² − ½λμr²𝒜². It gives the right wave equation and the stated L₂, T_tt and T. For K_ij data 4πρ agrees with K_ijK^ij, which fixes the overall size independently.
- The last integral is NR∫P²dr, which cancels the mismatch exactly.

Two things to say out loud. The non-round second-order parts of the metric drop out of A and V₄ because they enter linearly. And odd waves can't move the edge, so the diamond with two tips and the domain of dependence of the ball are the same here.

> **Corrected statement (Theorem 4).** In D = 4, let the ball's edge be the edge of a causal diamond, held at fixed four-volume, the time between its tips being free. For odd gravitational waves of every l, with any initial data, the second-order area deficit is exactly the vacuum's modular Hamiltonian: −δA/4G = K.

This proof doesn't cover even waves.

## 5. The missing state and the failing flow

**Is the state well defined, wave by wave? Yes.**

- *Self-adjoint.* A has λ/s² at the centre with λ ≥ 6 > ¾, so it needs no boundary condition there, or at the edge. V lies between 0 and ½, so B = A + V has the same domain.
- *Bounded below.* B ≥ A ≥ 0 with no zero mode. The one-sided Q̂ isn't an operator on Hilbert space, and neither is K̂, but the proofs only use Q̂ as a quadratic form, its flow and its thermal state.
- *Thermal covariance.* coth(π√B)/2√B is finite on test functions, because the kernel of B⁻¹ is at most min(s, s′).

**Lemma 5** is right. For the test function used here the guaranteed constants are c₁ = 0.0067 and c = 0.00046. The true ones are about 0.17 and 0.31, so there's plenty of room. **Lemma 6** is right too: the terms fall like |k|^(−5/2), and k = 0 is finite.

**Theorem 7, the two missing reasons.** *(i)* The vacuum vector is separating for M (Reeh-Schlieder). So a projection made from the commuting fields that has zero vacuum probability is zero, and every normal state's measure is absolutely continuous with respect to the vacuum's. *(ii)* If ω_Q weren't disjoint from the vacuum's folium, some central projection z ≠ 0 in its own representation would give a part normal to the vacuum. The part ω_Q(z·) is dominated by ω_Q, and it's non-zero because the state's vector is cyclic. With these, Kakutani's theorem gives the contradiction as written. The overlap bound δ²/16 is right.

**Extra B (unchecked): every quasifree thermal state, not just one.** Let two quasifree thermal states of the same flow differ by D(z,z′) in their two-point functions. As a function of time D is entire, periodic in imaginary time and bounded, so it's constant. Hence it comes from a static solution of Bu₀ = 0: it adds κu₀(s)u₀(s′) to ⟨φφ⟩ and nothing to ⟨ππ⟩. So use π(f_l). Its variance is (f, BC_Bf) with BC_B = (1/2π)Σ_n[1 − n²(B+n²)⁻¹], which *rises* by at least (0.3/πl)‖G_Df‖², the bound used for the drop. (f_l,AC_Af_l) is bounded for all l, so Kakutani applies as before. On the grid the relative rise tends to 0.050/l.

**Theorem 8.** Identity (4) is right: the A terms cancel because C commutes with A. The error terms are uniform in l. For |t| ≤ 1 the waves stay at s ≥ ln 4 − 1 > 0. The group argument is right too: automorphisms of M are automatically normal, and the times that extend form a subgroup.

**Extra C (unchecked): it fails for every t ≠ 0.** Put y = s − ln 2l and let l → ∞. Then A → A₀ = −∂² + e^(−2y) and lV → V₀ = e^(−y). For fixed data z = (f,g), with u and w evolving under A₀, l × (change in variance) → D_t(z) = −2∫₀ᵗ(V₀w, C₀u). With R_n = (A₀+n²)⁻¹, set

E(z) = (1/2π)Σ_n[n²(R_ng, V₀R_ng) − (R_nf, V₀R_nf)].

Differentiating gives D_t(z) = E(z) − E(z_t). As t → ∞ the waves disperse and E(z_t) → 0. If D_t₁ vanished for all z, then so would every D_{nt₁}, and E(z) = lim E(z_{nt₁}) = 0. But E(f,0) < 0. So some z has D_t₁(z) ≠ 0, its relative change is at least c/l for large l, and Kakutani applies. On the grid the change times l stays at −0.27 to −0.31 for t from 1 to 10. It settles at the thermal state's own value, as it should.

**The scalar.** Here B = A − (n/2)V, which is still ≥ 0 because it comes from ∫βT_tt. Identity (4) then gives a rise, not a drop. The number of waves with a given l grows like l^(D−3), so the sum diverges for D ≥ 4. In D = 3 it converges, and this argument says nothing.

**How big is the effect?** Small. For one test function per wave, the overlap falls only like L^(−0.012). With L near 10³⁵ that's about 0.4. The theorem is about infinitely many waves, not about a visible failure at the Planck scale.

> **Corrected statement (Theorem 7).** Let M be the algebra of odd gravitons in a flat ball in D = 4, and Q̂ the area operator at fixed slice volume with the stationary edge. The thermal quasifree state of Q̂ exists for each wave, and is normal in the vacuum's representation if only finitely many l are kept. With every l kept, it's disjoint from every normal state of M. So no density matrix on the vacuum's Hilbert space agrees with it on the ball.

(With Extra B, this holds for every quasifree thermal state.)

> **Corrected statement (Theorem 8).** There's a t₀ > 0 such that the flow of Q̂ doesn't extend to an automorphism of M for any 0 < |t| < t₀. So it isn't the modular flow of any faithful normal state or weight on M.

(With Extra C, this holds for every t ≠ 0.)

## Safe to state, and how strongly

"Proved" here means a written proof, plus one AI referee who isn't its author. No specialist has checked any of it.

- **Theorem 1, the mismatch for every l and both parities:** proved.
- **Theorem 1c, the identity:** proved, with its two extra terms.
- **Theorem 2, squeezing raises the entropy at fixed slice volume:** proved within linearised gravity and the usual entropy formula.
- **Theorem 2, no upper bound:** proved for the leading order in G only, growing at least like ln L. The ⅛(ln L)² rate and "800 units for a metre" are estimates.
- **Theorem 3, no local replacement on the slice:** proved for the class in the corrected statement. Always say "on the slice".
- **Theorem 4, fixed four-volume gives K:** proved for odd waves in D = 4. This says nothing about even waves.
- **Theorem 7, the thermal state is missing:** proved for odd waves at fixed slice volume, with every l kept.
- **Theorem 8, the flow fails:** proved for small t.
- **The scalar's flow fails:** proved for D ≥ 4.
- **Extras A, B and C:** a proof is written, unrefereed. Leave them out, or label them that way.

**What this doesn't show:** whether any of it is already known. I made no search.

**Scripts:** [the four rows](referee-5-forms.py) (20 seconds), [the identity](referee-5-identity.py), [the rings](referee-5-rings.py), [states and flow](referee-5-state.py) (30 seconds). The others take seconds.
