# Referee 1: logic, definitions, every l, the state, novelty

**28 December 2026.** One hostile referee (an AI agent). It read the scout's notes and scripts, so this isn't a blind check. No specialist has read any of it, and nobody has checked the proofs below.

## Verdict

**The claim survives, and gets stronger. One of the scout's numbers is wrong, one argument needs replacing, and the result is less of a surprise than it sounds.**

What's wrong:

1. **The relative entropy in A.md, point 6, is wrong.** The script drops the zero-point energy from log Z. Done properly, the gap per odd mode is not 1/(8l²). It's about (0.13 ln l + 0.07)/l², so the total grows like 0.13 (ln l)², not ¼ ln l. Up to l = 200 it's about 4.4 units, not 1. (The [blind agent](blind.md) found the same slip on its own.)
2. **A diverging relative entropy doesn't show that the state is missing.** A state can sit in the same Hilbert space and still have infinite relative entropy. The conclusion is right, but it needs the different proof in section 4.
3. **"Gravitons aren't conformal" is a poor explanation in four dimensions.** Casini and Saba (2612.09766, sec 5) write: "The free graviton in d = 4 (a free massless model of the curvature field R_αβγδ) is CI", meaning conformally invariant. The vacuum's K is the conformal one. It's the *area* that breaks the symmetry between the electric and magnetic halves.
4. **Jacobson had already set gravitons aside for tiny balls.** 1505.04753 says that when the ball is much smaller than the wavelength, "they have no gauge-invariant meaning in the diamond", and that "it would be double counting to include any graviton energy". So this result doesn't touch his derivation of Einstein's equations. It bears on the claim of a true *maximum*, and on balls of finite size.

| Test | Ruling | Status |
| --- | --- | --- |
| M1 the mismatch | Survives. It holds for every l, and for odd waves there's no choice of coordinates to blame. The blind agent's formula, opened after this file was written, agrees | PROVED (section 3), unrefereed |
| M2 the ball | Survives for every choice below but one, which is undecided | PROVED for whole classes of choice; GAP for the diamond fixed by its two tips |
| M3 the logic | Survives. An explicit, normalisable, local state does it. There is no maximum at all: the entropy is unbounded above | PROVED within linearised gravity, given the usual formula for the generalised entropy |
| M4 every l | Survives, both parities | PROVED, D = 4 |
| M5 already known | Not found. The words "the vacuum isn't the thermal state" are in two papers, and one small-ball number is in a third | We found no earlier example of the formula. Searched 28 December 2026 |

## Set-up

D = 4, flat ball of radius R, β = (R² − r²)/2R. The wave has metric part h and rate of change K_ij, both transverse and traceless. Units 4G = 1, with a common factor 2π left out of both Q and K. For each (l, m, parity), λ = l(l+1), μ = λ − 2 = (l−1)(l+2), 𝒟P = −P″ + λP/r². N is a positive number for each mode: for odd waves N = 2λ/μ, for even waves N = 2/(λμ), times ∮Y².

## 1. Logic (M3): PROVED within linearised gravity

**Fixing the second-order part.** Take a second-order metric h₂ on the slice. The constraint is R[g] = K_ij K^ij. For any h₂, since ∂_i∂_jβ = −δ_ij/R, β = 0 and ∂_rβ = −1 at the edge,

∫ β R₁[h₂] = −2 (A₁[h₂] − (2/R) V₁[h₂]).

So h₂ drops out of A − (2/R)V, and what's left is quadratic in the first-order wave:

Q = ½∫β K_ij K^ij − ½∫β R₂[h,h] − A₂[h,h] + (2/R)V₂[h,h] − (gain from moving the edge to its stationary place).

The volume can be held fixed as an operator statement by a second-order change of radius. The choice of h₂ and of second-order coordinates doesn't matter.

**The state.** Let S_gen = ⟨A⟩/4G + S_out. Write Q̂ for the operator, and K̂ for the vacuum's modular Hamiltonian. Take an odd mode with radial field φ (φ = P for the K_ij data) and its momentum π. Pick a smooth f supported strictly inside the ball, and squeeze:

U = exp(iεG), G = ½(φ(f)π(f) + π(f)φ(f)), so φ(x) → φ(x) + ε f(x) φ(f) + O(ε²), up to the sign of ε.

- U is a unitary built from fields strictly inside the ball. So **S_out doesn't change at all**, whatever factorisation, centre or edge modes are used, and nothing at the edge is touched.
- The first law gives d⟨K̂⟩/dε = 0 at ε = 0.
- Therefore dS_gen/dε = −d⟨Q̂ − K̂⟩/dε. For odd waves Q̂ − K̂ = c∫φ² dr with c > 0 (section 3), so dS_gen/dε = −2c ⟨φ(f)²⟩ ≠ 0. One sign of ε **raises the total entropy at first order**. The loss at second order can't cancel it for small ε.

**Constraints.** The state has ⟨h⟩ = 0. It contains only pairs of gravitons with l ≥ 2, summed over m to be round, so its linear charges (l = 0, 1) are zero. φ is gauge invariant. Flat space with infinity isn't closed, so there's no linearisation obstacle: the small energy shift shows up in the mass seen from outside.

**Renormalisation.** Vacuum values cancel in the difference, so the shift of G and constant edge terms drop out. Curvature-squared terms in the entropy are smaller by a factor G/R².

**Can an edge term absorb it?** No. Take a wave that vanishes near the edge. Every local edge term is zero, but ∫P² dr isn't. PROVED.

**There's no maximum at all.** Put the first N odd values of l in the thermal state of Q̂ and leave the rest in the vacuum. Each such state is normal and has finite energy. It beats the vacuum by Σ(2l+1)g_l, where g_l is that mode's relative entropy. Section 4 shows g_l is at least about 0.04/l², so the sum grows without limit. At this order, the entropy at fixed volume has no upper bound. In numbers it's tiny: about 4.4 units by l = 200.

**Observers.** With a clock, 2306.01837 (eq 5.46) has S = −S_rel(Φ‖Ψ) − S_rel(f‖f_max), where Ψ is the thermal state of the constraint flow. Leave the clock's state f alone and the squeezed state changes S by the same amount as above. The clock changes nothing. That paper itself says that "Instead of the vacuum state defining the maximal entropy state, we find that it is the KMS state associated with the boost flow".

**GAP.** Is our Q̂ exactly the graviton operator in that paper? They define theirs by £_ξ acting on h. But for a conformal vector, £_ξ doesn't take pure gauge to pure gauge: (£_ξ − 2α)£_ζη = £_[ξ,ζ]η + 2ζ(α)η. The extra trace drops out only against traceless data. They say the surface-fixing rule is a "proposal" and don't settle it. So "A4 fails" means "fails for the area operator with the stationary edge".

## 2. Definitions (M2)

**Theorem A (slice geometry). PROVED.** Suppose someone replaces V by any functional F of the intrinsic geometry of the slice, and it works for matter at first order: −δA at fixed F equals K for every energy density. Then it fails for odd K_ij waves by the same X. *Proof.* With h = 0, the constraint R = 16πGρ + K_ij K^ij shows that K_ij K^ij enters the metric exactly as ρ does. So Q = ½∫βK_ij K^ij again. Odd waves can't move the edge or the slice at first order, because those are described by scalars on the sphere. ∎

**Theorem B (local terms in K_ij). PROVED.** Adding any slice integral that is local and quadratic in K_ij, with finitely many derivatives and any rotation-symmetric weights, doesn't help. *Proof.* Put F = rP. Then K_rA = (F/r²)X_A and K_AB = (2F′/μ)D_(A X_B), with X_A the odd vector harmonic. Any such term is λ × [polynomial in λ] × (F-type products), plus (λ/μ) × [polynomial in λ] × (products of derivatives of F only). To cancel X = (λ/μR)∫F²/r² dr for all l, compare the pole at μ = 0. That would need ∫F²/r² to equal a quadratic form in F′, F″, … alone, up to edge terms. Its Euler-Lagrange expression at F = constant would be zero, but it's 2F/r². Contradiction. ∎ So **no local replacement for volume on the slice exists**. The first question in the README's "If it survives" is answered: no, for this class.

**Theorem C (light cones). PROVED** apart from one relation checked for l = 2 and 3 only. Send the past cone from the bottom tip, with u its distance parameter and w = u − u²/R. Raychaudhuri's equation contains T_uu and shear² only in the combination 8πG T_uu + σ². So any functional of areas along the cone that works for matter gives Q_cone ∝ ∫ w (φ′ + φ/u)² du, while K ∝ ∫ w φ′² du. The difference is exactly **∫φ²/u du > 0**. The relation used is S = c(s+1)/(s−1) φ on powers u^s, where S = γ_AB/u ([script](referee-1-cone.py)). It also reproduces a published number, below.

| Choice of ball | Does Q = K? | Why |
| --- | --- | --- |
| Stationary A − (2/R)V, slice of greatest volume | No | X, section 3 |
| Fixed volume, round geodesic ball | No | Odd waves see the same ball, so the same X. The metric half breaks as well (1710.07379) |
| Fixed geodesic radius | No | Theorem A. It fails for matter too: the weight is R ln(R/r), not β |
| Fixed W of 1612.04374 | No | "W reduces to the volume in the case of Einstein" gravity |
| York-time slices | No | The slice K = 0 is already the one used, and odd waves can't tilt it |
| Another vector ξ inside the ball | No | It changes the weight β, and P′² then needs w = β |
| Conformal Killing horizon or cone cuts, fitted to matter | No | Theorem C |
| Cone cut at a fixed distance from the tip | No, but it's the nearest miss | See below |
| Diamond fixed by two tips and the time between them | **GAP** | Second-order time dilation enters. 1904.01034 finds its area isn't proportional to Bel-Robinson for tiny balls, so it fails unless a further fixed quantity repairs it |
| Comparing with a deformed flat ball (1710.07379, eqs 85 to 87) | Can be tuned for tiny balls | The authors say "an independent justification" is "missing". For balls of any size, the edge argument in section 1 rules it out |

**The nearest miss.** 1904.01034 says that "only the lightcone cut construction yields an area deficit proportional to the Bel-Robinson superenergy density W". That looks like a way out, and the README must deal with it. It isn't one. The deficit is 56/15 of K for gravitons but 10/3 of K for matter with constant density and no trace, so one rule can't serve both. Our 56/15 means a deficit of 4πR⁶ × (2/225) W. Their D = 4 formula gives the same if their E², D², H² are E², 4E², 2B², which is how we read them.

## 3. Every l (M4): PROVED in D = 4

**Odd, K_ij data.** The odd tensor is K_rA = (P/r)X_A, K_AB = (2/μ)(rP)′ D_(A X_B), with ∮X² = λ and ∮|D_(A X_B)|² = λμ/2. So

r²∮K_ij K^ij = N[(P′ + P/r)² + μP²/r²] = N[P′² + λP²/r² + (P²/r)′].

Integrate against β/2. The first two terms are K. The last gives −½N∫β′P²/r. Since β′ = −r/R,

**Q − K = (N/2R) ∫₀ᴿ P² dr.**

**Even, K_ij data.** K = ½N∫β(𝒟P)². The same steps, with the edge free to move in time (which gives −P(R)²/(2l(l−1)R²)), leave

(1/λμR)[∫(P′² + λP²/r²) dr − (l+1)P(R)²/R], that is

**Q − K = (N/2R) ∫₀ᴿ (P′ − (l+1)P/r)² dr ≥ 0.**

It vanishes only for P = r^(l+1), which is a pure tilt of the slice in flat space. So this closes the gap the scout left for even waves. Without the moving edge, that tilt would wrongly cost area.

**Metric data, both parities: Q = K exactly.** With R₂[h,h] = ¾(∂h)² + h·∇²h − ½∂_k h_ij ∂_i h_kj ([checked](referee-1-curvature.py) against the exact curvature),

Q = ⅛∫β h·(−∇²)h − (3/16R)∫h² − (1/16)∮[h_nn² + 2h_nA² − h_AB²] − (edge shift).

For odd waves, the first term is K + (N/8R)∫(rP)′𝒟P, and (rP)′𝒟P integrates to (3/2)∫(P′² + λP²/r²) plus edge terms. That cancels the second term, and the edge terms cancel the third. The even case is the same calculation, done by computer algebra with l as a symbol ([script](referee-1-general-l.py)). Both leave zero in the bulk and at the edge.

So Q ≥ K ≥ 0 for every l: classical waves always lower the entropy. The formulas match the scout's matrices for l = 2.

**One-line reason.** Let ξ be the ball's conformal vector, £_ξη = 2αη, with α = −t/R. The Hollands-Wald identity, with the α term moved across, turns ω(g; δg, 2αg) into the change in volume, and leaves

**Q = W(γ, (£_ξ − 2α)γ),** where W is the symplectic form on the slice.

For a tensor-harmonic wave this is the canonical energy of a *minimally coupled* scalar, not a conformal one. This is a derivation, not a second proof: the edge gauge conditions were only checked against the K_ij half.

**Other dimensions** (n = D − 2, L = l + (n−2)/2, computer algebra with l as a symbol for the D listed; the two "any D" lines are by hand):

| Sector | K_ij data | Metric data |
| --- | --- | --- |
| Vector, any D | +(n/2)(N/2R)∫P² | 0 (D = 4, 5, 6) |
| Tensor, any D > 4 | 0 | −(n/2)(1/2R)∫φ², the *opposite* sign |
| Scalar, D = 5, 6 | ((n−1)/2R)N∫(P′ − (L+1)P/r)² | D = 6: not zero. D = 5: not finished |

So the clean "one half matches" pattern belongs to D = 4. **Minimally coupled massless scalar, any D:** Q − K = −(2π)(D−2)/(4R)∫Φ². PROVED. Write φ = r^(n/2)Φ and integrate by parts once. This is the familiar improvement term.

## 4. The state (A4 of 2306.01837)

**Theorem D. PROVED for odd gravitons on the t = 0 slice.** The quasifree thermal state of Q̂ isn't in the vacuum's Hilbert space, and neither is any density matrix there that agrees with it on the ball.

*Proof.* Set r = R tanh(s/2). For each odd (l, m) the vacuum is thermal for ½(π² + φAφ), with A = −∂_s² + l(l+1)/sinh²s. Q adds V = 1/(1 + cosh s) to A.
1. Take one smeared field per mode, φ_lm(f_l), with f_l(s) = f(s − ln 2l) and f ≥ 0. They commute, and are independent Gaussians in both states.
2. The variance is Σ_n (1/2π)(f, (A + n²)⁻¹f). Every term falls when V is added. Keeping n = ±1 only, the drop is at least (1/π)((A+1)⁻¹f, V(A+V+1)⁻¹f).
3. With s = ln 2l + y, A tends to −∂_y² + e^(−2y) and lV tends to e^(−y). All are positive, so Fatou's lemma gives lim inf of l × drop > 0. The variance itself has a finite limit. So the relative drop is δ_l ≥ c/l.
4. Kakutani's theorem: two infinite products of centred Gaussians are mutually singular if Σδ_l² diverges. Here Σ(2l+1)c²/l² = ∞. States that are singular on a commuting subalgebra can't share a folium. ∎

[Numbers](referee-1-state.py): lδ_l = 0.16, 0.30, 0.37, 0.39 at l = 2, 8, 32, 128, levelling off. The minimally coupled scalar fails the same way, with the opposite sign.

**The scout's overlap.** The formula is right: it's the overlap of the two canonical purifications. By itself, though, a table of numbers up to l = 32 doesn't prove that the product vanishes. **Araki-Yamagami** (as stated in 2612.27574, Theorem 3.1; I didn't open the original) needs S₁^½ − S₂^½ to be Hilbert-Schmidt. The same estimate gives a squared norm of order 1/l² for each of 2l+1 modes, so it fails, and by the same logarithm. Theorem D doesn't rely on this.

**The flow fails too. NUMERICAL.** Let the vacuum evolve under Q̂ for modular time 1. The same test gives lδ_l → 0.43, so the evolved state is outside the vacuum's Hilbert space. Then Q̂'s flow isn't a symmetry of the vacuum's algebra. It can't be the modular flow of any normal state, nor of any weight. This is worse for A4 than a missing state, and it needs a written proof.

**Is it only an edge term or a corner ambiguity?** No. The logarithm comes from near the edge, but the cause is a bulk term, a mass² of 1/(Rβ) that blows up there. No local edge term changes it. Changing ξ near the edge, as sec 4.3 of 2306.01837 does for matter, adds a multiple of e^(−y) × (energy). That is a different operator, so it can't cancel. That last step is argued, not proved. The state does exist with any cutoff in l.

**What the sources say**

- **2306.01837, sec 4.3:** "the graviton part of H_ξ^g is a known quadratic 'Hamiltonian' for a free spin-2 field. We relegate it to future work". Sec 4.2 argues that "any flow that looks like a boost near ∂Σ is the modular flow for some state". Our case is a counterexample: agreeing at leading order isn't enough. They ask what "further conditions can be derived".
- **2607.20678, app B.2:** "Since the linearized gravitational field is not conformally invariant, ω₀^GR is not the restriction of the vacuum state to D". Sec 6.2: "additional work must be done to determine whether these states can be realized in the vacuum sector". So on the cone it's open, and **we don't settle it**: Theorem D is for the slice. Sec 6.1 credits Eckmann and Fröhlich with the massive scalar on a slice, where the state does exist for D ≤ 4. Our case differs because the effective mass blows up at the edge.
- **2601.07915, sec 8.3:** "linearized gravity is not a CFT. So the global vacuum of the maximally symmetric spacetime will not satisfy KMS". It gives no formula, and doesn't ask if another state exists.

## 5. Novelty (M5)

Searched on 28 December 2026: arXiv (10 abstract queries), INSPIRE (papers citing 2607.20678, 1710.07379, 1908.01800, 2501.08308 in full; parts of 1601.00528, 1612.04374, 1505.04753 and 2306.01837), Zenodo (5 queries), two web searches. **We found no earlier example** of Q − K for gravitons, of the unbounded entropy, or of Theorem D. A separate, full search is still needed.

- **Asked, not answered:** 1612.04374 says "One would expect that graviton contributions would appear at this order, and it would be interesting to examine how they play into the entanglement equilibrium story". 1908.05469 repeats it.
- **1710.07379** has the small-ball mismatch: that area variation "can never be proportional to W". So the l = 2, tiny-ball case of X is close to known. The step from W to the vacuum's K, and finite size, are what we add.
- **1904.01034** has the cone cut. Cite it.
- **2501.08308** does the matching sum in AdS for one region: "for gravitons the integral of the graviton 'stress-tensor' is not the vacuum modular Hamiltonian". The background there has a true symmetry, so the volume term is absent.
- **2610.22398** has second-order balance laws for diamonds, with no comparison to the modular Hamiltonian that I found by keyword.
- **2612.09766** (December 2026) finds K for Maxwell fields in D ≠ 4, and that it isn't local in angle. It's the closest neighbour for our D > 4 table. Its authors could do gravitons quickly.
- Zenodo 24506777 treats scalar and coherent-state obstructions to Jacobson's argument, not gravitons.

## What to change

1. Correct point 6 of A.md: (ln l)², with zero-point energy kept.
2. Say "the area isn't symmetric between electric and magnetic waves", not "gravitons aren't conformal".
3. State the scope: finite balls, linearised gravity, one step beyond the regime of Jacobson's derivation.
4. Say "no local quantity on the slice", never "no quantity". A nonlocal one exists trivially: V plus X.
5. Get a fresh referee for Theorems A to D, and a written proof that the flow can't be implemented.

**Would change my mind:** a natural two-tip diamond whose second-order area gives K for both matter and waves, or an error in the K_ij K^ij line for odd waves. That one line carries most of the result.

**Scripts:** [general l](referee-1-general-l.py), [curvature formula](referee-1-curvature.py), [light cone](referee-1-cone.py), [state](referee-1-state.py). D = 4 takes seconds, and the cone and state scripts a few minutes.
