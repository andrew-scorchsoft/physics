# Referee 1: is every symmetric small universe in this family unstable?

**28 December 2026.** One agent, told the answer and asked to break it. No specialist has checked this. I didn't look at the blind agent's work.

## Verdict

| Claim | Ruling |
| --- | --- |
| Every flag-space solution has a mode below the bound | **PROVED**, with computer algebra. There's always one below −4.45. See part 3 |
| The Kähler-Einstein eigenvalue is 9 − √33 | **PROVED**. The mass is exactly 30 − 6√33 = −4.4674 |
| "Ordinary CP3 is the only symmetric survivor" | **FALSE** as put to me. Two families with a flat torus were missed, and they sit at or above the bound. Test U3 fires |
| The scout's narrower version: the list covers every *simply connected* symmetric space | **PROVED** by the case list in part 1 |
| A free quotient might rescue one of them | **No.** Few quotients are allowed, and all of them stay unstable. The list is argued, the masses are NUMERICAL |
| The quadric, squashed CP3, CP2 x S2 and (S2)³ are unstable | **NUMERICAL**. I found no error. CP2 x S2 has no safety margin, though |
| The mode is a real instability in the dark bubble set-up | **Yes for the empty solution**. GAP for the full set-up with its wall, but the wall can't easily save it |
| The IIA partial claim | Formulas **PROVED** (derived again here). Its reading of the numbers is right, with one omission |
| B.md is fair to its sources | Mostly. One serious omission: **CP3 was already known to decay** |

## What's wrong, most serious first

1. **AdS5 x CP2 x T2 was missed.** It's symmetric, it solves the equations exactly, and its lowest mode is −4 at every torus size and shape we tried. It's in print: hep-th/9803061 writes it down as the dual of AdS5 x S5. B.md even notes that CP2 x S2 tends to it "as the S2 becomes flat", but not that the limit is itself a solution.
2. **AdS5 x S2 x S2 x T2 was missed too.** With equal fluxes on the spheres and a small enough torus, its lowest mode is also −4. This one has a spin structure, so it's a proper M-theory background. It's dual to AdS5 x T(1,1) divided by a cyclic group.
3. **CP3 isn't a survivor.** 1703.03105 is mainly about a bubble of nothing on CP3, and 2507.02787 says so as well. B.md calls CP3 "the only one left" and mentions the bubble only for the flag space. It must say this.
4. **Two of the "unstable" spaces aren't M-theory backgrounds anyway.** The quadric (first Chern class 3) and CP2 x S2 have no spin structure. M-theory needs one, unless something like a duality supplies a substitute. They count as supergravity solutions only. CP2 x T2 has the same problem, and its duality to AdS5 x S5 is how it gets round it.
5. **The IIA sliver is already in doubt.** B.md says a sliver near z = −1/3 survives for the flag space. 2507.02787 finds that D4 bound states seem to break stability for *any* z above −1/3, though it doubts its own brane formula there. B.md leaves that out.

**Suggested wording:** "Every flag-space solution is unstable. Among simply connected symmetric spaces only ordinary CP3 passes the vibration test, exactly on the bound, and it's already known to decay by a bubble of nothing. Two torus solutions also pass, and they're duals of well-known type IIB solutions."

## 1. The list

Write ω for the two-form *G. The equations say G is harmonic and

R_mn = ⅓|ω|² g_mn − ½ ω_mp ω_n^p, so the total internal curvature is |ω|².

The AdS5 symmetry leaves no other flux, and a symmetric space forces a constant warp factor.

**Spaces with a circle direction (first Betti number k > 0).** For a unit harmonic one-form ξ, Bochner's identity gives Ric(ξ,ξ) = −|∇ξ|² ≤ 0. So |ω(ξ)|² ≥ ⅔|ω|². The sum of |ω(e)|² over a full frame is 2|ω|², so k ≤ 3.

- **k = 3: none.** The bound is saturated, so ω acts invertibly on a three-dimensional space. An antisymmetric 3 x 3 matrix can't.
- **k = 1: none.** Up to a finite cover M = S1 x (K/L), with K/L five-dimensional and simply connected. With no harmonic one-form on K/L, the invariant ω has no leg along the circle. For S5 and SU(3)/SO(3) there's no harmonic two-form at all. For S2 x S3 = SU(2)²/U(1) the only invariant vector v on K/L has i_v ω = 0, so ω(ξ) = 0. For S3 x S2 with a left-invariant metric on S1 x S3, harmonic ω is just the S2 area form, and again ω(ξ) = 0. This rules out S5 x S1 and all products with one circle.
- **k = 2: T2 x N4.** N4 is S4, CP2 or S2 x S2, and none has an invariant vector, so the metric is a product. The flat directions need ω_T² = 2(ω_2² + ω_3²). S4 fails. **CP2 and S2 x S2 (any flux ratio) both work.**

**Simply connected spaces.** Going through compact groups K with dim K − dim L = 6 and dim K ≤ 21 gives S6, S3 x S3, S2 x S4, CP3, the quadric, the flag space, CP2 x S2 and (S2)³. That fits the known list.

- S6 = G2/SU(3) and S3 x S3 have no harmonic four-form. No squashing changes that.
- S2 x S4 needs ω on the S2 alone, which makes the S2 curvature negative.
- CP3 has a two-parameter metric under Sp(2). Its only solutions are the round one and the fibre-stretched one of 1205.1349, from (s − 2)(s − 4)(5s² + 6s + 4) = 0.
- The other five are all in B.md.

Aloff-Wallach spaces have dimension seven, so they don't arise.

**The two missed families** ([referee-1-spaces.py](referee-1-spaces.py), NUMERICAL):

| Space | Lowest m²L² | Notes |
| --- | --- | --- |
| CP2 x T2 | **−4** in the 8, at zero torus momentum | Momentum raises it. At zero momentum we get −4, 0, 12, 32, 60: the AdS5 x S5 values. Lowest six representations only |
| S2 x S2 x T2, equal fluxes | **−4** if the torus is small | The uniform mode with torus momentum k is below −4 for 0 < k < √2/r, where r is the sphere radius. A square torus is fine if N(S2 x T2)/N(S2 x S2) < π/4 |
| S2 x S2 x T2, unequal fluxes | below −4 | The uniform mode breaks the bound at each of the three ratios tried |

Neither is a counterexample to the conjecture yet. They have a free torus shape, with nothing to stop quantum effects pushing it. They're duals of AdS5 x S5/Z_k and AdS5 x T(1,1)/Z_k, and bubbles of nothing are known for S5/Z_k when supersymmetry is broken. **I haven't worked out how either one decays, so that's OPEN.**

**Free quotients.** The best way to rescue a solution would be to divide by a symmetry that removes the bad mode. M-theory needs G to change sign when the map reverses orientation. That's the same as saying the map must keep ω itself.

- Every map in the connected symmetry group of these spaces has a fixed point, because their Euler number isn't zero. So the group we divide by is at most the group of disconnected pieces.
- **Kähler-Einstein spaces** (CP3, quadric, flag at s = (2,2)): keeping ω = J makes the map holomorphic, and those always have a fixed point here. So no quotient exists. The free antipodal map on CP3 has the wrong sign for G, and so does the one on stretched CP3.
- **Flag space:** the Z3 in the Weyl group needs all three sizes equal, and that isn't a solution. Conjugation flips ω. A Weyl reflection works only where two sizes agree and f1 = −f2, which happens at s = (12 ± 2√31)/5. The worst mode in the 8 is *even* there (−4.860 and −6.907), so both quotients stay unstable.
- **CP2 x RP2 and S2 x S2 x RP2** are allowed when the last factor carries no ω. Both keep an unstable uniform mode (−7.09, and −7.91 to −7.09). Neither has the pin structure M-theory needs.

## 2. The physics

- **−4 is the right bound.** These are ordinary scalars in AdS5, and a mass below −4 has no boundary condition that makes it stable.
- **The wall.** Take a ripple that vanishes near both walls. It has negative energy if it fits in more than π/√(−4 − m²L²) e-folds of warping, *whatever* the walls do. That's 2.1 e-folds at p1 and 1.8 at p2, so B.md's numbers are right. This is stronger than B.md says, because the boundary conditions don't matter.
- **Inside the bubble** there's no cut-off wall. The new vacuum is next to p1 or p2, so it's unstable too, and for the paper's example the inside covers about 70 e-folds.
- **Speed.** Near a hard wall the ripple grows at about 0.2 to 0.35 per L/c. For L = 37 micrometres that's under a picosecond per e-fold. The M5-brane and the wall are only modelled crudely here, so this is a GAP, not a proof.
- **The authors use this same test.** In 2610.08939 they reject their other family because a mode "violates the BF bound in all the non-supersymmetric solutions, thereby triggering perturbative instabilities".
- **Flux quantisation can't help.** m²L² depends only on n1/n2, so quantisation just picks points on the curve.
- **Corrections can't help at large flux.** 0810.2707 says they go as powers of 1/N. Moving −4.45 to −4 needs a change of order one, so N of order one, where nothing can be trusted. The dark bubble example has flux numbers near 10³².
- **The exception is CP2 x S2.** Its gap closes smoothly to zero as the S2 flattens (−4.0057 at flux ratio 1.9, −4.00006 at 1.99). There, corrections could matter. The same goes for everything sitting at exactly −4.

## 3. The proof

**Set-up.** Expand the metric as h_mn and the three-form as c_mnp, with h_μν = −⅓ g_μν h. I derived these from the eleven-dimensional equations, and they agree with B_kk.py:

- m² h_mn = −∇²h_mn + 2∇^p∇_(m h_n)p + ⅔∇_m∇_n h − 2 δS_mn, where S_mn = (1/12) G_mpqr G_n^pqr − (1/144) g_mn G²
- m² c_npq = −∇^m[(dc)_mnpq − ⅓ h G_mnpq − (h acting on each index of G)]
- constraints: ∇^m h_mn + ⅓∇_n h = (1/6) c^pqr G_npqr, and ∇^m c_mnp = 0.

The Chern-Simons term doesn't enter for scalars. These come from a quadratic action whose kinetic term is ¼(|h_mn|² + ⅓h² + ⅓|c|²), which is positive. So m² is self-adjoint on the constraint surface and every m² is real.

**The curve is rational.** Scale the sizes A_i = α_i² so that they add up to 1. The paper's condition Σ = 0 is quadratic in e3, and is solved by

- e2 = (u² − 8u + 720) / 4(u² + 512)
- e3 = (u − 26)(u² − 88u + 2800) / 54(u − 48)(u² + 512).

The A_i are real and positive exactly when (u − 8)(u² − 72u + 800) ≥ 0, apart from u = 26 where e3 = 0. So there are two pieces: **8 ≤ u ≤ 36 − 4√31**, which starts at the Kähler-Einstein point, and **u ≥ 36 + 4√31**, with s = (4,4) at infinity. On both, |ω|² = 108(u − 48)(u² − 16u + 928)/(u − 26)(u² − 88u + 2800) is positive, so f1 and f2 are real.

**Count the modes.** Complex conjugation splits the 15 physical modes in the 8 into 3 and 12. For the 12, define

ρ(u) = product of (1 + m²L²/4).

It doesn't change when the A_i are permuted or the fluxes flip sign, so it's a rational function of u. It comes out as

ρ(u) = −(u² + 512) P(u) / (u − 48)⁷ (u² − 16u + 928)¹²,

where P has degree 29 and whole-number coefficients. The exact numerator is stored in [referee-1-flag8.py](referee-1-flag8.py). An exact root count (Sturm) finds **no real root of P in [8, 14] or [58, ∞)**, and both intervals contain the pieces we need. So ρ is never zero, and it's negative throughout: at u = 8 it's −17,107,200. A negative product of real numbers has an odd number of negative factors. **So every solution has at least one mode with m²L² < −4.** ∎

**The margin.** The same count with 4 replaced by 4.45 also gives a negative function with no roots. **So there's always a mode below −4.45.** If the number of modes jumps at a special point, continuity in u carries the result across.

**What rests on a computer.** The formula for ρ was fitted to 41 exact rational values, nine more than it needs. It was then tested at six random points in finite fields with primes near 10¹⁸, along with the self-adjointness and the constraints. A wrong formula of this size would pass one such test with a chance below about 10⁻¹². Strictly, that makes it a proof with a negligible chance of error, not a hand proof. Nobody has refereed this part.

**The Kähler-Einstein eigenvalue.** Here A = (½, ½, 1) and c² = 4. Let x1 to x8 be the components of g⁻¹Xg for fixed X, with x8 rescaled by √3. They're functions on SU(3), and the λ's are the coframe. The closed Kähler form is J = ½λ12 − ½λ34 − λ56. The forms in the 8 that are co-closed, primitive, (1,1) and even under conjugation are spanned by

- V1 = (7/24)a + (1/24)b + (1/6)x7λ12 − ⅓x7λ34 + x7λ56
- V2 = −a − b − x7(λ12 + λ34) + x8(λ12 + λ34)
- V3 = −⅜a + ⅜b + ½x8λ12 + x8λ56

with a = x1(λ36 − λ45) + x2(λ35 + λ46) and b = x3(λ16 + λ25) − x4(λ15 − λ26). Using dx = −[λ, x] and dλ = −½[λ, λ], the Laplacian divided by c² acts on (V1, V2, V3) by the matrix, column by column,

(14, −1/6, 2/3), (−12, 4, −4), (0, −3/2, 12).

Its characteristic polynomial is (λ − 12)(λ² − 18λ + 48). **So λ = 9 ± √33 exactly.** The odd forms give λ = 8. Now use 0810.2707's formula with L² = 2/c². Since 16λ + 4 = (2√33 − 4)², the mass is m²L² = 2(λ + 2 − √(16λ + 4)) = **30 − 6√33**. [referee-1-ke.py](referee-1-ke.py) does all of this in exact arithmetic, using forms only. ∎

At s = (4,4) the number matches 40 − 8√33 = −5.9565. That's a match, not a derivation.

## 4. Are the sources treated fairly?

| Source | Fair? |
| --- | --- |
| 0810.2707 | **Yes.** The window, table 1 and its question marks are right. It has a third "?", S2 x dP_k with k > 3, which isn't symmetric. Its spectrum is for the bosons only. It also sets aside unequal fluxes on products, so those are new ground here |
| 1703.03105 | **No.** The flag quote is exact. But the paper's main result is that CP3 decays, and B.md never says so |
| 2610.08939, section 3 and conclusions | **Yes.** The quotes are exact. It could add that the paper finds some solutions near the boomerang's tip break the bound already, using its uniform modes |
| 1707.00435 | **Yes, just about.** It claims stability only against "fluctuations of this kind". Its three masses for the second solution, 3, 9 and 18, match ours (8, 24, 48) after rescaling. B.md says it read the abstract only |
| 1205.1349 | **Yes**, though 1707.00435 calls the same space *stretched*, and the fibre is indeed longer |
| 2612.31519 | **Yes.** "Stable enough" there means that bubbles must remain the main way to decay |
| 2507.02787 | **Partly.** The quote is exact. The D4 result and the CP3 bubble are left out |

I didn't check B.md's searches for earlier work. That's test U4.

## 5. The type IIA test

I derived the 3 x 3 matrix again from the action: the metric, B-field and three-form modes built on a primitive (1,1)-form, on the Kähler-Einstein background. It agrees entry by entry with [B_iia.py](../../open-problems/screen-2/B_iia.py). Its first entry looks different from mine, but the two are equal by the background equations. **PROVED at the level of formulas.** [referee-1-iia.py](referee-1-iia.py) checks the numbers.

- **Harmonic form (flag):** below −9/4 for −0.3185 < z < 0.3309, reaching −4 at z = 0. Correct, and it does hold for every Kähler-Einstein space with second Betti number above one.
- **Other forms:** a non-harmonic form is dangerous only if its eigenvalue is below about **1.74c²**. That's a cleaner statement than B.md's. The lowest are 3.26c² (flag), 8/3 c² (quadric) and 6c² (CP3), so all three pass at every z. NUMERICAL.
- **A weak spot:** B_iia.py uses a short made-up list of flag eigenvalues (3, 4, 5) and one for the quadric. The conclusion survives when I use the real low-lying ones.
- **What it doesn't show:** nothing here tests the other kinds of mode. B.md says so.

## What this leaves open

- How do the two torus solutions decay, if they do? S2 x S2 x T2 with a small torus is the sharper question, because it's a proper M-theory background.
- Do corrections push the modes sitting at exactly −4 up or down, for CP3 and for the torus solutions?
- Is there a proof by hand, with a simple trial ripple, that explains *why* the 8 always fails?
