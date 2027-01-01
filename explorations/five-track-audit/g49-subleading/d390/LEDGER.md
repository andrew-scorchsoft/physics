# D390: complete ledger of the averaged dilaton deficit

> **Update, 1 January 2027, later still.** The W⁴F failure noted below was mostly our own quadrature error: see [RAISED-LEG](RAISED-LEG.md). No non-zero deficit is known on W⁴F. The fix still needs a second reader, and W⁶ has an argument only.

> **Update, 1 January 2027, later.** [W2CHI2-WAVE](W2CHI2-WAVE.md) finds no deficit on W²χ² (NUMERICAL). W⁴F is mixed: the photon acting on an unraised leg passes, and on a raised leg it **fails the preset test** by an endpoint value. A missing vertical segment is suspected, not computed. W⁶ has an argument only.

> **Updated after [MU-SEAM](MU-SEAM.md) and [BLIND-MU](../d392/BLIND-MU.md), 1 January 2027.** The open flag in §4(a) is settled for the annulus with no legs: the seam is non-zero with a curved wall, and cancels against the w strip cut at the same wall. Two calculations agree, one of them blind. With w†w attached it stays CONDITIONAL. It now rests on all the marked couplings sharing one w rescaling.
> Since then: [SAME-SCALE](SAME-SCALE.md) finds the same rescaling in every coupling tested, and [W4-WAVE](W4-WAVE.md) finds no deficit for a real wave on W⁴, so that half of row 3 and the fermion discs of row 4 have a real-wave test. Rows 7 and 13 and W²χ² don't yet.

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Script: `check_ledger.py` (30 s). §1 was worked out from SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1), MSV [1907.10632v2](https://arxiv.org/abs/1907.10632v2) (topologies only) and the [D389 README](../d389/README.md) before I opened any D390 or D391 report.

## Verdict

- **The chain closes as logic, not as evidence.** If every conditional item in §6 holds, E=0 and c_half=0.
- **Most "zero" rows use a zero-momentum mark.** That mark equals y∂_y for any F, so those rows cannot find a non-zero E. The evidence is the handful of discs where a real soft wave was used.
- **Two waves on the W²F disc: below the needed order.** [SOFT-PHOTON-DISK](SOFT-PHOTON-DISK.md)'s next step cannot change E.
- **The W²F² disc with one finite-momentum wave has no deficit** (NUMERICAL, singlet, 3 parts in 10⁴). Nobody had computed it.
- **Live tension: the μ-loop seam.** Two reports drop it with a flat wall. Two others show that a flat wall hides a finite constant in the sister seam.
- **Also not controlled:** a real wave on W⁴, W⁴F or W⁶, where w†w turns into ξ¹.

## 1. Power count, made first

At SWY's saddle w~y^(1/4), χ~y^(-1/4), μ~y^(1/8), λ~y^(-3/8), ξ¹~y^(-1/2), θ~1. Each mixed leg also carries C^(-1/2), each photon g_o~y^(-1/2), each closed mark κ (stripped). A surface of Euler number X with j photons scales as

    P = X − j/2 − d/4,   d = n_w + n_χ + (3/2)(n_μ+n_λ) + 2n_ξ.                     (1)

Below, W counts one mixed leg. Powers add, and E needs a total of +1/2.

**No marks, P=−1/2.** Discs: W⁶, W⁴χ², W²χ⁴, W³μλ, W²χμ̄μ, Wχ²μλ, χ³μ̄μ, μ⁴, μ²λ², W²χλ². The same with two legs replaced by ξ¹. Photon discs: W⁴F, W²χ²F, χμ̄μF, WμλF, W²ξ¹F, W²F². Annuli with one D(-1) edge: W², χ², ξ¹, or one F. Maps, ghosts and gauge volume enter only through W² or χ².

**Marked surfaces** (one or two marks give the same P):

| Surface | P | Role in E |
|---|---|---|
| bare D(-1) disc | +1 | the −2πy |
| χ, or 3 units of legs | 3/4, 1/4 | recoil only |
| W², χ², ξ¹ | +1/2 | **two marks: direct target** |
| W⁴, W²χ², Wμλ, χμ̄μ; W²F; D3-only ΦFF; annulus with no legs; measure | 0 | one mark × bare × any half-order term |
| everything at P=−1/2 above | −1/2 | **one mark × bare: direct target** |
| two marks on any P≤0 surface | ≤0 | too small |

Extra factors α′k·q raise P by 1/2 but also raise the momentum degree, so they vanish with q or belong to D⁶F⁴. An inverse soft power could spoil (1); I assume the poles cancel as D379 says. D386 SOURCE-CENSUS, read later, has the same table.

## 2. Two waves on W²F

**Confirmed: irrelevant.** P=1−1/2−2/4=0, against +1/2 needed. Both marks are used up, and all other factors are at most order one. It contributes at relative y^(-1/2) to what E reads. Its poles join smaller pieces, which are rows 9 and 12 below. [REVIEW-JOINED](../d391/REVIEW-JOINED.md) §3 says the same in one line.

## 3. Master table

"Static" means a zero-momentum mark; "wave" means real soft momentum. Values are deficits (mark minus y-weight).

| # | Contribution | P | Who, value | Assumes | Independent check? | Gap |
|---|---|---|---|---|---|---|
| 1 | bare disc, one or two waves | 1 | Agmon; D389; 0 | common analytic cut | yes ([ONE-DIRECTION](ONE-DIRECTION.md) chart B) | none |
| 2 | W², one wave | 1/2 | ONE-DIRECTION (3), SOFT-PHOTON; vanishes as q² | h=0 | yes | O(h) |
| 3 | W⁴, W²χ² | 0 | [DILATON-MARKS](DILATON-MARKS.md) (3); 0 | static, pulled-back chain | D′ version only | **no wave** |
| 4 | Wμλ, χμ̄μ | 0 | DILATON-MARKS; 0 | static matter | no | Ramond seam, no wave |
| 5 | W²F and ΦFF leg | 0 | SOFT-PHOTON; 0, wave | NS, coincident | my engine, (99) part | O(h) |
| 6 | annulus without legs; measure | 0 | [ODD-SPIN](ODD-SPIN.md), DILATON-MARKS; 0 | p→0 before χ→0 | partly | **μ-loop seam, §4(a)**; §4(c) |
| 7 | W⁶, W⁴χ², W²χ⁴ | −1/2 | [GLUED-CHAIN](GLUED-CHAIN.md), [RHO-PARTNERS](RHO-PARTNERS.md), DILATON-MARKS; 0 in the sum | static; sewing condition M | R³ step yes | **no wave** |
| 8 | fermion discs at P=−1/2 | −1/2 | D389 local weight only | static, h=0 | no | **nobody did the seams** |
| 9 | W², two waves | 1/2 | REVIEW-JOINED; then [GENERAL-RAY](../d391/GENERAL-RAY.md), u_dd=0 on general rays | h=0, w†w singlet, finite parts at D(-1) edges | yes, two codes | barely tests the fermions (its own objection) |
| 10 | ξ¹ with one or two marks | 1/2 | [EXCEPTIONAL-J2](EXCEPTIONAL-J2.md); 0 with its wall | sign from picture independence | size only | signed sewing |
| 11 | W²F² | −1/2 | **here**; 0, wave | §5 | no | none at coincidence |
| 12 | wave 1 moves the D3, wave 2 on the bare disc | 1 | SOFT-PHOTON §5, GENERAL-RAY §5; cancels λ | tangent reference (ℓ with no normal part) allowed in every diagram | magnitude yes | half-order part absent only in that gauge |
| 13 | W⁴F, W²χ²F, χμ̄μF, WμλF, W²ξ¹F | −1/2 | nobody by name; covered by (3) of DILATON-MARKS if static | | no | **no wave** |
| 14 | annulus W² | −1/2 | [ANNULUS-K](ANNULUS-K.md); 0 | static, flat collars | D386, compact cell | no wave; **μ-loop seam** |
| 15 | annulus χ² | −1/2 | DILATON-MARKS "classical energy only" | | no | not computed |
| 16 | annulus with one F | −1/2 | nobody | | | zero by rotation: one wave cannot contract F; θ²q_⊥ terms vanish with q |
| 17 | x, θ maps, gauge volume, ghosts | −1/2 | [COLLECTIVE-MAPS](COLLECTIVE-MAPS.md), [XI-WALL](XI-WALL.md); 0 | sign of gauge row | total yes, route no | five-point disc |
| 18 | pure-measure mark | 0 | [PURE-SINGLE-MARK](../d391/PURE-SINGLE-MARK.md); closes | 15π was known | all five, by [BLIND-SEAM](../d391/BLIND-SEAM.md) and [BLIND-MAPS](../d391/BLIND-MAPS.md) | shared thesis vertices and map rule |
| 19 | neutral sector, D3/D3 annulus, D3 tadpole | – | nobody in D390 | divides out if disconnected | | joined parts have P≤0 |
| 20 | axion side | – | [AXION-WARD](AXION-WARD.md); Ward | H3 | [REVIEW-AXION](../d391/REVIEW-AXION.md) | massive sums |
| 21 | βγ-odd annuli | ≤0 | ODD-SPIN; 0 | no Ramond legs | no | none at this order |

## 4. Flags

**(a) Disagreements**

- **Open: curved against flat Ramond wall.** PURE-SINGLE-MARK and BLIND-SEAM find that the wall's length depends on the mark position, dT/du=cot u/π. That gives 16λ̃−8π, which a flat wall sets to zero. ANNULUS-K §4 and RHO-PARTNERS drop the μ-loop seam with flat collars. DILATON-MARKS and ODD-SPIN do not include it. Nobody has computed it on the D(-1)/D3 annulus. I do not know that it is non-zero there.

In the rest, the later report wins:

- DILATON-MARKS (5) against EXCEPTIONAL-J2: j₂ alone is not physical.
- COLLECTIVE-MAPS against XI-WALL: same zero, but the two missing units come from the ghost pair, not from w†w→ξ¹.
- RHO-PARTNERS against ANNULUS-K: the Ramond seam "at every level", and the protected rows.
- EXCEPTIONAL-J2 (D3 edge needs extra exchange) against REVIEW-JOINED and SOFT-PHOTON (nothing left).
- AXION-WARD H2 and SOURCE-AUDIT row 9 against REVIEW-AXION: no constant axion coupling.
- RR-DUALIZATION against [SOURCE-AUDIT](../d391/SOURCE-AUDIT.md): an operator-valued special source is not in MSV.

**(b) Two conventions for one thing**

- *Ghost mark D′* (GLUED-CHAIN, ANNULUS-K §2) and *matter trace* (DILATON-MARKS, ONE-DIRECTION) stand for the same dilaton. Both give zero. Never add them.
- *References.* EXCEPTIONAL-J2, REVIEW-JOINED and D389 use mutual screens (λ=0). SOFT-PHOTON uses a reference normal to the D3. The bare pair changes by a term of order y between them, and row 12 compensates it. No single choice has been used through rows 1, 9, 10 and 12. GENERAL-RAY's tangent reference is the best candidate.
- *ξ¹ loop.* RHO-PARTNERS' "2 from the loop through ξ" and XI-WALL's −τ_F/8 both live in the w annulus. They are marked and unmarked versions. Counting both as maps would be a double count. I found no actual double count.

**(c) Warp worry.** D393's 1/b⁴ tail is a long-distance form. At b²~α′/√y the same physics is the retained w loop plus an annulus that is regular in χ. So power counting gives no enhancement for the annulus itself. That is an argument, not a calculation at finite momentum.

## 5. One wave on the uncomputed discs

**General form.** Fix the hard moduli m and integrate over the wave position. For NS legs at h=0,

    lim J(m;q) = (weight) × H(m) + d_m B(m).                                         (2)

Boundary terms, for each place the wave can go:

| Place | What is there | Controlled? |
|---|---|---|
| D3 edge, photon and auxiliary state | wall plus strip, ∝tr(eD)[ε^(2a)−ε^(2a)] | yes, by SOFT-PHOTON (4); I take it as a statement about the emitted state, so independent of the rest of the disc (CONDITIONAL) |
| D3 edge, normal scalar | moves the D3 | yes alone; row 12 with a second wave; absent in the tangent gauge |
| D(-1) edge | 1/δ dropped; ξ¹ shift | yes, by exchange plus wall |
| on a photon | β/(a+β) pole | yes |
| on a w leg | row 2, O(q²) | yes |
| photons together at the D3 | B→0 by continuation | yes |
| seam on a mixed strip | change of leg radius, x₃ | only in the sum over rows (RHO-PARTNERS) |
| **seam w†w→ξ¹, wave on either side** | needs the disc {w†,w,ξ¹,wave} and its picture-changing wall | **no** |
| Ramond strip with the wave near X₀ | wall of varying height, §4(a) | **no** |

**So Stokes does not finish the job.** The ghost mark makes the ξ¹ row exact, given condition M, and the Ramond row only if the collars are flat. A physical wave differs from the ghost mark by a BRST-exact term at q=0 and by O(q) terms. Nobody has shown that those O(q) terms meet no 1/q at the ξ¹ seam.

- **W²F²:** no ξ¹ or Ramond seam, so every term is in a controlled row. Tested below.
- **W⁴F, W⁶:** the ξ¹ seam is open.
- **W⁴ with μ̄μ:** both are open.

**Test on W²F² (NUMERICAL).** Both w legs in picture −1, photons and wave fully raised, so no picture changer is left over. Exact in α′, integrated over the wave position, retained w strips removed.

| Wave | Result | Expected |
|---|---|---|
| (99)-type, at fixed photon separation | ½H at three separations, to 10⁻⁴ | ¼ per photon |
| dilaton, at fixed separation | not proportional to H | B≠0 |
| dilaton, integrated over separation | ½s∂_s of the unmarked disc, to 3×10⁻⁴, at s=4.3 and 3.1 | D acts only through α′ |

Here s=2α′k₁·k₂, with the photon field strengths held fixed. The integrated singlet disc is ∝ψ((1+s)/2)−ψ(½), about π²s/4 at small s. The triplet is odd and cancels. The constant at large separation (two W²F discs joined by a long strip) is subtracted. The 3×10⁻⁴ comes from a finer run that is not in the script; the script's short run agrees to 0.7% and asserts 1%. Only these two s values were integrated; small s rests on the closed form, itself matched numerically. D⁴F⁴ already uses one k per photon to saturate eight θ (SWY, the ∫d⁸θ identity with four θΣτθ factors). **So W²F² starts at D⁶F⁴, with or without a mark**, CONDITIONAL on θ dressing both photons by broken supersymmetry alone. The one-photon disc reproduces SOFT-PHOTON's numbers from separate code.

## 6. Does E=0 follow?

1. D379: the physical ordered amplitude has no Q₁√y, so c_half=−E/(2π). Uses its low-energy matching and translation inputs.
2. Axion Ward with its connection, so E=[Q₁√y] (A_dd−A_d−y²F_yy).
3. Count (1) holds: no leftover inverse soft power after the first limit.
4. Bare disc: one and two connected marks both give −2πy.
5. One wave on W², χ² and ξ¹ vanishes.
6. One **wave** on each P=0 surface equals its weight.
7. One **wave** on each P=−1/2 surface equals its weight.
8. Collar and map terms cancel across rows.
9. Two waves on W², with ξ¹ and the D3 tree, leave nothing.
10. Recoil cross terms cancel through half order, with one reference throughout.
11. The soft limit commutes with the moduli integral and the massive sums.

From 2–8 and 11, A_d=yF_y to relative y^(-1/2). With 4, 9 and 10, A_dd=(y∂_y)²F at order √y. So E=0, and 1 gives c_half=0. **The logic is complete.** But 6 and 7 together are the one-mark half of what we want to prove. They are established for real waves only on W²F and W²F².

**Not established, most likely to hide something first** (my judgement)

1. Items 6–7 for the μ loop and μ, λ legs: the Ramond seam of §4(a). A sister calculation found a constant where a flat wall gives zero.
2. Items 6–7 on W⁴, W⁴F, W⁶ with a real wave: the ξ¹ state has no momentum regulator.
3. Item 7 on the W² and χ² annuli with a real wave.
4. Items 9–10: one gauge through every diagram, and the inherited D(-1)-edge prescription.
5. Item 8: the sign of the gauge-volume row, backed by section independence.
6. Item 2: bounds on massive sums.
7. Item 1: its inputs are standard, but unproved for this system.

## 7. Circularity

- **No report uses E=0 or D379's conclusion to get a zero.** D379 enters only in E→c_half.
- **Static marks are close to circular.** Rows 3, 4, 7 and 14 show that a static mark is y∂_y. ONE-DIRECTION says this is nearly a tautology.
- **Protected rows:** used once in RHO-PARTNERS §4, circular, already withdrawn. ANNULUS-K replaces it.
- **Section or picture independence is an input** to a sign in EXCEPTIONAL-J2 §4, XI-WALL (gauge row), COLLECTIVE-MAPS item 3 (superseded) and the double corner in REVIEW-JOINED. It is a theorem for a complete chain. Used to fix a sign, it cannot also test that piece.
- **Known target:** PURE-SINGLE-MARK knew 15π.

## Best next calculation

**One dilaton on the D(-1)/D3 annulus, with the μ loop's X₀ seam at its true, position-dependent length.** Do it first with no legs. The answer must match the mixed measure's weight 0, or E already appears at order y, where SWY's constant leading term forbids it. So it can fail cleanly. Then add w†w and χ². BLIND-SEAM has the method.

Second: **one** wave on the W⁴ disc in the tangent gauge, with its ξ¹ exchange and wall. GENERAL-RAY suggests **two** waves on W⁴. By (1) that has P=0, below the +1/2 needed, for the same reason as two-wave W²F.

**What this rules out.** Two-wave W²F and two-wave W⁴ as sources of c_half, given count (1); and W²F², given the conditions in §5.

**Strongest objection.** The ledger is complete only under count (1). An uncancelled 1/q between two surfaces could promote a row I call too small.

**Leaves open.** Does the μ loop's picture-changing seam carry a finite constant on the mixed annulus? Does a real soft dilaton act on the auxiliary D(-1) mode exactly as a constant one does once two w†w pairs are present?
