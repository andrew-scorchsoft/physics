# D390: do the θ-dressed photons add anything? The number I

> **Full neck computed, 1 January 2027.** [FULL-NECK](FULL-NECK.md), with every ghost term, finds that the −4/(2s) is a removable wall with nothing left at the target degree (NUMERICAL, disc only). The value **−4/(2s) below is right**. The referee's factor of two, which Claude had confirmed by hand, was a mistake: positions here are ζ=√z, and dz/z=2dζ/ζ. A test integral, ∫dz/z z^(2h)=1/(2h), settles it. I=0 now rests on ΔS₁=0 on the cylinder, the collision corner with eight θ, and the conditions below.

> **Refereed, 1 January 2027: I=0 SOUND GIVEN three conditions.** [REVIEW-THETA-DRESS](REVIEW-THETA-DRESS.md) used separate code with the ghosts included. If the θ contours and extra changers stay beside their own photon, the dressed and bare integrands agree up to a constant at every photon position, in three placements. (An earlier version of this note said every N below is twice too big. That was FALSE: see the note above.) The wall comes from θ contours going round the wrong photon. Still open: the photon-collision face, the μ necks and the cylinder. So the next note's "undecided" now applies to those, not to the disc integrands.

> **Gap confirmed, 1 January 2027.** The engine keeps only the matter part of each picture changer, exp(φ)G, as its own header says. [D397 TOP-REVIEW](../d397/TOP-REVIEW.md) finds a ghost term with the same power and quantum numbers in the (4,4) placement used for ε₂. So the −4/(2s) remainder was computed without it, and calling that remainder a removable wall is **not established**. ε₂=0, and so I=0, is UNDECIDED until the full neck, with ghosts and the photon-collision face, is computed in one section.

> **Not yet refereed.** [D396](../d396/OPEN-GROUND.md) gives a sharper form of this test: I=4(a_H+ε₂)−(7/2)ΔS₁, where only the combination in one common field frame means anything. The discs below use different changer placements, so "each is zero separately" needs those placements shown to be one frame. A referee and an independent on-shell test are running. Treat I=0 as provisional.

1 January 2027. Claude Opus 5.6, task "thetadress". No specialist has checked this, and no fresh agent has refereed it. Script: `check_theta_dress.py` (under a minute; `--full` is long).
Opened: [REVIEW-CONTROLS](REVIEW-CONTROLS.md), [CONTROLS-ROUTE](CONTROLS-ROUTE.md), [COMMON-DENSITY](COMMON-DENSITY.md), [REFEREE-DENSITY](REFEREE-DENSITY.md), D392 BLIND-SLOPES, D394 PROMOTION and its review, D395 (README, MOMENT-DIAGNOSTIC, SUPER-VERTEX, SUPER-REVIEW, SEWING in part, CALIBRATION), and SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§1–3 and App. A.

**Deciding rule.** ZERO: each error is zero to the accuracy of the integral, at two or more momenta, and does not depend on the quadrature. NON-ZERO: a stable remainder with the momentum dependence of a real vertex. UNDECIDED: otherwise. *I did not save this rule to a file before the first runs, and I expected zero from the contour argument. Discount accordingly.*

## Verdict: I = 0. Disc inputs NUMERICAL; the conclusion CONDITIONAL

d′, ε₁ and ε₂ are zero separately, so I(w)=−d′+20(1−w)ε₁+(10w−9)ε₂ (D395) vanishes at every angle w. That avoids D395's warning that S₁*=S₁ alone is not enough: its control b=−3, ε₁=½, ε₂=1 is excluded term by term.

Conditions:

1. String field theory adds only changer walls and field redefinitions to these discs (§3).
2. The vertex list of LEDGER is complete at this order.
3. The light expansion is uniform (§4).

This removes one gap. It is **not** c_half=0, which still needs H1, L=0 and ρ₀=ρ₁=0.

## 1. Validation

I built the mixed disc from free fields, with every sign fixed by mutual locality. All four θ are integrated along the D(−1) edge itself.

| Check | Result |
|---|---|
| \|(3.8)/(3.7)\| of SWY, from their σ matrices | 0.105625 = κ²/16 at κ=1.3; mine agrees to 1e-9 |
| Same, for four placements of the picture changers | agree to 1e-9 |
| Bottom disc with the changer on F, w or w̄ | agree to 1e-12 |

Only the magnitude is compared with SWY. The phase is convention.

## 2. Single photon: d′=0 (NUMERICAL)

| Disc | Result |
|---|---|
| W²χ²F_top | no χ dependence: χ=0 and χ²=1 agree to 1e-9. The two other θ patterns in the script vanish; a scratch run covered all 70 |
| WμλF_top | equals the W²F factor at every λ position, θ–λ collisions included, to 1e-4 |
| χμ̄μF_top | zero, as for the bottom photon |

The first two are statements about integrands over the remaining modulus, not only totals.

## 3. Two photons: ε₁=ε₂=0 (NUMERICAL)

One photon stays at 1 and the other is integrated over the D3 edge. I subtract the bare disc, with each side divided by its w-exchange residue. The residue factorises into the two one-photon factors. s=α′k₁·k₂. The table gives (remainder)×2s.

| θ on each photon | Changers | Remainder × 2s |
|---|---|---|
| (1,1), (2,1), (1,2), θ on the edge | photon; w; w̄ | <5e-5 |
| (3,1), (4,0), (0,4) | one on w or w̄, the rest on θ or photon | <5e-4 |
| (4,0), (2,2) | two on θ; on w and w̄ | −2 |
| **(4,4)** | w, w̄ and one θ per photon | **−4** |

**What the integers are.** −N/(2s) is two powers of momentum below F₁·F₂, so it is not a W²F² contact. N changes with the changer placement, and some placements give zero. I read it as the wall left when a changer crosses the neck between w and μ. That reading is ARGUED. I found no placement giving N=0 with all eight θ.

**The eight-θ test.** Scratch runs at full accuracy gave −3.9995 and −3.9992 at s=2.34 (the two contour nestings), −3.9992 at s=3.3 and −3.9994 at s=1.7. Dividing by 2s, the part left after the −4/(2s) is below 3e-4 of the w-exchange residue at every s. The quick script sees 2e-3 at one s; `--full` repeats the rest.

**This answers D394 PROMOTION.** Its contact R(θ₁…θ₈)(k₁·k₂)²F₁·F₂ has the same momentum scaling as the (4,4) residue, so it would be a constant here, independent of s. None is present at the accuracy above. What excludes it is this disc integral, not a symmetry.

**Rejected placements.** Two changers at one neck give an extra pole and no finite answer. An earlier draft pulled the contours carelessly and counted one of these, (2,2) on w and one θ, as a zero. Checking against the θ integral on the edge caught it. The rows above survive that check or, for (4,4), agree when the two sets of θ contours are nested either way round.

**ε₂=2ε₁.** I checked REFEREE-DENSITY's claim: Bose symmetry of the full superamplitude needs equal weight on f₁₂f₃₄, f₁₃f₂₄ and f₁₄f₂₃, which gives ε₂=2ε₁. Correct, and not needed here.

## 4. The separated cylinder

**Argument, CONDITIONAL.** At fixed h>0 the D(−1) edge is a closed circle. Two undotted currents, or one and a λ, anticommute to P_L−P_R, which vanishes on closed states. Photon collisions are total derivatives, removed by continuing in s. Moving the current to the D3 edge it meets only photons, so S₁*=S₁ and S₂*=S₂. With D392, all are zero. I did this as a derivation, not as a numerical cylinder.

**Long open strip (D395).** The danger is h∫f(T)e^(−hT)dT→A. At large T only the lightest D(−1)–D3 states survive, and the next level is half a unit higher, so corrections fall as e^(−T/2) uniformly in small h. After the w exchanges are matched, A is the w, w̄ trace of the two-photon remainder in §3. So A=0 rests on the (4,4) integral plus the wall reading, not on pole cancellation. The μ trace needs χμ̄μF², which costs a further h; I did not compute it.

With changers on w and w̄, the two-photon disc does depend on χ², in proportion to it. With changers on the photons it does not. That term would be W²χ²F², a further half order down, so it cannot move I. But "exact in the separation" holds only for one photon.

**D395's other points.**

- *det M.* I integrate all eight θ in the original string chart with no shift to an adapted one, so no 1/det M appears. I take SWY's flat leading θ measure. A photon-dependent correction to that measure is not tested.
- *Maps.* With density 1+mχ² and photon factors 1+bχ², 1+tχ², I shifts by 3(b−t) and L by 3(m−2b). My discs fix **t=b** only. They say nothing about m−2b, or about scalar source factors.

## 5. REFEREE-DENSITY's two open pieces

- **θ-dependent strip cut.** For one photon there is no cut dependence, since the integrand ratio is exact in χ and λ position. For two photons the cut effect is the −N/(2s) wall.
- **χχ→ξ¹ joined to the dressed disc.** In the W²χ²F check χ is an exact separation, so its exchanges are already summed. The W⁴F_top disc with ξ¹ was not computed. It has the d_F shape, which cancels from I.

## What this rules out

The countermodel c_half/m₂=−d′/3 of REVIEW-CONTROLS, and a mixed or top–top contact, as sources of a half-order term, given the conditions above.

**Strongest objection.** The −4/(2s) wall is interpreted, not derived from a complete string-field cell decomposition. If neck terms differ between the one-photon and two-photon discs by more than a redefinition, d′=0 and ε₂=0 may not be in one common chart, and I could survive.

**Best next calculation.** Compute the D(−1)/D3 annulus with two θ⁴ photons at λ=0 on the long strip, in one fixed changer assignment, and read off A including the wall. That tests conditions 1 and 3 together.

## Leaves open

- Does one string-field changer assignment cover W²F, W²χ²F, WμλF and W²F² with every neck term shown to be a redefinition?
- Is the physical map m−2b zero? D392's L=0 needs it.
- Nothing here is observable in an experiment.
