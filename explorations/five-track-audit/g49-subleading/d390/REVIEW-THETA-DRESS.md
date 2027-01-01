# D390: hostile review of THETA-DRESS

> **Corrected, 1 January 2027.** The first "correction" below, that every N is twice too big, is FALSE. The engine's variable is ζ=√z, and dz/z=2dζ/ζ supplies the 2. Read each N here as twice the printed value: −4 for eight θ, −2 for (4,0). The zeros and the verdict don't change. See [FULL-NECK](FULL-NECK.md) §3.

1 January 2027. Claude Opus 5.6, task "refI". No specialist has checked this. Script: `check_review_theta_dress.py` (about a minute), my own engine.
Opened: [THETA-DRESS](THETA-DRESS.md) and its script, [REVIEW-CONTROLS](REVIEW-CONTROLS.md), [MAP-CALIBRATION](MAP-CALIBRATION.md), D395 MOMENT-DIAGNOSTIC, SUPER-VERTEX, SUPER-REVIEW, D396 README, OPEN-GROUND, LONG-OPEN-BOUND, MAP-AUDIT, ODD-TRANSPORT, ODD-REVIEW, D397 [TOP-DISK](../d397/TOP-DISK.md), [TOP-REVIEW](../d397/TOP-REVIEW.md), [BOTTOM-REVIEW](../d397/BOTTOM-REVIEW.md), and the changer formula (A.28) of SWY 2602.21281v1.
Other agents have the flux-biased W+ test and the full neck plus photon-collision face.

**Deciding rule, saved before any two-photon number.**

- BROKEN: in one common changer placement I is non-zero and stable, or the −N/(2s) piece is a physical vertex or exchange that reaches the target degree.
- WEAKENED: a step the claim relies on fails or is only asserted, and I can't repair it.
- SOUND GIVEN: every number reproduces with independent code, the wall follows from the vertical segments (pointwise to 1e-6, N to 1e-4), and I=0 in at least two complete placements.
- Accuracy: a constant in s excluded below 1e-3 of the w-exchange residue.

*One target missed.* The pointwise wall check reached 1e-7 with four θ, but only 2e-5 with eight.

## Verdict: SOUND GIVEN. I = 0 (NUMERICAL, on the disc)

I tried to break it and ended with a stronger statement. **The integrands agree, not just the integrals.** Keep each photon's θ contours and its extra changers next to that photon. Then the θ⁴ photon is the bare dotted photon times a number (−iκ²; two photons multiply), at every photon position v, with or without χ or a λ.

It is given:

1. The string field theory section differs from this one only by vertical segments and light-field redefinitions. The full neck with the photon-collision face, the μ necks and the cylinder are **not** shown here.
2. The LEDGER vertex list is complete.
3. The light expansion is uniform.

It is not c_half=0. The other conditions in THETA-DRESS still stand.

**Two corrections to THETA-DRESS.**

- **Every N there is twice too big.** `pair` and `pair_edge` use u=(x+1)/2 but `w = w/u`, without the ½ from du. The eight-θ wall is **−2/(2s), not −4/(2s)**, and its "−2" rows are −1. D397 quotes the −4. The zeros are unaffected.
- "I found no placement giving N=0 with all eight θ" is superseded: there are at least three.

## 1. Are ghosts included?

| Number | Ghosts |
|---|---|
| a_H, b_odd | **Complete.** The ghost part is exactly zero (below) |
| ε₁, ε₂ in the local frames | Density computed with matter only. It is complete for closed θ contours and fixed-c ends, and tested against the ghost terms |
| Walls of §3 | The ξ correlators keep every η term, from fixed-c vertices and raised θ |
| N by direct v integration | Matter only, as for ε₁ and ε₂ |

**Why one photon is safe.** F_top has three powers of k and F_bottom has one. Rotation charge then makes each of the three changers supply one unit of k through e^φψ·∂X. None is left for a ghost term or a ∂X∂X contraction, so TOP-REVIEW's competitor can't occur in W²F_top or WμλF_top. PROVED by charge counting. Also checked: with all three changers at free points and every term of (A.28) kept, W²F_top agrees to 1e-14, and the ghost part of both discs is 0.

**Two photons.** Here the charges allow ghosts.

- w and w̄ carry c, and c·c∂ξ=0. That removes the c∂ξ term TOP-REVIEW puts on w.
- A raised θ carries −¼ηb e^(3φ/2) and a total derivative ∂(cξj). The derivative integrates to zero on a closed contour, which leaves η with no ξ, so nothing.
- **Test.** I moved a changer from θ to a free point, where the ghost part is real (0.03 to 2.1 times the density). The BRST identity fails by 10–100% without ghosts and holds to 1e-7 or better with them. This includes eight θ with changers on w, w̄ and two θ, the placement TOP-DISK questions.
- The same argument does *not* cover a raised θ integrated along the open edge.

## 2. One frame: a_H, b_odd and the pair

Each column uses one set of end changers for top and bottom alike. The worst departure from equality is shown.

| Quantity | I: photons and θ | II: w, w̄, photons, θ | III: w, w̄, θ |
|---|---|---|---|
| a_H: W²F_top and its O(χ²) jet | 1e-14 | 1e-14 | 1e-14 |
| b_odd: WμλF_top | 3e-13 | 3e-13 | 3e-13 |
| ε₁: top–bottom pair, each v | 1e-9 | 1e-12 | 2e-11 |
| ε₂: top–top pair, each v | 2e-5 | 2e-5 | 9e-8 |
| ΔA′(0)−ΔB(0) | 0 | 0 | 0 |
| **I = ε₂−b_odd−3a_H** | **0** | **0** | **0** |

For one photon, II and III put a changer on one end only. Frame I has no raised w at all.

- **The χ² term cancels.** With changers on w and w̄, the bottom pair has the same one. It also vanishes linearly in v at the neck, so it adds nothing to A′(0).
- **Residue and cutoff.** The ratio doesn't depend on v or χ. So the whole exchange residue, the heavy contact and the cutoff all move together. BOTTOM-REVIEW's shift of −log 2−½ between strip and x cutoffs is the same for top and bottom, and drops out.
- **Low energy.** I needs s→0, but THETA-DRESS tested s≥1.7. Equality at each v removes that extrapolation.
- **Kinematics.** Complex Lorentz maps take any two null momenta with independent spinors to the ones used.

## 3. The wall

Moving a changer replaces X by ξ. The density then changes by v dG/dv, checked pointwise, and N=2s[G(∞)−G(0)]/residue.

| Placement | Move | N |
|---|---|---|
| (4,0), changers on two θ | each raised θ taken off the wrong photon | −½−½ = **−1** |
| (4,4), changers on w, w̄, θ₀, θ₄ | θ₅, θ₆, θ₇ taken off photon 1 | −½−½−1 = **−2** |
| the same, θ kept to their own photons | none | 0 |

**What this shows.** NUMERICAL:

- The wall is the difference between two θ contour choices. It comes only from v→0 and ∞, where a photon meets w, with the ghosts kept.
- It is not a D3 massless exchange, which would come from v=1. N is the same at s=1.4 and 2.34 to 1e-4, so it has no momentum-expanded partner at the target degree.
- By symmetry alone a contact θ⁸(k₁·k₂)F₁F₂W², two momentum powers below target, is allowed. The local frames have none.

**What it doesn't show.**

- That a physical section lands on the local frame. Contributions at v=1 were dropped by continuation in s, not matched on a compatible collision face.
- The wall at χ≠0, and the (4,0) row with changers on w, w̄ and one θ, or the (2,2) row.

Two ghost ordering signs were each fixed once and then tested elsewhere. The sign for w̄ is not used in this table.

## 4. Accuracy and visibility

- **New point.** At s=2.05 with eight θ, the constant left over is 3e-6 (II) and 5e-7 (I) of the residue. The old 3e-4 was justified.
- **Planted contact.** D394's term at 3e-4 of the residue reads back as 3.0e-4. That shows the accuracy. A contact supported only at the photon collision is not visible in this set-up.
- **Dividing by the residue.** The residue is the product of the two one-photon factors, sign included; THETA-DRESS checked only the size. An error common to top and bottom is invisible, but it moves L, not I.

## 5. b_odd

- 280 cases, over every component and five λ positions, with the end changer on the photon, w, λ or μ: all agree. χ≠0 is included, except with a changer on μ.
- **θ–λ collisions.** Putting θ on the edge and passing λ on either side agrees to 1e-15, with χ≠0 too.
- **Raised θ–μ branch, χz^(−3/2).** For one θ it leaves no finite part. In ζ=√z the integrand is even at a w or μ end, so it has no residue there, and the residues at ±ζ_λ cancel. PROVED by parity, one θ at a time. In the local frame θ never reaches μ.

## 6. The cylinder

- **Right conclusion, better reason.** The dressed photon with its own changers equals the bare one beside w, μ, λ, another photon, and χ. That is a local operator statement, so it shouldn't depend on the surface. Then S₁*=S₁ and S₂*=S₂ before any integral. ARGUED: no cylinder was computed.
- "No boundary term" was too quick. The wall of §3 is one. On the long strip it would be a constant A at lower momentum degree.
- **μ trace: confirmed.** An SU(4) singlet pair needs one χ, so its loop is of order h⁰, against 1/h for w.

## What this rules out

- A mismatch caused by mixing changer placements, as a source of I.
- Omitted ghosts in a_H or b_odd.
- D394's top–top contact in the local-frame disc density.

**Strongest objection to this review.** I chose the local frame because it makes each side of the w neck count correctly. I have not built the string field theory cells, where the photon-collision face and the μ neck impose their own counts. A term there that isn't a field redefinition would escape.

**Best next calculation.** Start from the local frame, where the density is exactly bottom times a constant. Compute the segments to a compatible photon-collision face for top and bottom together. Only their difference matters.

**Leaves open.** Does one section realise the local frame on the cylinder, μ necks included? Can the operator identity be proved from the current algebra, so that no numerics are needed?
