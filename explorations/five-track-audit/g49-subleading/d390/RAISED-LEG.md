# D390: the vertical segment where a photon meets a raised w†

> **Refereed, 1 January 2027: SOUND GIVEN.** [REVIEW-RAISED-LEG](REVIEW-RAISED-LEG.md) confirms the quadrature error and the main result, with conditions and corrections:
> - **Cut shape.** Once the segment is added, every cut that ignores the photon position x₀ gives the same limit. A cut that depends on x₀ shifts this disc. That should cancel against the Jacobian of the D(-1) position, which nobody has computed. This replaces the strongest objection in §7.
> - **§1 and §2, picture independence: NOT established**, not "nearly met". The comparison used the wrong sign for F and subtracted a derivative that should not be there. With the right sign the two charts differ by (T₁+T₂)B₀/(x(1−x)K²), which is large. It looks like a field redefinition, but that is not shown. The wave test stays in one chart, so it is not affected.
> - **§4.** 4.85 and 19.5 were never converged: a finer x₀ grid gives 27 and 109.
> - **§5.** In W⁴ the triplet falls only from a=0.05 down.
> - **Code.** `recut` now uses n=15; the old n=9 was off by 0.03 on tall tiles.

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Script: `check_raised_leg.py`.

## 1. Criteria, written before any segment was integrated

*Written after the pointwise descent identity on the small disc had been checked (it fixes signs and sizes), but before any integrated number.*

**What the segment is.** Near the photon–w† collision the naive section keeps two picture changers on {w†, photon, w_int}, which should have one. On the wall x₀=δ one changer must jump from w† to a contour round both. The jump is ⟨(ξ(w†)−ξ_contour) …⟩, and only the ηe^φ part of the photon's own changer can supply the η.

**What it must equal.** Let ∫′dx₀ drop powers and logs of δ. At fixed cross-ratio x, for each spin structure,

    ∫′dx₀ [wave − rule] + FP V_wave − rule(FP V_unmarked) = 0.

The unmarked disc needs the segment too, so it is not just "minus the endpoint value of C": the parts of V that go with k∧ε must obey the photon rule by themselves, and the part with q∧ε must equal minus the endpoint value.

| | Calibration, {w†,w,photon,wave} | Main, {w†,w,w†,w,photon,wave} |
|---|---|---|
| Pass | with V the raised-w† chart equals the known answer to 2×10⁻² of the unmarked disc after λ→0, and without V it does not | left side above is below 2×10⁻² of the largest unmarked entry, at x=0.1 and 0.45, two rays, tangent and normal ℓ |
| Fail | above 5×10⁻² | above 5×10⁻², stable under grid and δ changes |
| Undecided | otherwise | otherwise |

Also required: V cancels the 1/δ of the bulk, and with V the unmarked F-on-w† entry equals the F-on-w entry (picture independence, 10⁻⁴).

## 2. Answer

| Question | Result | Label |
|---|---|---|
| Is there a missing segment where the photon meets a raised w†? | Yes | NUMERICAL: matches the bulk pointwise and in 1/δ |
| Does it cancel the 4.5 and 18 misfit? | **No.** That part (q∧ε) came from cutting the D(-1) edge at two different shapes in one integral | NUMERICAL |
| What does the segment do? | It cancels what is left in q·ε: 0.07 to 0.93 of the unmarked entry in the cases below | NUMERICAL |
| With one cut and the segment, is wave = rule for F on w†? | Yes, below 2×10⁻² at λ≤0.1 | NUMERICAL, **after a correction I added once the segment alone had failed** |
| Shift of p_R, U_R and the half-order coefficient from this segment | 0 | CONDITIONAL, a counting argument (§6) |

**Against the preset rules.** The main number passes. The set as a whole does **not** fully pass:

- *Picture independence to 10⁻⁴: not met.* On the unmarked disc, F on w† plus segment differs from F on w by more than the total x-derivative I identified. The remainder is smooth, close to −0.05x/(1−x) (x is the true cross-ratio here, 0.02 to 0.49), where the entries themselves are 0.09 to 0.26. I suspect a photon wall at the unraised w, but have not derived it.
- *The calibration does not discriminate.* The small disc is right with V and also without it, because V's finite part there vanishes as λ². It tests signs and poles, not V's finite part.

## 3. The segment

A raised leg is cV₀+ηe^φV₋₁. Moving the changer from w† to a contour round both points inserts ξ(w†)−ξ_contour, and the one η comes from the photon's own changer. With z=x sn²u and z₀ the photon position,

    V = −2√(2x) (1−z₀/x) ⟨w†(−1), ε·ψ(z₀), w†(raised), wave(0,0)⟩,  added to ∫_δ dx₀.

Other places a changer could jump:

| Place | Result |
|---|---|
| wave meets raised w† | pure 1/ρ, finite part 0. The density is the derivative of this segment with coefficient 1 (error 5×10⁻² → 5×10⁻³ for \|u\| = 0.01 → 0.001) |
| wave at a D(-1) edge | finite on each edge; the two edges cancel to 4×10⁻⁵ |
| corner of those two | pure 1/δ, finite part 0 |
| wave meets photon; D3 edges | powers only, dropped by continuation (argued) |
| photon meets unraised w | no jump needed (argued; see the picture-independence failure) |

**Calibration.** On {w†,w,photon,wave}, moving the changer changes the density by d(segment) with coefficients exactly ±1, error 7×10⁻¹². Integrated, |raised chart − rule| is 0.005 to 0.013 at λ=0.3 and about 0.001 at λ=0.1, in four kinematic cases.

## 4. What the misfit was

V alone left the q∧ε misfit in place, so I looked for my own missing piece first.

- For F on a raised w†, the density near a D(-1) edge has a 1/X term that survives k→0. X is the distance to the edge. Its coefficient is ±4 q·∂X(Y), the D-instanton position tadpole (error 10⁻⁵). F on the unraised w has no such term at this order.
- "Drop log δ" then depends on the shape of the cut. `F4.nodes` in `long_w2chi2_wave.py` cuts at fixed *angle* near the corners and at fixed *X* elsewhere. Mixing them leaves a spurious ∫dr c(r) log r.
- The edge walls in §3 cancel on a cut at one fixed X. So I used that cut everywhere. It has no free parameter.
- Second method: on a toy integrand with a known answer, 0.00106, the old nodes give 0.00781 and the corrected ones 0.00107.

In the author's own set-up, with no segment, the q∧ε misfit goes from 4.85 to 0.026 (x=0.1) and from 19.5 to 0.023 (x=0.45) at λ=0.1.

## 5. Main table

Largest entry of (wave − rule), over the largest unmarked entry. δ is in units of min(K,K′). "One cut" is the bulk alone.

| x | ℓ, ray | δ | λ | old cut, q∧ε | one cut: q∧ε, q·ε | segment, q·ε | **total, worst structure** |
|---|---|---|---|---|---|---|---|
| 0.45 | tangent, 3 | 0.1 | 0.1 | 1.81 | 0.014, 0.139 | 0.141 | **0.003** |
| 0.45 | tangent, 3 | 0.05 | 0.1 | 2.69 | 0.023, 0.107 | 0.108 | **0.003** |
| 0.45 | normal, 7 | 0.1 | 0.1 | 2.78 | 0.024, 0.910 | 0.925 | **0.015** |
| 0.45 | normal, 7 | 0.05 | 0.1 | not run | 0.037, 0.704 | 0.707 | **0.003** |
| 0.1 | tangent, 3 | 0.1 | 0.2 | 1.82 | 0.065, 0.047 | 0.048 | 0.035 |
| 0.1 | tangent, 3 | 0.1 | 0.1 | 1.86 | 0.021, 0.064 | 0.065 | **0.009** |
| 0.1 | tangent, 3 | 0.1 | 0.05 | 1.87 | 0.010, 0.069 | 0.069 | **0.002** |
| 0.1 | normal, 7 | 0.1 | 0.1 | 2.86 | 0.034, 0.422 | 0.428 | **0.010** |

- The λ=0.2 row is above the limit; it falls like λ². The preset rule named no λ for the main test, so I say so here.
- The 0.015 is steady from n=10 to 14 and falls to 0.003 at half δ: a finite-δ effect.
- A coarse grid (n=7) gives 0.03, so the script uses n=8.
- "x" in the criteria, this table and W2CHI2-WAVE is really the code's p=(π/2K)², not the cross-ratio. The true cross-ratio is 1−x = 0.17 at 0.45 and 0.0008 at 0.1. So both points are on the x→1 side, and the small-x side is untested here.

**An index error in two wave engines.** `two` (`long_w2chi2_wave.py`) and `twopt` (`check_w4_wave.py`) contract w labels non-covariantly. The W⁴F density then breaks SO(4) by order one; corrected, it holds to 10⁻⁷. Effect: small deficits such as 0.0131 become 0.0096, and the misfit is unchanged. In W⁴ the singlet is unchanged to six digits and the triplet still falls as a→0. I have not edited those files.

## 6. The ξ¹ vertex

In {w†, w, ξ¹, photon, wave}, ξ¹ is c∂c∂ξe^{−2φ}. On the photon–w† wall the φ charge is at most −1+1−1−2=−3, and it must be −2. If one wave half jumps too, the −1 and +1 cancel again. So the segment is zero.

The 1/X term is also absent at leading order: it falls as λ² (0.006 at λ=0.05) and vanishes at k=0. So the cut problem does not enter either.

Hence this segment shifts p_R, U_R=q_R−2p_R and the half-order coefficient by 0. CONDITIONAL on W4-WAVE §2 and the ξ¹ assembly. **U_R itself is still NOT KNOWN**, because nobody has computed q_R.

## 7. What this rules out, and doubts

- FALSE: "the segment should equal minus the endpoint value" of 4.5 and 18. Most of that endpoint value was not there.
- The "fails" in W2CHI2-WAVE §3 should not be read as a failure of the rule.

**Strongest objection.** The one-cut choice came after I saw the segment fail. A cut δ·f(Y) shifts the answer by ∫c(Y) log f. I argued for f=1 because the edge walls cancel there, but did not show that they compensate for any other f. In its favour: no parameter, and one choice clears every spin structure at two x, two rays and two δ.

**Leaves open**

- Do the edge walls compensate for a cut of any shape? This is the best next calculation.
- What is the −0.05x/(1−x) remainder on the unmarked disc?
- Do other integrals built on these nodes contain a 1/X term that the mixed cut mishandles?
- What is q_R?

No literature search was made for this step.
