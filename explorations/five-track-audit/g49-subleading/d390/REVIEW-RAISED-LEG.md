# D390: hostile review of RAISED-LEG

1 January 2027. Claude Opus 5.6, a fresh agent that did not write [RAISED-LEG](RAISED-LEG.md). No specialist has checked this. Script: `check_review_raised_leg.py` (about 30 s). "x=0.45", "0.1" and "0.9" are code labels: the true cross-ratio is 0.83, 0.9992 and 0.19.

## Verdict: SOUND GIVEN

| Question | Answer | Label |
|---|---|---|
| Was the misfit a cut error? | Yes | NUMERICAL, two methods |
| Does the answer depend on the cut shape? | **Not if the shape is the same for every photon position.** That covers fixed X and the angular cut of the other discs | the primitive in §2 is exact; the limit is NUMERICAL |
| Can any cut shift this disc? | Yes, one that changes with the photon position | NUMERICAL |
| Is that shift physical? | It should cancel against the Jacobian of the D(-1) position | CONDITIONAL (§2) |
| Other tables | W⁴ singlet and W²χ² limits stand. The W⁴ triplet column is wrong but still goes to 0 | NUMERICAL |

**Given:** (a) the cut does not depend on the photon position, or ∫d⁴x with its Jacobian is included; (b) δ→0 is taken last; (c) the picture-independence check is restated as in §5. The strongest objection in RAISED-LEG, that the cut was picked after the event, is answered by §2. I added a third x, on the side not tested before (§4), and it agrees.

## 1. The quadrature error: confirmed

I isolated the term c(Y,x₀)/X with c = ±4⟨q·∂X(Y) ε·∂X(x₀) ττ⟩, and integrated c·log r over the corner tiles myself. Nothing else goes in.

| x, photon grid | Predicted from c alone | Published misfit |
|---|---|---|
| 0.45, full x₀ grid | 19.27 | 19.55 |
| 0.1, full x₀ grid | 4.76 | 4.84 |
| 0.45, δ=0.1 and 0.05 | 1.82, 2.72 | 1.81, 2.69 |
| 0.1, δ=0.1 | 1.85 | 1.86 |

- A separately written one-cut quadrature of the whole wave integral, at a momentum where the D3 edge converges by itself, agrees with `nodes`+`recut` to 0.25%. `nodes` alone is off by 69%.
- **The published 4.84 and 19.55 are not converged numbers.** Doubling the x₀ grid from 6 to 12 turns 19.3 into 109 and 4.8 into 27. They looked steady because only λ was varied. The cause is that the tiles, and so the cut, change with x₀.

## 2. Does the cut shape matter?

A cut X>δf adds (1/4π)∫∫ c log f to the marked disc.

**The key fact.** c already carries q, so at this order the photon enters it at k=0, as ε·∂X(x₀). So c = ∂C/∂x₀, with ε·X(x₀) in C. Both ends of the D3 edge sit on the D(-1), so C=0 at x₀=K exactly, and the finite part of C at x₀=0 is zero. For f=f(Y):

    ∫_δ^{K−δ} dx₀ c(Y,x₀) → −C(Y,δ),   and the segment V carries a 1/X term → +C(Y,δ).

The first is exact. I checked the second numerically: the mismatch halves with δ. So the shifts of bulk and segment cancel. Largest entry over the unmarked disc, δ = 0.1, 0.05, 0.025:

| x, ℓ | Cut | Bulk alone | Bulk + segment |
|---|---|---|---|
| 0.45, tangent | angular near each w | 2.3, 3.7, 6.2 | 0.031, 0.013, 0.005 |
| 0.45, tangent | e^(Y/K′) | 3.5, 6.4, 11.8 | 0.049, 0.022, 0.010 |
| 0.45, normal | angular near each w | 6.4, 10.4, 17.4 | 0.088, 0.035, 0.015 |
| 0.45, normal | e^(Y/K′) | 10.0, 17.9, 33.0 | 0.094, 0.042, 0.019 |
| 0.1, tangent | angular near each w | 2.1, 3.7, 6.6 | 0.035, 0.016, 0.007 |

- **The segment is needed.** RAISED-LEG's finding that one cut alone fixes q∧ε holds only for fixed X (f=1).
- At δ=0.1 a different cut can break the 2×10⁻² limit. At δ=0.025 all of these meet it.

**Which f is right?** Fixed X is *not* the rule used elsewhere. W4-WAVE, W2CHI2-WAVE §2, SOFT-PHOTON and DILATON-MARKS rule (iii) use angular cuts near mixed legs, because a retained w strip must be translation invariant. DILATON.md uses no D(-1)-edge cut, so it picks nothing. The angular cut gives the same limit, so there is no clash.

**If f depends on x₀,** the shift is −(1/4π)∫∫ C ∂(log f)/∂x₀, which survives:

| Cut, x=0.45, δ=0.025 | Shift (tangent) |
|---|---|
| 1+½cos(πY/K′)cos(πx₀/K) | 0.61 (normal ℓ: 0.94) |
| distance from wave to photon | 0.14 |

It is linear in log f, so there is no finite range. A general string-field vertex can depend on x₀, so the single disc is not invariant.

**What compensates.** The shift has the form q_μξ^μ, with ξ^μ=(1/4π)∫∫c^μ log f linear in the photon field. This is equation (1) of [SAME-SCALE](SAME-SCALE.md) with the strip state i = x^μ, the D(-1) position. Moving the join relabels x→x+ξ(w,A(x)):

- Separating strip: ξ^μ∂_μ acts on every factor e^{iq·x} in the product of discs. The wave's tadpole is one of them.
- Strip closed on itself: +∂_μξ^μ, an annulus with the w and the photon but no wave.

Their sum is ∂_μ(ξ^μ …), which ∫d⁴x kills. So the total does not depend on f. This is CONDITIONAL on closure with the D(-1) position on the strip. I did not compute the annulus. With no x₀ dependence ξ=0, and both pieces vanish separately. The shift is also proportional to q, so it drops out when q≪k.

## 3. Other results on these nodes

Only five scripts use them: `check_w4_wave`, `long_w4_wave`, `check_w2chi2_wave`, `long_w2chi2_wave`, `check_raised_leg`.

| Result | 1/X term? | Effect of one cut |
|---|---|---|
| W⁴ contact | none (4×10⁻⁶, fitting noise); ⟨∂X ττ⟩ is odd in X | −0.9528653 → −0.9528622; −0.9756718 → −0.9756659. **The limit −1 stands** |
| W²χ² full disc | yes, exactly −8πa(χ·n)², n along q⊥; one constant cut | rescaling δ by f₀ shifts an entry by 4a log f₀ in size. Limits ±½ stand; finite-a entries depend on the unit |
| W⁴F, F on w | only at order λ² | pointwise deficits fall by a third to a half (§4) |
| W⁴F, F on raised w† | yes | §1 |
| LEDGER W²F² | one constant cut in the strip coordinate | none |

## 4. Index slips: confirmed, with corrected numbers

- **`two` and `twopt` are wrong.** As z′→z, p·ψ(z) p′·ψ(z′) must give the current whose correlator the Ward identity fixes. The published form misses it by order one. RAISED-LEG's repair matches to 2×10⁻⁵.
- **`cur2` is wrong as W2CHI2-WAVE says,** but repairing it changes none of the dilaton numbers I ran.

**W⁴ table (W4-WAVE §1).** The singlet is unchanged to 7 digits. The triplet column should read:

| a | 0.1 | 0.05 | 0.025 | 0.0125 | 0.00625 |
|---|---|---|---|---|---|
| published | 0.045 | 0.027 | 0.015 | 0.008 | 0.004 |
| corrected | 0.0019 | 0.0115 | 0.0102 | 0.0065 | 0.0037 |

- It is not monotonic, because contributions at small and large cross-ratio have opposite signs. The quoted limit "0.0025", from a=0.1 to 0.025, must go. The decay shows only from a=0.05 down. At fixed cross-ratio 0.3 it halves with a (0.0147, 0.0081, 0.0043).
- In support of the repair, the two rays now agree. In the published engine they differ (0.0620 and 0.0629 at cross-ratio 0.3).

**W⁴F table, F on w (W2CHI2-WAVE §3), repaired and with one cut:**

| x | x₀/K, ratio, ℓ | λ=0.2 | 0.1 | 0.05 | published at 0.05 |
|---|---|---|---|---|---|
| 0.3 | 0.5, 1.5, tangent | 0.0253 | 0.0064 | 0.0014 | 0.0025 |
| 0.3 | 0.5, 1.5, normal | 0.0243 | 0.0061 | 0.0013 | 0.0024 |
| 0.3 | 0.5, 6, tangent | 0.0519 | 0.0137 | 0.0034 | 0.0076 |
| 0.05 | 0.5, 1.5, tangent | 0.0613 | 0.0158 | 0.0039 | 0.0065 |
| 0.99 | 0.5, 1.5, tangent | 0.5801 | 0.1462 | 0.0370 | 0.0164 |

All still fall like λ². The x=0.99 row gets worse at finite λ, but extrapolates to 0.0006.

**After the x₀ integral.** The published 0.151, 0.070 (code x=0.1), 0.058, 0.026 (0.45) and 2.96, 1.32 (0.9) used the coarse x₀ rule, no segment and the mixed cut. With one cut the last pair becomes 0.46, 0.32. So its size was mostly the cut, not a "small unmarked entry", and the old extrapolation to 0.009 means little. Use the δ-cut integral with the segment instead: F on w is then off by 0.002 to 0.011 at λ=0.1, falling with λ.

**New: the small-x side.** RAISED-LEG tested only x→1. At code label 0.9 the true cross-ratio is 0.19. Entries are the worst over all four columns:

| ℓ, ray | δ | λ | Old cut | Bulk, one cut | Total with segment |
|---|---|---|---|---|---|
| tangent, 3 | 0.1 | 0.1 | 5.9 | 0.19 | 0.003 |
| tangent, 3 | 0.1 | 0.05 | 5.9 | 0.20 | 0.003 |
| tangent, 3 | 0.05 | 0.1 | 8.2 | 0.14 | 0.002 |
| tangent, 3 | 0.05 | 0.05 | 8.3 | 0.15 | 0.002 |
| normal, 7 | 0.1 | 0.1 | 18.6 | 1.24 | 0.023 |

- It passes, except that the normal row sits just above 0.02. RAISED-LEG's normal row at this δ (0.015) fell to 0.003 at half δ. I did not run that here.
- My first runs at δ=0.05 gave a steady 0.020 that did not fall with λ. The cause was `recut`: its default n=9 is too coarse on tall tiles and is off by 0.03. The δ=0.05 rows use n=15.

## 5. The picture-independence remainder: a wrong sign, and a real extra term

Write λ̂=(E−(1−x)K)/(x(1−x)K), with x the true cross-ratio, and A for F on the raised w†, B for F on w. All of these hold to fitting accuracy (10⁻⁵ or better):

    V=λ̂/K²,   A+B=(1/(1−x)−λ̂)/K²,   A=−∂ₓ[(2 log(K/2)+log(1−x))/K²].

- **The reported remainder is V−A−B = (2λ̂−1/(1−x))/K².** At small x it is −x/(2π²)=−0.0507x. That is the "−0.05x/(1−x)". It is not a missing wall.
- **The comparison had the wrong sign.** Going to the chart with w raised mirrors the disc, and the photon vertex is odd. The log terms at the two ends of the D3 edge settle it: they match between charts only with F on w taken as −B (to 6×10⁻⁵; with + they are off by 2).
- **The "total x-derivative" should not be there either.** The two changer moves cancel in it. Since 2∂ₓa=−2A, subtracting it undid most of the sign error and left something small.
- **With the right sign the difference is large, not small:**

      (raised w†, with V) − (raised w) = (T₁+T₂) B₀ dx/(x(1−x)K²),

  for all 16 spin components, to 2×10⁻⁵ (limited by V). B₀ is the bare four-w spin block. T₁ and T₂ are F acting on the two w at the ends of the photon's own D3 edge.

It has no log and does not depend on the cut. Its form is that of a contact term, F acting on a four-w coupling, as a w field redefinition between the two picture choices would give. **I have not shown that, and have not found the segment that supplies it.** So picture independence on the unmarked W⁴F disc is NOT established. This does not touch the wave test, which compares marked and unmarked discs in the same chart.

## 6. Corrections to apply

**RAISED-LEG.md**
1. §2, "after a correction I added…": add "the limit δ→0 is the same for any cut that does not depend on x₀".
2. §2 and the last list: replace "remainder close to −0.05x/(1−x), suspect a photon wall" with §5 above. In §1, picture independence is failed, not nearly passed.
3. §4: say that 4.85 and 19.5 were not converged in the x₀ grid.
4. §7, strongest objection: replace by §2 above. New condition: cuts independent of x₀, or ∫d⁴x with the Jacobian.
5. §5: in W⁴ "the triplet still falls as a→0" holds only from a=0.05 down.

**W4-WAVE.md.** Replace the triplet column as in §4. Change "0 within 0.0025" to "0.0037 at a=0.00625 and falling; not monotonic: it peaks near a=0.05".

**W2CHI2-WAVE.md.** Replace the F-on-w table as in §4. Delete "its finite part is 4.5 and 18 … so it is an endpoint value". Add that finite-a W²χ² entries depend on the unit of the cut by 4a log f₀.

**Code**
1. `check_w4_wave.py`, `twopt`: `X=X@di; Y=Y@di`, and in the normalisation `X=slash(p)[:2,2:]@di`. `cur2`: `Vj@Ti`.
2. `long_w2chi2_wave.py`, `two`: `X=slash(p)[:2,2:]@iD`, the same for `Y`. Add `recut` to `waveint`.
3. `check_raised_leg.py`, `recut`: default n=15, not 9 (§4).
4. `dz` and `zz` lose most of their digits at height exactly K′/2 (a zero times a pole). No production node sits there, but a test point can.

## 7. Leaves open

- **The annulus {w†,w,w†,w,photon} with the D(-1) position on the strip.** Does its cut dependence equal −q_μξ^μ? This would remove condition (a), and is the best next calculation.
- Which segment supplies (T₁+T₂)B₀, and does it vanish on shell?
- The integral over the cross-ratio of the raised-w† test has not been done.

**Strongest objection to this review.** §2's cancellation uses the segment V of RAISED-LEG and the same matter correlators. An error shared by bulk and segment would not show. And the compensation for cuts that depend on x₀ is an argument, not a computation.

No literature search was made for this step.
