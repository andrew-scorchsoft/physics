# Review of SAME-SCALE: does every marked coupling carry the same a_w?

1 January 2027. Claude Opus 5.6, task "breakscale", asked to break [SAME-SCALE](SAME-SCALE.md). Script: `check_review_same_scale.py` (10 s), with its own engine (bosonised spin fields, not propagators). No specialist has checked this. Sources opened: SWY 2602.21281v1 (A.28), (B.1)–(B.7); [BLIND-MU](../d392/BLIND-MU.md), [MU-SEAM](MU-SEAM.md), [RHO-PARTNERS](RHO-PARTNERS.md), [SOFT-PHOTON-DISK](SOFT-PHOTON-DISK.md), [LEDGER](LEDGER.md).

## Verdict: WEAKENED

**What survives**

- The wall-change theorem, for one mark.
- "A flat wall loses nothing."
- Zero flat-section deficit on both fermion discs, now from a full two-dimensional quadrature.
- I found no non-zero contribution to E_avg.

**What has to change**

1. **The list of couplings is incomplete.** A disc it does not list, {wave, μ̄, w, θ}, is non-zero at q→0 although its unmarked coupling is zero (§3). It is harmless, but "no coupling fails" is too strong.
2. **In the flat section χ is not simply unmoved.** At fixed separation a real wave moves it by a linear map whose divergence is not zero (§4). Its partner is in the pure D(-1) measure, which the report does not test.
3. **"Nothing is added to E_avg" holds only for the discs it covers.** E_avg also needs the smaller discs and two marks (§5).

The pass marks in the script were set after exploratory runs, not before.

## 1. The theorem and its soft spot, H1

The proof is right as a statement with hypotheses. At h≠0 it can be made exact in δS by using (1−e^(−hδS))/h in place of δS.

**Counting rule (PROVED).** Moving a picture changer inserts one ∂ξ. A correlator needs as many η as ∂ξ. With ordinary legs (no ξ or η on them) only the ∂η e^(2φ)b terms of the changers left over supply η, one each. So a segment with k moved changers needs k of the other P−k changers, and

    a corner with two moved changers needs P ≥ 4.                                   (1)

| Disc with one wave | P | Two-changer corner? |
|---|---|---|
| w†wF; μ̄wλF | 3 | impossible |
| μ̄wλ, χμ̄μ, μ̄μF, μ⁴, μ²λ² | 2 | impossible |
| w⁴, χ²w†w, W²F², W³μλ, W²χμ̄μ | 4 | allowed |
| W⁴F; W⁶ | 5; 6 | allowed |

This uses whole correlators, so it holds for all massive levels.

**Corner of a brane edge and a Ramond strip (PROVED for P≤3).** The changer goes to p at the edge and to r on the strip. Averaged over the two halves of the wave, the steps add exactly: (wave→p)+(p→r)=(wave→r). So no point term is needed, and the report's "strongest objection" is removed for every disc it integrated.

**Still open:** H1 on discs with P≥4, and with external ξ¹ legs, where (1) changes. Corners with two Ramond strips can occur there. The general filling argument covers them if those segments are included. Nobody has computed one.

**The ξ¹ leg.** I found no failure. It is algebraic, so moving its wall changes only the horizontal and vertical pieces together. On both fermion discs the 1/δ coefficient at the D(-1) edge is zero, so no logarithm is dropped there.

**Order of limits.** With the D(-1) displaced, so h≠0, the real-wave w†w disc has smooth coefficients through order χ² apart from the known 1/q shift (§4). So the two orders agree there for the dilaton. NUMERICAL.

## 2. Can the wall really be flat?

**Yes, and exactly.** In the region where the wave sits beyond a brane edge, the sewn surface fixes the wall. SWY's cubic (B.1) has f₂(w)f₂(−w)=1, so a wave beyond that leg sits at |z|=1 exactly (PROVED). The wall there is flat at any stub length. Inside the {closed, w, w†} vertex the wall is free. One choice is |z|=constant circles round w and w†, with the wave at e^(iu). It is real and respects exchange.

On the annulus, the same vertex closed on itself starts at the same constant strip length. The one-loop vertex is then defined as the rest. I see no extra condition from the master equation, by the usual recursive filling (KNOWN as a method, not written out here).

**Two conditions**

- The open-string cubics at the D(-1) and D3 edges must have equal radii. SWY give only the D(-1) one. If they differ, the wall must step between them and a_w≠0. The theorem covers that case, so it costs convenience only.
- The same {closed, w, w†} vertex must be used everywhere. The report says so.

## 3. Fermion discs by full quadrature

Generic momenta q=tq₀, q∥²=0.585t². Size of string minus static, in units of the unmarked disc:

| Disc | Wave | t=0.1 | t=0.05 | Ratio |
|---|---|---|---|---|
| μ̄, w, λ | dilaton, normal reference | 0.0348 | 0.0088 | 3.98 |
| | dilaton, reference along D3 | 0.0350 | 0.0088 | 3.98 |
| | general | 0.425 | 0.107 | 3.98 |
| μ̄, μ, χ | dilaton, normal reference | 0.0173 | 0.0043 | 4.00 |
| | general | 0.187 | 0.047 | 4.00 |

So the O(q²) claim is right (NUMERICAL). Before this I compared the integrand with the report's at two points per disc: they agree to about 10⁻¹⁴.

**The disc it leaves out.** The report says the operator at the D3 edge has one index along the brane and one across, "which these legs cannot absorb". The other D(-1) fermion, θ, can absorb it. The edge pole 1/q∥² then meets a numerator of order q²:

    {wave, μ̄, w, θ} → (i/4)(q_m ℓ_I − ℓ_m q_I) × (ψ^mψ^I element),   finite as q→0.       (2)

It matches the quadrature to four figures at two momenta and three references (NUMERICAL; I chose the form after the first runs). None of those references removes it, including the one along the D3. It is the tilt of the D3 relative to the D(-1) frame, a map λ→λ+mθ. By count (1) of the LEDGER it scales as y^(3/8), *larger* than the ordinary Yukawa row.

**Its share of E_avg is 0**, for two reasons. It is linear in an SO(6) vector that no photon can contract. And its map has zero divergence, so it also falls under the theorem. It should still be listed, because two marks can contract that index.

## 4. χ and χ²w†w

**Action.** The retained action depends on χ through hR, χμ̄μ and sources. So moving χ with its Jacobian is a total derivative, given decay. That part is right.

**New: χ²w†w with a real wave.** I displaced the D(-1) by r and expanded through order r². For all three references the result is the static weight plus the map (NUMERICAL, 10⁻³)

    r → r − (i/2)ℓ e^(iq·r) = r − (i/2)ℓ + ½(q·r)ℓ + …                               (3)

- Without the map the disc looks wrong: −0.137−0.163i against a static 0.216, for the normal reference.
- Its divergence is ½q⊥·ℓ⊥=½(1−x). Over all ten positions it is ½q·ℓ=½, whatever the reference.
- So this disc equals its static weight **only together with a Jacobian from the pure D(-1) measure.** If that were missing, |E_avg| would be 2πy|1−x|Q₁. That is of order Q₁y, a contradiction at leading order, not a shift of c_half. [REVIEW-CLOSURE](../d392/REVIEW-CLOSURE.md) and the [fixed prediction](../d392/PREREG-VERTEX.md) test that measure.

**χ as a string leg.** Cutting out the region where the wave touches χ returns +ω/2 per leg, from ∫Re(z−x₁)⁻²=−π/2 over the half-disc. That cancels −ω, so the flat-section value is 0, as the report's normalisation needs. Derived by hand at leading power, for the isotropic part only. I did not run the five-point integral.

## 5. What it says about E_avg

- **No double use within one mark.** In a flat section no Jacobian is needed. In a curved one the shift and Jacobian cancel. Use one or the other. Quoting both as separate evidence would be double counting. Part I is Stokes, so only Part II is evidence.
- **Part II covers two fermion discs here, and the photon disc in the report.** All are leading-size rows. E_avg reads one mark at relative order y^(-1/2), so it also needs W⁶, W⁴χ², W²χ⁴, W⁴F, the fermion discs of that size and the annuli with a real wave. None follows from these.
- **With every one-mark deficit zero, A_d=yF_y and E_avg is A_dd−(y∂_y)²F.** That is a two-mark statement. H4 excludes two marks. At second order X₁ also acts on the other marked action, so the joined vertex must shift by X₁·∂S₂+X₂·∂S₁ as well. LEDGER's power count puts most of these cross terms below the needed order, but that is a count, not this theorem.

## What was tried and did not break it

Mixed edge/Ramond corners, flat walls in SWY's own cubic, four polarisations, both fermion discs, D(-1)-edge logarithms, h before q, and χ² with a real wave.

**What this rules out.** A deficit at O(q⁰) from the μ̄wλ or χμ̄μ disc, and a missed two-changer corner on any disc with P≤3.

**Strongest objection to this review.** The quadrature uses one spinor component per disc and one momentum direction. I did not check photon discs with θ, where the map in (2) must appear too.

**Best next calculation.** A disc with P≥4 and a real wave, including the two-changer corner: W⁴, then W⁴F. That is the first place H1 can fail.

**Leaves open.** Does the pure D(-1) measure supply exactly ½q·ℓ for a real wave? Does (2) leave anything once a second wave can contract its free index?
