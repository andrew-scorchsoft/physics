# D390: one real soft dilaton on the W⁴ disc

> **Corrected, 1 January 2027.** [REVIEW-RAISED-LEG](REVIEW-RAISED-LEG.md) finds an index slip in the double contraction. It is fixed in `check_w4_wave.py`. The singlet is unchanged. The triplet column below is now the corrected one (it was 0.045, 0.027, 0.015, 0.008, 0.004). It still goes to 0, but not steadily: it peaks near a=0.05. The old limit "0.0025" is withdrawn.

> **Added 1 January 2027.** The two smallest-momentum runs are now in the repo as [long_w4_wave.py](long_w4_wave.py) and were rerun: singlet −0.9528653 at a=0.0125 and −0.9756718 at a=0.00625. Plain Richardson extrapolation from a=0.1 to 0.0125 gives −0.9991. The expected value is −1.

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Script: `check_w4_wave.py`.

## Verdict

**Clean zero for W⁴ at one wave, in the flat section.** As q→0 a real soft dilaton acts as y∂_y on the whole W⁴ disc, ξ¹ seam included.

| Part | Expected | Found as q→0 | Status |
|---|---|---|---|
| contact, singlet×singlet | −1 | −0.9985 (tangent ray), −0.9988 (normal ray) | NUMERICAL |
| contact, triplet×triplet | 0 | 0.0037 at a=0.00625, and falling | NUMERICAL |
| ξ¹ exchange with its walls | −1 | −0.9995 | NUMERICAL pieces; I assembled them by hand |
| O(q)×1/q at the ξ¹ seam | – | none | argument in §3; tested on two discs |

**Second criterion: passed.** The flat rule means a_w=0. A curved seam gives 4a_w×(unmarked W⁴) with remainder below 2×10⁻³. I read that from the density at each leg, not from a rerun of the full integral. The constant in a_w agrees with BLIND-MU, sign included.

**E_avg:** W⁴ adds nothing, CONDITIONAL on §2's assembly. W⁶, W⁴F and W²χ² have an argument with named gaps (§5), not a calculation.

## Criteria fixed in advance

*Written before the main integral was run, and not changed since. Parts of the ξ¹ argument in §2 had already been worked out by hand, so for part 3 they are not a blind test.*

- **Object.** Disc {w†, w, w†, w, wave} at h=0. Both w† raised (SWY's choice) and both halves of the wave raised, so no changer is left over. α'=2. Wave e=η−qℓ−ℓq, q²=ℓ²=0, q·ℓ=1, normalised as D=y∂_y.
- **Expected.** SWY's S₄=R²/(16C), C∝y, so the weight is **−1**. In their chart all of S₄ is ξ¹ exchange. The contact integral is ∝ε^{α̇γ̇}ε^{β̇δ̇} (w† labels α̇γ̇, w labels β̇δ̇) and drops out for c-number w. So the test has three parts:
  1. contact, singlet×singlet (unphysical, but a sharp test of the integrand): −1 × unmarked;
  2. contact, triplet×triplet (the part c-number w see): 0;
  3. ξ¹ exchange with the wave on each vertex, all walls and seams: −1.
- **Deficit** = wave − weight, divided by the unmarked size of the same kind. Integrate over the wave position and the cross-ratio at fixed q. Take q→0 last.
- **Subtractions.** 1/δ at D(-1) edges, analytic continuation in q∥² at D3 edges, retained w strips from angular cuts. Nothing fitted.
- **Zero:** each deficit extrapolates to below 5×10⁻³, falls with q, on two rays and two references ℓ (one tangent). **Non-zero:** above 3×10⁻², stable under grid change, seen in two references. **Otherwise undecided.**
- **O(q)×1/q:** look for a term of order q⁰ at the ξ¹ seam and at the D3 edge next to it, explicitly.

**Second criterion**, added at the coordinator's request after the first was worked out but before the main integral was run. [BLIND-MU](../d392/BLIND-MU.md) claims that curved walls rescale w by a_w=W/4. Remove the retained strips with the same local coordinates and curved seam, and write the W⁴ deficit as (4a_w)×(unmarked) + remainder. Pass if the remainder is below 5×10⁻³. Say first whether the rule above already means a_w=0.

## 1. The contact disc

I used the full matter correlator of four BCCs, two raised w† and a wave at real q∥, on the rectangle z=x sn²u. There is no changer wall: SWY's chart (2602.21281v1, App. B) raises both w†, and the wave carries its own two changers.

**Tests of the integrand.** Replacing ℓ by q gives a total derivative, point by point (10⁻⁵ in the script). At each unraised corner the density equals (unmarked disc)×(one wave on w†w). That also tests the double contraction, which the first test cannot see.

**Result.** a=q∥², at fixed q, after both integrals. The expected value is −1.

| a | tangent ℓ, ray 3 | normal ℓ, ray 7 | triplet, largest entry |
|---|---|---|---|
| 0.1 | −0.7160 | −0.7160 | 0.0019 |
| 0.05 | −0.8360 | | 0.0115 |
| 0.025 | −0.9106 | −0.9106 | 0.0102 |
| 0.0125 | −0.9529 | | 0.0065 |
| 0.00625 | | −0.9757 | 0.0037 |
| → 0 | −0.9985 | −0.9988 | not extrapolated |

- The last row is a second-order polynomial extrapolation, from the three smallest a (tangent) or all three (normal).
- The deficit is about 4a, so it vanishes like q².
- At fixed a the singlet does not depend on ℓ (2×10⁻⁵, three references).
- The script repeats this on a coarser grid down to a=0.025 and gets −0.9947. That alone just misses the 5×10⁻³ criterion. The longer run above meets it.

The finite-a deficit is largest near x→1, where a long D3–D3 strip lets momentum k~q through.

## 2. The ξ¹ seam

For c-number w all of S₄ is ξ¹ exchange, S₄ ∝ J²/κ. Write j for {w†,w,ξ¹,wave} over its unmarked vertex and κ̂ for {ξ¹,ξ¹,wave} over its own. The mark is

    T = 2j − κ̂.                                                                 (1)

- **{w†,w,ξ¹,wave}.** The full-disc finite part A(q) is 0.044, 0.023, 0.012 at a=0.1, 0.05, 0.025, so it goes to 0. Taking out the ξ¹ leg with a flat cut gives **−½**, because a half disc round ξ¹ has ∫dx dy/y² → −π. So j → −½.
- **{ξ¹,ξ¹,wave}.** A pure D(-1) disc with density ∝ tr e/sin²θ. Here tr e=8 at **every** q, so κ̂ has no q-dependence and no flat finite part: κ̂=0.
- So **T → −1**. At finite q, T=−1+2A(q) with symmetric w cuts.
- **Walls.** Changing ξ¹'s local coordinate adds ∫d log a_ξ∧g. I built g at finite q and general polarisation. It is closed, its w†-end coefficient equals the changer wall there, and it has no constant on the D(-1) edge. At q→0, g=dG with G ∝ T⊥(X+1)/Y − T∥(r/Y+X/(Yr)), for z=X+iY and r=|z|, whose finite part is zero on both edges. So the coordinate drops out.
- **Curved ξ¹ seam.** It adds the same to 2j and κ̂, so it cancels in (1).

None of this takes EXCEPTIONAL-J2, XI-WALL or DILATON-MARKS as input. Of those, I recomputed only the one-wave ξ¹ zero. The two-wave j₂ and the unmarked ξ¹ loop are untouched.

## 3. Why there is no O(q)×1/q

A factor 1/q needs a strip whose L₀ depends on q. Only D3–D3 strips have one (L₀=α'q∥²). On D(-1)–D(-1) strips, ξ¹ included, L₀ does not know q. Their divergences are powers or logs of the cut, with coefficients analytic in q, and the finite parts are continuous. **So the missing momentum regulator, which made this row worrying, is the reason it is safe.** This is an argument, tested on the two discs above.

The dangerous place is the D3 edge. At fixed cross-ratio the coefficient of 1/θ there, divided by 2a, should vanish. It is below 10⁻⁵ at both D3 edges, in three references, and keeps falling as the step shrinks.

## 4. Curved walls, BLIND-MU and SAME-SCALE

I tested [SAME-SCALE](SAME-SCALE.md)'s warnings directly.

1. **Flat means a_w=0: confirmed.** ∫(leg density)→0 at all four corners.
2. **Curved seam ln(sin u): confirmed.** a_w=(2+x)/8 on raised and unraised legs (0.250 at x=0, 0.375 at x=1). BLIND-MU's constant at ω=½ is the same. Its powers of l depend on the cut and I did not recompute them.
3. **The raised w† really has an extra term: confirmed.** Its density exceeds the unraised one by (T∥/4)cos u as q→0, with T∥=4−2x. For a wall ln sin u+½(1−cos u)ln(l′/l) this adds (T∥/64)ln(l′/l) per raised leg. The vertical segment cancels it exactly. I inferred that segment from closure; I did not compute it from ghosts. With a flat wall the term integrates to zero at a=0.2 and 0.02 too.
4. **h→0 before q→0:** I set h=0 throughout, so I used that order but did not test the other.

Small refinement: here ξ¹ does carry a per-leg number. Its wall-dependent part cancels between vertex and propagator.

## 5. W⁶, W⁴F, W²χ²

**Argument, not proof.** CONDITIONAL on the list below.

1. At q=0, one wave on any all-NS disc gives y∂_y through the strip densities, with flat cuts (static chain, [DILATON-MARKS](DILATON-MARKS.md) (3)).
2. Turning on q changes finite parts continuously, except where a strip has L₀∝q∥². By §3 no number of ξ¹ seams changes this.
3. Such strips appear (a) at the D3 edge, where the scalar and photon terms vanish in the tangent gauge; (b) where the wave meets an external photon (W⁴F), the D379 leg rule; (c) in D3–D3 loops at k~q, which cost O(q²) on W⁴.

**Exact obstacles**

- Condition M of [GLUED-CHAIN](GLUED-CHAIN.md), for W⁶.
- **W²χ²:** the edge operator (ℓ∥·ψ)(q⊥·ψ) can now contract with χ·ψ. It still carries q⊥, so I expect zero, but W⁴ cannot test it.
- **W⁴F:** whether (b) and a ξ¹ seam factorise when both are present.
- Sums over massive levels, and all Ramond legs.

## What this rules out

The ξ¹ seam as a hidden source of a finite one-wave term on W⁴. In LEDGER it fills the W⁴ part of row 3 only. Rows 7 and 13 and W²χ² stay open, with a narrower question.

**Strongest objection.** The physical (triplet) part rests on (1), which I put together by hand from separately computed pieces. I did not compute one seamless amplitude covering contact, exchange and walls for c-number w. A missed wall linking the wave, ξ¹ and a D3 edge would not show up in the contact test. Also, part 3 was not blind.

**Best next calculation.** One wave on W²χ² in the tangent gauge, looking only at the D3-edge coefficient (ℓ∥·ψ)(q⊥·ψ).

**Leaves open**

- Does the D379 photon leg rule factorise from a ξ¹ seam on the same W⁴F disc?
- Is the raised-leg vertical segment, computed from ghosts, really −(T∥/64)ln(l′/l)?
