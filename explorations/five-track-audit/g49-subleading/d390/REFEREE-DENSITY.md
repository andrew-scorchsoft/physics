# D390: hostile review of COMMON-DENSITY

1 January 2027. Claude Opus 5.6, task "refdensity". No specialist has checked this. Script: `check_referee_density.py` (2 s), all code my own.
Opened: [COMMON-DENSITY](COMMON-DENSITY.md) and its script; SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§2, 3, App. B; Agmon et al. [2205.00609v1](https://arxiv.org/abs/2205.00609v1) §§2.2, 2.5, 7; Sen [1508.02481](https://arxiv.org/abs/1508.02481) §4.3; Erler [1610.03251](https://arxiv.org/abs/1610.03251) §4; D312 GOLDSTINO and EXTENDED-BV, D315 NEGATIVE, [REVIEW-CONTROLS](REVIEW-CONTROLS.md).
I wrote my own diagram list from SWY §§2–3 before opening the proof.

**Deciding rule.** WRONG: a half-order piece with external legs that differs between rows. GAP: a step that needs more than S1–S4. SOUND: neither.

## Verdict: SOUND given S1–S4

e₀=2c, e₁=c, e₂=0 follows. I found no missing diagram. Four things need changing:

1. **Step 1 skips a case**: the θ=0 slice can depend on the external legs. I closed it (§1).
2. **S2 is an assumption, not a theorem**, in any paper I opened. A weaker and more standard statement is enough (§2).
3. **Equation (5) is incomplete.** D′ alone is not physical. The number is ε₂−D′ (§3).
4. The table's χμ̄μF vertex does not exist: a dotted triplet has no partner there. Harmless.

This does not show c_half=0. S4 (that is, H1) and the controls are untouched. The script checks §1's tables, the negative weights, (1) in a toy chart, (2) and §4. The lemma and (3) are by hand.

## 1. The steps

**Step 1, charges and counting.** The right charges are used. Q⁺ with an undotted index is broken by the D(−1) and kept by the D3 (SWY, text after (2.20)). Dotted photons are annihilated by Q⁺ (SWY (3.7)). In the ++−− amplitude the two other photons carry η⁴ each, so the degree is 8 and δ⁸(q) uses it all. The integral over x and θ is counted once, as δ⁴(P)δ⁸(q).

**What was skipped.** The string θ need not shift by exactly ε. It can shift by ε·M(m, legs). Then the exact statement is

    A = δ⁸(q) ∫dm [density at θ=0] × det M(m, legs).                             (1)

The note says what is left is "a Jacobian with no external legs", without a reason. Agmon's thesis finds such a factor for a pure D(−1), fixed by a disc *with* a closed leg (as read in D312 GOLDSTINO §2; I did not reopen it). So this needed checking. By exact group characters, M−1 starts at these relative powers of y:

| Legs in M | Cost |
|---|---|
| none (w̄w, χ², ξ¹) | ½, common to all rows |
| one dotted photon | 1 |
| one bottom scalar | 1 |

So the claim is right. **PROVED** as power and symmetry counting.

**Step 2.** At θ=0 every weight-¼ and weight-¾ vertex has zero singlets, with up to four legs. So two quarter-orders cannot combine. At θ≠0 they can, but (1) needs only the slice.

**Steps 3–4.** Using real singlets of SU(2)×SU(2)×SU(4)×U(1), not just centre charges, I get the same list:

| Legs | Half-order vertices |
|---|---|
| one dotted photon | W⁴, W²χ², Wμλ, W²ξ¹ |
| two photons | W² |
| one bottom scalar | W², χ², ξ¹ |
| three or four photons; scalar with anything else | none |

Topologies I tried to add:

- *Annulus with photons.* One photon and no light legs has no singlet. With W² it costs 1. Two photons cost at least 1.
- *D(−1)/D(−1) annulus.* No external leg at half order, so common. Exact shifts leave nothing at W⁰.
- *D3-only surfaces.* A two-photon disc emitting one D3 photon, joined to W², would be half order **with a pole 1/s**. World-sheet twist makes the three-photon disc vanish, and the D3-scalar version too. With twist-symmetric vertices this holds off shell. This is the one dangerous case, and it is zero. The four-photon disc costs 1.
- *Bottom scalar turning into a D3 photon on the D3.* Half order by count, and zero: no gauge-invariant mixing. It sits inside the scalar's W² disc, whose closed form has no pole.
- *Ghosts and gauge volume.* A leg on the gauge-parameter disc needs W² as well, so it costs 1. ξ¹ carries weight ½ and appears only as listed.
- *Leading vertices beyond the saddle.* All have weight 0 and are integrated exactly.

**Step 5.** Correct. One on-shell dotted photon has no invariant to depend on, so it is exactly linear in F. The pair's triplet part cancels by Bose symmetry.

## 2. Axiom S2

**What the papers use.**

- SWY assume the leading relation between string and collective θ: footnote to (2.11), "only expected to hold at the leading order". They warn that the θ boundary condition is not well defined with off-shell vertices, and use it only with on-shell ones.
- Agmon et al. use the contour argument on shell. Their §7 says a string field theory calculation would *verify* the supersymmetry, "not at all manifest" there.
- Sen derives a linear Ward identity for **integrated** amplitudes, (4.24)–(4.27), from a global gauge parameter with Q̂Λ=0. That is not covariance at fixed θ. It is proved for closed strings, without a D-instanton.
- Erler (4.7) shows that open-string supersymmetry closes only up to gauge transformations and terms vanishing on shell. So S2 as written, a pure shift plus a leg rotation, is not guaranteed.

So S2 is a **CONJECTURE** in this setting.

**A weaker condition is enough.** Write EM for: the combined action, with constant ghosts ε of Q⁺ included, obeys the quantum master equation, and field changes leave no surface term. The lowest θ, ε term is θ\*ε.

*Lemma (PROVED given EM, order by order in y^(−1/4)).* (1) holds, with no need for off-shell closure.

*Proof.* Pull out e^{θ·q}. Let N count θ and ε, finite at each weight. In the linear operator on perturbations of S, ε∂_θ, the light-mode part and q·∂_θ\* all keep N, and h=θ∂_ε anticommutes with the last two, so {D,h}=N there. Only ∂_θ∂_θ\* lowers N. Working down from the largest N, every term with N≥1 is a canonical change generated by some K with N(K)≥1. Such K close under the bracket, which removes one θ and one θ\*. The integral does not change under them. At ε=0 the closure-failure terms, which all carry ε, drop out. At θ=0 K vanishes and only its θ divergence survives. That comes from θ\*θf terms and gives det M. ∎

Induction starts at the lowest weight. The dangerous θ⁸w̄w at y^(+1/2), and θ⁶μ̄μ at y^(+1/4), could only be removed by a field shift of negative weight. Symmetry allows just one, ξ¹→ξ¹+θ⁸, which disappears once ξ¹ is integrated. So EM **forbids** both, where D315 needed a test amplitude.

**Is EM true?** ARGUED. Putting Sen's global parameter Λ in as a constant closed-string background of the open-closed master action should give it, since {Q⁺,Q⁺}=0 on ordinary momentum states. Nobody has shown that Λ extends past leading order with both branes present. Obstructions would be zero-momentum closed-string poles and surface terms at large w, χ.

## 3. D′ and equation (5)

**Correction.** Equation (5) leaves out wrong pair terms for dressed photons (ε₁ top–bottom, ε₂ top–top). REVIEW-CONTROLS includes them: −d′+(40/3)ε₁−(17/3)ε₂, which I rederived. I add that Bose symmetry of the four-photon superamplitude forces ε₂=2ε₁. Otherwise the answer is not proportional to s²+t²+u². So, PROVED as algebra:

    c_half/m₂ = (t_χ/2 − D′ + ε₂)/3.                                             (2)

A θ-dependent rescaling w→(1+βF_top)w changes D′ and ε₂ equally. **So D′ on its own depends on the scheme**, and "one number would matter: D′" is FALSE. Under EM, (2) vanishes.

**The W²χ²F disc with four θ.** Put the three picture changers on w, w̄ and the photon. The ψ^a∂X^a part of a changer vanishes at each, as in SWY (B.3). The two χ legs are plain ∂X^a at zero momentum. They can then contract only with each other, so

    integrand{W²χ²F_top θ⁴} = χ²/(x₁−x₂)² × integrand{W²F_top θ⁴}.              (3)

The same holds with no θ. The ratio is SWY's (3.8)/(3.7) at every point of the χ integral. **Derived by hand at integrand level, not checked numerically.** Moving one changer onto a mixed strip gives no extra term, since a single ψ∂X leaves an uncontracted χ.

What can remain from this disc:

- The cut where χχ meets w may depend on the θ positions. That is a shift in strip length, which is the rescaling above. It drops out of (2) if all discs share one cut, as in [SAME-SCALE](SAME-SCALE.md). CONDITIONAL.
- χχ→ξ¹ followed by {ξ¹, w, w̄, F_top, θ⁴}. The θ current has a simple pole at ξ¹. I did not evaluate it.

**No endpoint terms.** At w the current goes as z^(−1/2), and the D(−1) arc reproduces the photon residue (π in the simplest case, checked). Simple poles, as at χ, cancel between upper and lower half-circles because Q⁺ is broken on that edge.

**Not computed:** WμλF_top and the constant ε₂. So D′ is not fully bounded.

## 4. Claim (c)

Right, but the reason given is too short. A bulk line between a two-photon D3 disc and the D(−1) goes as 1/x_⊥⁴. At SWY's separation that is worth a **full power of y**, and would bring the cost down to zero. It does not happen only because short distances belong to the retained open strips. The leftover closed line has a stub and equals 1/(128π³l²) at x_⊥=0. Its first non-analytic term is s² log s, four momenta above the target. So (c) rests on S4, and holds given it.

## 5. What this rules out

A missed half-order topology with external legs. Two quarter-orders combining. A leg-dependent θ Jacobian at half order. Off-shell failure of the algebra as a separate danger, given EM. D′ as a physical number on its own.

**Strongest objection to this review.** The lemma is formal. It assumes no surface terms and that EM survives the replacement of the ghost pair by ξ¹. If EM fails, (2) is the only way I see it reaching c_half through the dressings.

**Best next calculation.** ε₂−D′ in one scheme. That is the separated cylinder with two θ-dressed photons, eight λ and eight θ, compared with the undressed one (REVIEW-CONTROLS (3)). It is on shell, avoids w, and gives the invariant directly. Dressing W²χ²F alone, as COMMON-DENSITY suggests, would measure a scheme-dependent number.

**Leaves open.** Does the global supersymmetry parameter of the D3 background extend to first subleading order once a D(−1) is present? If it does, S2 is no longer needed.
