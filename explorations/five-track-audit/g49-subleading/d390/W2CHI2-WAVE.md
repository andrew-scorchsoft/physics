# D390: one real soft dilaton on the W²χ², W⁴F and W⁶ discs

> **Corrected again, 1 January 2027.** [REVIEW-RAISED-LEG](REVIEW-RAISED-LEG.md) reruns the F-on-w table with the index slip and the cut repaired: 0.0014, 0.0013, 0.0034, 0.0039 and 0.0370 at λ=0.05, in the order of the rows below. All still fall like λ². The last is worse at finite λ, and extrapolates to 0.0006. The x₀-integrated values there used the mixed cut and should not be used. **"4.5 and 18 … so it is an endpoint value" is FALSE:** it was the cut. The W²χ² limits stand.

> **Superseded in part, 1 January 2027.** The "fails" for F on the raised w† in §3 was mostly a quadrature error. [RAISED-LEG](RAISED-LEG.md) finds that `F4.nodes` cuts a 1/X edge term in two different ways. With one cut, the misfit of 4.85 and 19.55 falls to 0.026 and 0.023, and a picture-changer segment cancels the smaller q·ε part. So the wave follows the photon rule there too, in the cases run (NUMERICAL). The cut was chosen after the first try failed, and other cut shapes are not yet tested. The "x=0.1 and 0.45" below are code labels; the true values are 1−x≈0.0008 and 0.17. U_R is still unknown.

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Scripts: `check_w2chi2_wave.py` (15 s), `long_w2chi2_wave.py`.

## Verdict

| Disc | Result | Status |
|---|---|---|
| W²χ², full disc | deficit → 0 in the tangent gauge; the named operator gives no O(q)×1/q | NUMERICAL |
| W⁴F, F acting on the unraised w | wave = −1 + photon leg rule, for every cross-ratio and photon position tried | NUMERICAL; also after the x₀ integral at three cross-ratios. The x integral is not done |
| W⁴F, F acting on the raised w† | **counts as non-zero by my preset rule**, in both references; the misfit is a total derivative in the photon position | boundary term not computed |
| W⁴F, what c-number w see (ξ¹ exchange) | −1 + photon rule | CONDITIONAL (§3) |
| W⁶ | no place found for a remainder | argument with gaps (§4) |

**E_avg: nothing found to add.** W²χ² cannot feed it at one mark anyway (P=0). The raised-w† misfit vanishes for c-number w, so it adds 0 directly. If the same missing boundary term also enters the ξ¹ vertex it would change p_R (§3), and that is not excluded. RHO-PARTNERS §3 is therefore not used. This does not prove E=0.

## 1. Criteria

**W²χ². Not blind.** The weight was in DILATON-MARKS and the tolerances are W4-WAVE's (zero below 5×10⁻³, non-zero above 3×10⁻²). I wrote this paragraph after the first numbers.

**W⁴F, written before any W⁴F number and unchanged.**

- Object: {w†, w, w†, w, photon, wave}, h=0, both w†, the photon and both wave halves raised. q=λq̂, k=λk̂, λ→0 at a fixed ratio, so the pole at (k+q)² is kept.
- Expected, per spin structure: −1×(unmarked with F) + (unmarked with F replaced by SOFT-PHOTON's W²F rule).
- Zero: deficit below 2×10⁻² of the largest unmarked entry after extrapolation, falling with λ. Non-zero: above 5×10⁻², stable under grid change, in two references. Otherwise undecided.
- D3 edge: 1/θ coefficient over 2q∥² below 10⁻⁴ of the 1/θ² scale.
- Photon collision: residue equals the W²F residue times the unmarked integrand, to 10⁻³, for each spin structure.

## 2. W²χ²

**Method.** Two zero-picture χ legs integrated along the D(-1) edge displace the D(-1) by r=2πv. The displaced disc has no changer on χ. A direct double integral agrees (4×10⁻⁹), and so does separate code (check_ledger's engine, 10⁻¹⁶).

**The named danger is harmless.** (ℓ∥ψ)(q⊥ψ) has one normal index. Two χψ need an even number. At the D3 edge the 1/θ coefficient over 2a (a=q∥²) is:

- with two χ: zero (3×10⁻⁷ at a=0.1);
- with one χ: 0.39, 0.14, 0.045 at a=0.1, 0.01, 0.001. It is finite and falls like q⊥·χ, so no O(1) piece survives.

**Full disc.** Mark over unmarked, sign flipped. Fixed D(-1) position should give +½.

| a | tangent, χ∥q⊥ | tangent, χ⊥q⊥ | tangent, mixed | normal ℓ, χ∥q⊥ |
|---|---|---|---|---|
| 0.1 | 0.8924 | 0.4416 | 0.6039 | −0.1076 |
| 0.05 | 0.6812 | 0.4683 | 0.5449 | −0.3188 |
| 0.025 | 0.5867 | 0.4834 | 0.5206 | −0.4133 |
| 0.0125 | 0.5423 | 0.4915 | 0.5098 | −0.4577 |
| → 0 | 0.5000 | 0.5000 | 0.5000 | −0.5000 |

**The map, separated.** At every a tested the normal-gauge result is the static weight plus −(v̂·ℓ)(v̂·q). That is REVIEW-SAME-SCALE's r→r−(i/2)ℓe^{iq·r}, and nothing else is left. In the tangent gauge ℓ⊥=0 and the map is absent.

**Two-changer corner: none.** Raising both w instead of both χ changes the answer by exactly ½ at every a. That is the two separate χ-leg half-discs, ¼ each (checked near a leg), so no corner term with two moved changers is left over. With the canonical cut round every leg the weight is −1 in both.

**W²χ⁴** feeds E_avg (P=−½). The fourth order in v gives 0.063, 0.030, 0.015, 0.007, so → 0. NUMERICAL, displaced-brane definition only.

## 3. W⁴F

**Integrand.** Replacing ε by k, or ℓ by q, gives total derivatives (10⁻¹¹). Without the photon it reproduces W4-WAVE's contact integral (10⁻⁵).

**F on the unraised w: passes.** |wave − rule| over the unmarked entry, wave integrated, fixed x and photon position x₀:

| x | x₀/K | 2k·q/q∥², ℓ | λ=0.2 | 0.1 | 0.05 | rule itself |
|---|---|---|---|---|---|---|
| 0.3 | 0.5 | 1.5, tangent | 0.0440 | 0.0111 | 0.0025 | 0.83 |
| 0.3 | 0.5 | 1.5, normal | 0.0438 | 0.0111 | 0.0024 | 1.17 |
| 0.3 | 0.5 | 6, tangent | 0.1187 | 0.0306 | 0.0076 | 2.65 |
| 0.05 | 0.5 | 1.5, tangent | 0.1009 | 0.0261 | 0.0065 | 0.83 |
| 0.99 | 0.5 | 1.5, tangent | 0.2628 | 0.0660 | 0.0164 | 0.83 |

- It falls like λ².
- **Integrated over x₀** (bottom D3 edge), λ=0.3, 0.2, then →0 assuming λ²: 0.151, 0.070 → 0.006 at x=0.1; 0.058, 0.026 → 0.001 at x=0.45; 2.96, 1.32 → 0.009 at x=0.9. The last is large at finite λ because the integrated unmarked entry happens to be small there. All meet 2×10⁻², though from two λ each.
- The symmetric×symmetric part, which c-number w see, also → 0.
- The "rule itself" is order one. It is the tangent hard-tensor response and cancelled Maxwell propagator that [TANGENT-GAUGE](../d394/TANGENT-GAUGE.md) warns about. They are kept, and the string reproduces them.

**Boundary coefficients, F on w.**

| Place | Result |
|---|---|
| D3 edges, 1/θ over 2a | 3×10⁻⁷ to 3×10⁻⁵, falling with step size |
| D(-1) edge | 1/y² has the static weight; 1/y falls as λ² |
| photon collision | matches the W²F residue to 3×10⁻⁴ of its size at λ=0.03, also at 1−x=10⁻⁵. Passes; at λ=0.01 rounding noise takes over |
| ξ¹ vertex {w†,w,ξ¹,F,wave} | 1/y² is −½ for any photon–ξ¹ distance, so it factorises; 1/y falls as λ² |

**F on the raised w†: fails.** The misfit is order one. It has the form C(x,x₀)×(q∧ε), plus q·ε in the singlet, with the same C for two rays. Setting ε=k kills the rule but leaves C×(q∧k), which must be a total x₀ derivative. So C is one.

Integrated over x₀, C does **not** drop out: at x=0.1 and 0.45 its finite part is 4.5 and 18 times the unmarked entry, steady from λ=0.3 to 0.2. So it is an endpoint value, and something must cancel it.

My reading, not shown: the photon meets a leg that already carries a changer, which needs a vertical segment I left out. Raising both w swaps the two classes, so the first table would then cover this one. That step is CONDITIONAL on picture independence. In the first class no moved changer meets the photon, because its one ε is already used on w.

**What c-number w see.** As for W⁴, the contact part drops out and everything is ξ¹ exchange: −½ (bare vertex) −½ + photon rule (vertex with F) − 0 (propagator) = −1 + photon rule. CONDITIONAL on W4-WAVE §2's wall argument, and on no photon–w† wall in the ξ¹ vertex.

**In D394's form.** With flat cuts and one tangent plane, the leftover R-dependent source mark is **p_R=0** (conditional as above). A curved seam shifts q_R by 4a and p_R by 2a, so U_R=q_R−2p_R does not see it. I have no computed q_R: §4 argues for 0. So **U_R=0 is an argument, not a result**. Merged sources are a separate entry.

**θ.** The tangent gauge leaves a tilt λ→λ+mθ with m∝ℓ_m q_I. It is linear in one normal vector and has zero divergence. W⁴F has no second normal vector, so at one mark it gives nothing. Two marks could pair it: open.

## 4. W⁶, by boundary terms only

**Shown:** nothing beyond earlier reports. **Argued:**

1. 1/q needs a strip with L₀∝q∥², so D3–D3. Strips through the two ξ¹ seams have L₀ independent of q.
2. At a D3 edge the tangent gauge removes the photon and scalar terms. What is left is (ℓ∥ψ)(q⊥ψ), and W⁶ has no normal index to pair it.
3. D3–D3 loops at k~q cost O(q²) on W⁴.

**Not shown:** corners with two or three moved changers (W⁶ has three hard ones), GLUED-CHAIN's condition M, massive-level sums, the log δ terms, the integral itself.

## 5. What failed

- The full 4-D W⁴F integral. Errors grow like 1/λ² and small x dominates the cost, so I stopped at three integrations out of four.
- The raised-w† criterion, above.
- **Ordering slip in `check_w4_wave.py`.** `cur2` has `Ti@Vj` where the permutation symmetry of the currents needs `Vj@Ti`. It changes the integrand by 13–35% for a generic polarisation. For the dilaton the commutator vanishes, so W4-WAVE's numbers stand. I have not changed that file.

**Strongest objection.** For real (c-number) w, the whole W⁴F answer comes from the ξ¹ exchange, which I assembled from pieces. The integrated disc I tested well is the part those w do not see. And half of its spin structures fail until a boundary term is supplied.

**Best next calculation.** The vertical segment where the photon meets a raised w†, from ghosts. It should equal minus the endpoint value of the total derivative in §3.

**Leaves open**

- Does that segment cancel C(x,x₀) exactly, and is it absent from the ξ¹ vertex?
- Is q_R zero for W⁶ in this cutoff and gauge, including corners with two moved changers?
- Can the tilt m∝ℓ_m q_I pair with a second mark?
