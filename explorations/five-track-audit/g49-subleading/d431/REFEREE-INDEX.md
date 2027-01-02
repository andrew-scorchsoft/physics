# Hostile referee report on the index argument (D431)

## Written before reading the argument (from the claim alone)

- A. The index may include boundary or transverse contributions that flat scattering lacks.
- B. A k-dependent normalisation may differ (orbit volume, multicover, M_n).
- C. The background may be blind to part of the coefficient (operator basis ambiguity).
- D. A charged six-derivative operator with an infinite 1/y series may not vanish on the background.
- E. Massless loops, or the log of a generating function, may spoil locality.

Criteria: HOLDS = exact calculation or source, no free constant. CONDITIONAL = follows from a stated assumption I could not derive. GAP = needed inference with no calculation. FALSE = contradicted by a calculation.

## Verdict

2 January 2027, Claude, hostile referee. Not blind: I was told the candidate answer. No specialist has checked this. Run `check_referee_index.py` (2 s).

**It survives as a CONDITIONAL result. As worded, the claim is FALSE in one respect:** K3 and the theta divisor do not by themselves measure the scattering coefficients. They leave a one-parameter loophole. A third input closes it (§4).

| Step | Verdict |
|---|---|
| Charge-one absolute normalisation, curved against flat | **HOLDS** at leading order, sign included for the four-open sector |
| No escape or B-field surface term, k=1 | **HOLDS** at leading order |
| Same, k≥2 | CONDITIONAL |
| Flux sum × η⁻⁶, no mixing at L⁰ | **HOLDS** |
| B₁₄ count and its normalisation | **HOLDS** for k≤3 by a direct D-brane count; k≥4 by duality |
| 1/L² corrections | No contradiction. Vanishing is CONDITIONAL on supersymmetry |
| K3 and T⁶ alone fix H_k | **FALSE** |
| Rank-two count removes the Euler term | CONDITIONAL |
| log(index) = local action, for all y | CONDITIONAL. Weakest step |
| Helicity insertions on the D3 side | GAP, probably harmless |

## 1. Charge one, directly

Near a supersymmetric S, the curved count says log Z contains q∫(c₂(T)−c₂(N)). Its parity-even half is q∫𝓑/64π², where 𝓑 is the bracket in BBG (2.14). I expanded 𝓑 in four general displacements, with random complex null momenta and SO(6) polarisations:

𝓑₄ = −2(s²+t²+u²) × (quartic DBI Lagrangian)/T₃.

Dividing by the DBI amplitude, with T₃=y/((2π)³α′²), the count predicts a ratio **π/4**, in units of (α′²/y)(s²+t²+u²).

SWY's flat integral gives 4π⁴/(16π³) = **π/4**. I recomputed its prefactor from (3.9)–(3.13) and its tensor contraction numerically. I also checked that the first term of (5.3) is DBI with this T₃. Nothing was fitted.

*Gravitons.* The same density gives κ²h²tr(e₁e₂)/16π² for tangential polarisations. That is D381's leading magnitude. I did not recheck D381's odd-coordinate conversion, and D381 fixes no sign.

This says nothing about √g_B.

## 2. Regulator

After the fermions give (w̄w)⁴ and χ gives π³(w̄w)⁻³, the measure is *flat* in W=w̄τw. The weight is exp(−a|W−ζ|²), where ζ is the B-field. So the k=1 integral does not depend on ζ at all. B=0 and the Hilbert scheme agree without a limit.

The region |χ|>Λ contributes Λ⁻⁶, or Λ⁻¹⁴ with four w-dressed waves. There is no surface term at infinity. This answers INDEX-EXACT's "surviving escape", at leading order.

For k=2, I did not redo [CHARGE-TWO](CHARGE-TWO.md)'s integral.

## 3. Flux and the T⁶ index

*Flux.* On Sym²C, K=θ and the extra class is v=θ−2x. Then K·v=0, v²=−2 and (K−v)/2=x is integral. So fluxes (m+½)v are right and give Σq^(m²+m). The lowest flux is never zero, but f~α′/L². Dressing by f² costs α′²/L⁴. The shift f makes in the D(−1) action is of order yα′²/L⁴. Both vanish at fixed y.

*Independent count.* [Chowdhury, Garavuso, Mondal and Sen](https://arxiv.org/abs/1511.06978) count vacua of D2-D2-D2-D6 quantum mechanics on T⁶, which is T-dual to three D4 stacks plus N D0s. They find **12, 56, 208** isolated points for N=1, 2, 3, after removing the T⁶ and dual-T⁶ zero modes. Flux times Hilbert scheme gives 2·(6, 28, 104), the same numbers. No U-duality enters.

*Orbits.* Translations and Wilson lines act freely on pairs (S, points), so each sector has the same T⁶×T̂⁶ factor. No generalised-Kummer quotient arises, unlike S=T⁴. Mass factors M_n/M₀ tend to 1.

## 4. The Euler loophole

Let H multiply c₂(T)−c₂(N), which amplitudes see, and E multiply c₂(T), which they do not. Both stated experiments give H+E=1. So H=1+a/√y, E=−a/√y passes both, for any a. [BLIND-INDEX](BLIND-INDEX.md) is right about this.

INDEX-EXACT closes it with fixed support in a fourfold. Rigid ℙ² with N=O(−1)⊕O(−2) is cleaner. There c₂(T)−c₂(N)=1, so the count ∏(1−qⁿ)⁻¹ forces H=1 and E=0. [Bae, Kool and Park](https://arxiv.org/abs/2402.06526) §6.6 use the same Carlsson–Okounkov exponent in fourfold counting. Theirs is a stable-pair count, with a D8, and the general statement is deferred to a sequel. So its use as the physical index remains an assumption.

[UNIQUENESS](UNIQUENESS.md) excludes E by supersymmetry with varying τ. That route has its own assumption (H3). One of the two is necessary.

## 5. Six-derivative terms

They exist at charge one: [D367](../d367-d6f4/D6F4.md) finds 32π⁴K·stu, and LSWY give D²R² an E_{3/2}. An exact index needs their integrals to vanish.

* **K3:** LSWY's only D²R² structure is u₁₂=−4(p₁⊥)²+(p₁+p₂)⊥². It vanishes for tangential momenta. This is quadratic order only.
* **Quartic in Ω:** stu vanishes for holomorphic waves. But so does *every* SO(6)-symmetric ten-derivative contact, so this is no test.
* **Order Ω⁶:** a generic term such as (Ω·Ω)³ is strictly positive on S. Without supersymmetry the index argument would fail here.

*What rescues it.* Let P be a supercharge preserved by S and the D(−1). Expand the invariance of the charged action to first order in a fermion ψ on the supersymmetric background.

1. The term with δS/δψ vanishes, since δ_Pψ=0.
2. Corrections to δ_P multiply leading equations of motion, and drop out when ψ is a zero mode.
3. What is left says the response to P-partners of zero modes is zero. Those are the supersymmetric deformations, including the overall metric scale.

So each charged integral at order L⁻² is independent of scale. It is also proportional to L⁻². Hence it is zero. At L⁰ the same argument gives metric independence without using the index.

This assumes a local completion with bulk fields and no charged anomaly in P, so it is not a full proof.

*A model.* In the worldline heat kernel on a curve, the supertrace at the next order is ∇²K/3: non-zero at a point, zero when integrated. So an infinite 1/y series is compatible with the index. **No contradiction found.**

## 6. Strongest objection

Everything beyond leading order rests on reading an index as a local action. The index constrains only what survives on supersymmetric surfaces at order L⁰. A √g_B correction to scattering would have to be (a) hidden by E, (b) lost in a non-uniform limit, or (c) produced by a supersymmetry anomaly. Section 4 closes (a), given an assumption. (b) and (c) are uncalculated.

There is also a formal gap. T-duality makes the trace's helicity insertion nonlocal on the D3. Soaking up 8 or 28 zero modes should leave the charge ratio alone, but I found no derivation.

## Exact hypotheses needed

1. On a large compact supersymmetric S, with zero modes removed, log Z_k is ∫ of the local charged action plus flux and positive powers of 1/L. Its coefficients are those of flat scattering.
2. B→0 and R_B→∞ are continuous beyond leading order, for each k.
3. The K3 and T⁶ indices (standard).
4. **Either** the rank-two Carlsson–Okounkov count is the physical index, **or** UNIQUENESS H1–H4.
5. Linear supersymmetry relates four photons to four scalars and leaves one visible structure per sector.

Given these, H_k=σ₋₁(k) at every finite y.

**What would overturn it:** a non-zero √g_B term in the flat charge-one amplitude.

**Required edits to the claim:** say "conditional"; replace "measured by K3 and T⁶" with "K3, T⁶ and one rank-two normal bundle"; cite the direct 12, 56, 208 count.
