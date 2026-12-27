# Referee's report on K01

27 December 2026. One AI referee. I read arXiv:2309.07236 (both versions, TeX) and worked out Q0292 before I opened the K01 report or script. No specialist has checked any of this. I read the arXiv text, not the journal's typeset pages.

## Verdicts

| Claim | Verdict |
| --- | --- |
| Q0292: the total exponent can't change sign, so the returning coherence is a slip | **HOLDS** (PROVED within the paper's own set-up). Wording needs fixing: it's the total, not the rate |
| Q0292: main text about 6,000 times too large at r = 1.2, angle π/2 | **HOLDS** for the printed formula (5,977). The curve in the paper's figure is 4,727 times too large |
| Q0292: r of about 5.6 for the claimed 1% loss | **HOLDS as a like-for-like swap** (5.56 from the printed formula, 5.44 from the figure). Not a prediction, see below |
| Q0292: "we don't know where the slip came in" | **Can be improved.** One replaced term accounts for two of the three coefficients exactly |
| Q0299: stretching in time changes nothing | **HOLDS** (PROVED) |
| Q0299: T⁴ for branches flying apart and back | **HOLDS with a missing condition**: ΔQ must grow as the square of the separation |
| Q0299: coefficient 0.148 | **HOLDS**, and is exactly (ln 2 − ¼)/3 = 0.1477157 |
| Q0299: "even then the sharp cut overshoots" | **FALSE as a general statement.** It depends on what T means and compares two different histories |
| Q0310: same Γ in every frame | **HOLDS** (PROVED for fixed conserved histories) |
| Q0310: 1 − 5V²/14 and 1 − V²/14 | **HOLDS**, exact fractions confirmed by algebra |

## Q0292, worked out from scratch

**Set-up.** The paper has dS₂/dt = Γ₂₂(t) S₂, so S₂(τ) = S₂(0) e^Γ with Γ = ∫₀^τ Γ₂₂ dt. A negative Γ means loss. For the spin-1/2 loop its eq. `eq:fermionGamma` is

Γ₂₂(t) = −κ²m²v⁴ ∫ d³p/((2π)³2p) I(p) ∫₀^τ dt′ Re[u(t)u\*(t′)], with u = e^(−iωt) cosh r − e^(−iφ) e^(iωt) sinh r.

**(a) Total over the closed loop.** v⁴ is constant, and both times run over the same range. So the double time integral is |∫₀^τ u dt|², and

|∫₀^τ u dt|² = (4 sin²(ωτ/2)/ω²) [cosh 2r − sinh 2r cos(ωτ − φ)] ≥ (4 sin²(ωτ/2)/ω²) e^(−2r) ≥ 0.

The intensity I(p) isn't negative. So **Γ ≤ 0 for every angle, strength and cut-off**, even if r and φ vary with frequency. The massive-body case works the same way with a real weight ξ₁² − ξ₂² under the integral.

This doesn't rest on the paper's approximations. For any state of the waves and a fixed linear source, the coherence left is |⟨e^(iX)⟩| with X Hermitian, and that can't exceed 1.

**(b) The rate at one moment.** Γ₂₂(t) does change sign. At r = 2 and φ = π/2 it's positive for parts of the loop. That's allowed. It isn't what the paper plots: Γ in its formula and figures is defined as the integral over the loop. Also, the paper's rate at time t already includes later times up to τ, so its value part-way through the loop isn't a physical growth of coherence.

**(c) Difference from no squeezing.** This may have either sign, because squeezing can lower the noise by up to e^(−2r) at one frequency. But the paper doesn't subtract the unsqueezed part, so this can't explain its positive values. With its cut-off the total loss is below the unsqueezed one only for weak squeezing: some angles at r = 0.5, none at r = 1.

**The squeezing convention doesn't rescue it.** The paper swaps in the squeezed mode function at x = 0, with one r and φ. Pairs (p, −p) give the same thing there. A different phase convention only shifts φ, and the bound holds for all φ. Standing or travelling waves change the weights, never the sign.

### Numbers

Factor out κ²m²f_ref²A²v⁴τ⁴/π and cut off at f = 1/τ:

| | cosh 2r | sinh 2r cos φ | sinh 2r sin φ |
| --- | --- | --- | --- |
| Exact, both times first (method A) | −0.00227793 | −0.00085714 | +0.00084613 |
| The paper's own Γ₂₂(t), integrated numerically (method B) | −0.00227793 | −0.00085714 | +0.00084613 |
| The paper's last appendix, with e^(2r) for cosh and sinh | −0.0022 | −0.00085 | +0.00084 |
| Main-text closed form as printed | −0.90352 | +5.84146 | −7.86540 |
| Main-text figure, fitted from its pixels | about +0.77 | about −5.71 | −7.87 (used to set the scale) |

A third check drives one squeezed mode in Fock space with no kernel at all. It matches the formula to about 10⁻¹⁴, and the coherence never exceeds 1.

The correct angle part is 0.53 of the steady part, so there's no sign change. The printed one is 10.8 times the steady part.

### Where it goes wrong

- The printed Γ₂₂(t), with df/f⁴, is **right**. The next equation, the closed form for Γ, is wrong. So the error is in the last integration, not in the physics that leads up to it.
- At ΩIR τ = 1 the correct cosh term is −(1 + 4π²Ci(2π))/48π, and the correct cos φ term is (1 − 4π²[Ci(2π) − 8 Ci(4π)])/48π. The printed ones have 3 + 4π² and 3 + 28π² in place of the 1, and the Ci terms have the opposite sign.
- **Likely cause.** The inner frequency integral is sin y/3 + y cos y/6 − y² sin y/6 + y³Ci(y)/6, with y = 2πΩt. Replace sin y by y in the third term only, and both the cosh and cos φ coefficients come out as printed to every digit, apart from an overall minus sign. y runs up to 4π, so sin y ≈ y isn't allowed.
- **The figure uses that minus sign.** Its steady and cos φ parts have the opposite signs to the printed formula, and match the "replaced term" version. So the print also has a sign misprint in two terms, and the plotted curve has the replaced term.
- This is an inference from matching numbers. We haven't seen the authors' working. The same replacement doesn't explain the sin φ coefficient 18π − 14π³. The −14π³ is right on its own, but the matching sine-integral part is missing.
- No choice of cut-off saves the printed form. For ΩIR τ → 0 its cosh and cos φ terms tend to half the exact ones, and its sin φ term to three quarters.
- Versions 1 and 2 have the same formula and appendix numbers. Version 1 says "Positive decoherence is observed", version 2 "Positive decoherence rate". INSPIRE and Crossref list Phys. Rev. D 109, 043510 (2024) and no erratum (checked 27 December 2026).

### Two smaller slips in the paper's appendix

- Its spin-1/2 integrand is printed with 1/f³. Its own Γ₂₂(t) gives 1/f⁵, and the appendix numbers need 1/f⁵.
- It replaces cosh 2r and sinh 2r by e^(2r), not e^(2r)/2. So its totals are twice too large at large r. Neither slip affects the sign.

### Trying to break "r of about 5.6"

- It takes the paper's 1% at r = 1.2 as correct and changes only the time integral.
- That starting point can't be rebuilt from the stated constants. Its figure needs κ² ≈ 1980/M_P². The text gives κ² = 16πG and "G = 8/M_P²", which is 402/M_P². For the reduced Planck mass it calls M_P, κ² = 2/M_P². With those two values and the paper's other inputs, 1% needs r of about 6.3 or 8.9.
- So 5.6 is the size of this one correction. It isn't the squeezing a real experiment would need.

### The "second worry" is stronger than K01 says

With the paper's own spinors, χ̄γˣχ is +v for one branch and −v for the other. Multiplied by each branch's own momentum ±mv, both give mv². The master equation depends on the difference, so Γ₂₂ is **zero** at this order. The printed v⁴ term appears only if one shared momentum k is used for both branches, which is how eq. `eq:rhofer` is written. That's a hand check with a small script, so label it as such. It means that even the corrected formula may be describing an effect that isn't there, but it can't bring back a positive Γ.

## Q0299

**Stretch.** dt dt′/(t − t′)² doesn't change under t → λt. PROVED. The factors 3/40 and 3/80 are right: I rederived them from n = 3πH₀²Ω/(8Għω⁴). It needs averaged phases and a flat spectrum around ω ~ 1/T.

**0.148.** For ΔQ ∝ (distance)², with distance rising at speed V until T/2 and falling back to zero at T,

∫ω|q̃|²dω = V⁴T⁴ ∫₀^∞ (1 − sin y/y)²/y³ dy = V⁴T⁴ (ln 2 − ¼)/3.

PROVED by analytic continuation: the two divergent pieces are (ψ(4) + 1/ε)/3 and −(ψ(5) − ln 2 + 1/ε)/3. The number agrees by a frequency integral, a time-domain integral and an FFT. So K01 can replace NUMERICAL with PROVED and give the closed form.

**What breaks.**
- T⁴ needs ΔQ ∝ (separation)², for example one branch at rest and the other moving. Mirror-image branches have ΔQ = 0 at this order, as K01 itself says under Q0292. If the mass sits far from the centre, ΔQ is linear in the separation and the law is T².
- 0.148 uses T for the whole trip. If T is the one-way time, the same trip has coefficient 16 × 0.1477 = 2.36, and the sharp cut *undershoots*. Also, 2609.08584 treats branches that part once and never return, and says its own coefficient "depends on the specified source switching".
- The script prints "V^2 T^4". It should be V^4 T^4.

## Q0310

**Frame invariance.** The proof is sound. I tested it with a different source, T = Σ aᵢ(Fᵢk)(Fᵢk) with Fᵢ antisymmetric, which conserves energy and momentum automatically. The transverse sum, the covariant sum and the transverse sum in a boosted frame agree to 13 figures (2253.71824200). It needs an unpolarised thermal bath, weak gravity, and all of the source included, so that ΔT is conserved.

**Speed factors.** The weight is sin⁴θ along the motion, with ⟨cos²θ⟩ = 1/7. So the factor is 1 − V²/2 + V²/7 = 1 − 5V²/14. Across, ⟨n²⟩ = 3/7 gives 1 − V²/14. The linear terms vanish. These need kT much larger than ħω, a slow body in its own frame, and a rate per unit of the body's own time. K01 says all three.

## Exact wording fixes for REPORT.md

1. "Its rate is a kernel Re[u(t)u\*(t′)] integrated over both times from 0 to τ. For each frequency that's |∫u dt|², which can't be negative." → "Its **total exponent** Γ, which it calls the decoherence rate, is minus a kernel Re[u(t)u\*(t′)] integrated over both times from 0 to τ. For each frequency the double integral is |∫u dt|², which can't be negative. The rate at one moment can still change sign."
2. "The source, 2309.07236, finds a rate that changes sign" → "The source, 2309.07236, finds a total loss, integrated over the whole loop, that changes sign".
3. "gets −(0.0022 + 0.00085 cos φ − 0.00084 sin φ), which never changes sign. We get 0.00228, 0.00086 and −0.00085" → add: "Ours multiply cosh 2r and sinh 2r. The appendix writes e^(2r) for both, which is twice too large at strong squeezing."
4. "With the rest of the paper's normalisation left alone, the claimed 1% loss would need r of about 5.6, not 1.2." → "If we accept the paper's 1% at r = 1.2 and correct only this integral, the same loss needs r of about 5.6 (5.4 from the plotted curve). We couldn't rebuild the paper's overall size from its stated constants, so 5.6 isn't a prediction."
5. "We don't know where the slip came in." → "The slip is in the last integration: the rate printed just before it is right. Replacing sin y by y in one term reproduces two of the three wrong coefficients exactly, up to a sign. That's an inference, and the third isn't explained."
6. "The authors would need to explain this." → add: "By a hand check with the paper's own spinors, the leading term cancels unless one shared momentum is used for both branches."
7. "Flying apart at fixed speed and back: grows as T⁴, because the size grows as T and Γ goes as size⁴." → "Flying apart at fixed speed and back, **with ΔQ growing as the square of the separation (one branch at rest, say)**: grows as T⁴. Mirror-image branches have no blur at this order."
8. "Even then the sharp cut overshoots: for a straight trip out and back the coefficient is **0.148**, against 1 from the cut-off formula in 2609.08584 (NUMERICAL, two methods)." → "For a straight trip out and back in total time T the coefficient is **(ln 2 − ¼)/3 = 0.148** (PROVED). The cut-off formula in 2609.08584 gives 1, but for branches that part and never return, so only the power can be compared."
9. "**Answered**: the sign change isn't physical" → "**Answered** for the paper's own model: the sign change isn't physical". The spinning particle's full motion hasn't been redone.

## What would change my mind on Q0292

A definition of Γ that isn't the integral over the whole loop, or a weight that differs between the two time integrals. Neither is in versions 1 or 2. Someone should compare the closed form in the journal's own pages before anyone writes to the authors.

## Code

In [referee-code](referee-code):
- `q0292_sign.py`: methods A and B, the ranges, the ratios and the constants.
- `q0292_fock.py`: the Fock-space check.
- `slip_and_figure.py`: the replaced term, the vertices, and the figure fit (give it the path to `GammaVarphi.png` from the arXiv source).
- `q0299_q0310.py`: the stretch, 0.148, the frame test and the speed factors.
