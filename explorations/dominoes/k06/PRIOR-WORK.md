# K06 / Q0629: prior work

Question: can an inflection-point inflation model be non-eternal and still make many primordial black holes (PBHs)? It is quoted from arXiv:2507.15522.

Search done on 27 December 2026 by one agent. No scan or simulation was run. Nobody else has checked this page.

## Verdict: PARTLY KNOWN

- **KNOWN: the rate-3 test.** Volume weighting converges only if the tail rate is above 3 per e-fold. It is explicit for first-passage tails in arXiv:2402.08642, and the slow-roll version (power spectrum below 1/6) is in arXiv:0802.1067.
- **KNOWN: toy flat spots can be non-eternal and full of PBHs.** arXiv:2501.05371 (flat well) and arXiv:2606.30087 (tilted well) both compute large PBH fractions outside the eternal region.
- **Easily yes, by existing formulas, for a toy well, and probably for a monotonic kinked potential** (estimates below). So "a non-eternal model with many PBHs exists" is not worth a round.
- **Still open as far as we found:** a realistic, smooth potential that fits the CMB, checked over its whole range. We found no example and no proof that it is impossible.

**K06's kill condition is met for toy wells.** An example is published, though in a toy, not an inflection-point model joined to the CMB.

**The least trivial question left.** Take one smooth single-field potential with a CMB-compatible start, a real ultra-slow-roll (USR) entry and PBHs as all the dark matter in the asteroid window, without too many lighter ones. Is the lowest rate over the *full* range, from the end of inflation to the CMB scale, above 3? There are two cases:
1. Monotonic potentials with a minimum slope. Our estimate says yes, with room to spare. The work is in the smooth model and its PBH limits.
2. The authors' own class, a local minimum then a local maximum. Our estimate says this is very hard. A proof that it can't be done, with stated assumptions, would be the stronger result.

A scan of flat or tilted wells alone would mostly repeat arXiv:2606.30087.

## 1. The source: arXiv:2507.15522 (Tomberg and Dimopoulos, JCAP 2026(01)033)

Read in full, TeX of v2.

**The quote, in context (Conclusions).** "If eternal inflation is a problem, this sets limits on model building. Whether a non-eternal inflection point model can produce a high abundance of PBHs is an open question. In this paper, we have provided tools to check…" So they ask it conditionally, and offer the tools for it. Section 4 says eternal inflation "is difficult to avoid in inflection point PBH models".

**Equation.** The time variable is e-folds N. The drift is dφ/dN = −𝒱′ and

∂_N P = ∂_φ[∂_φ(½σ²P) + 𝒱′P] ≡ L_FP P

In slow roll, σ = H/2π and 𝒱′ = V′M_Pl²/V. P = 0 at both end-of-inflation surfaces; one of them may be at infinity.

**Definition.** Inflation is eternal if lim_{N→∞} ∫e^{3N}P dφ > 0. On the reheating surface this is the same as ∫₀^∞ e^{3N}P_FPT(N)dN = ∞.

**Criterion.** With L_FP u = −λu, "eternal inflation ⇔ λ₁ ≤ 3". It does not depend on the starting point.

**Full range.**
- λ₁ belongs to the whole inflating range. In practice they mean φ_end to φ_CMB, leaving out very large field values, where plateau models are always eternal.
- A smaller interval with absorbing ends gives λ̃₁ ≥ λ₁. So λ̃₁ ≤ 3 on a piece proves *eternal*. Finding λ̃₁ > 3 on a piece proves nothing.
- They could not solve the full range because the numerics fail. Showing *non-eternal* needs exactly that step.

**Constant drift α, constant noise σ, absorbing ends 2φ_b apart**

λ_n = n²π²σ²/(8φ_b²) + α²/(2σ²)

In slow roll the last term is 1/(2𝒫_R). So a wide linear slope is eternal if 𝒫_R ≥ 1/6.

**Linear drift 𝒱′ = βφ, absorbing at ±φ_b.** With x = φ_b²|β|/σ², solve ₁F₁(g; ½; −x) = 0 for the lowest g(x).
- λ₁ = 2|β|g at a maximum (β < 0), and β(2g − 1) at a minimum (β > 0).
- Checks: g → π²/(16x) as x → 0, and g → ½ as x → ∞.
- A wide maximum has λ₁ → |β|. A wide minimum has λ₁ → 0.
- At β = 0 the border is φ_b²/σ² = π²/24.
- A wide region is eternal for β > −3, which is η_V ≥ −6. The Conclusions print "η_V ≥ 6", which looks like a sign slip.

**Constant roll.** β = η_H = (3/2)(1 − √(1 − 4η_V/3)), and

σ = (H/2π)·[Γ(3/2 − η_H)/Γ(3/2)]·(2/σ_c)^{−η_H}

It depends on the coarse-graining σ_c. It fails for η_V > 3/4, where field and momentum are both needed.

**Models tested,** taken from arXiv:2205.13540. Each has a minimum followed by a maximum, and φ_b = 0.01|3V″/V‴|.

| Model | Potential and parameters (M_Pl = 1) | φ_max, φ_min, φ_CMB | H | λ₁ at maximum |
|---|---|---|---|---|
| I | [m²ψ² + γψ³ + ¼ζψ⁴]/(1 + ξψ²)²; m² = 7.7334e-8, γ = −1.05442e-6, ζ = 2.10e-5, ξ = 80.0118; dψ/dφ = (1 + ξψ²)/√(1 + ψ²(ξ + 6ξ²)) | 0.516, 0.575, 6.78 | 4.98e-6 | 0.413 |
| II | V₀[t + A sin(t/f_σ)]², t = tanh(φ/√6); V₀ = 1.89e-10, A = 0.130383, f_σ = 0.129576 | 1.02, 1.10, 5.85 | 3.23e-6 | 0.441 |
| III | V₀φ²/(¼ + φ²)·[1 + A exp(−(φ − φ₀)²/2Δ²)]; V₀ = 7.03e-11, A = 1.17e-3, φ₀ = 2.188, Δ = 1.59e-2 | 2.2031, 2.2051, 3.08 | 4.72e-6 | 0.329 |

λ₁ is about 0 at every minimum, so all three are eternal. These parameters are rounded, and such models are finely tuned, so check any copy against the numbers in arXiv:2205.13540.

**What it does not do.** It computes no PBH abundance, and says a suitable treatment would put a cutoff in N. It says a minimum is likely eternal unless φ_b²/σ² ≲ 1, and that the authors do not know of such models.

**A trap it points out.** The model of arXiv:2012.06551 has a slope of 32.7 near ζ ~ 1, but its true tail is e^{−0.4N}, reached only at N ≳ 25. So the slope that sets the PBH count is not λ₁.

## 2. The closest papers

| Paper | What it has | What it leaves |
|---|---|---|
| 0802.1067, Creminelli et al. | Slow-roll volume finite only if (2π²/3)φ̇²/H⁴ > 1 | No PBHs |
| 0805.2154, Peiris and Easther | Excludes PBH overproduction (𝒫 > 1e-3 or 1e-2) and eternal inflation (𝒫 > 1) as separate cuts. Says the eternal case is a subset of the PBH one | So slow-roll models with a running tilt can sit between the two. Uses 𝒫 ~ 1, not the rate. No flat spot |
| 1905.05198, Rudelius | Eternal if \|V′\|/V^{3/2} < √2/(2π); hilltop eternal if V″/V > −3 (slow roll) | Its non-eternal inflection case has the CMB scale at the inflection point; no PBHs |
| 2402.08642, Animali and Vennin | Λ ≤ 3 means the volume integral diverges. Chooses non-eternal wells and computes PBH quantities | Toy wells |
| 2501.05371, FOREST I | Flat wells at μ = 0.6 to 0.89, all below the eternal limit; PBH fraction tends to 1 at the limit | Toy wells |
| **2606.30087, FOREST II (Tomberg is an author)** | **Map in tilt and width with the eternal region marked and PBH fractions outside it** | Slow roll, one variable, reflecting wall. No CMB or USR. Mass fractions at the end of inflation, mostly far above what dark matter allows |
| 2606.00176, Mishra et al. | Eigenvalues for flat and constant-drift wells; says they apply to eternal inflation | No joint map |
| 2606.09690, Tomberg | Constant-roll hilltop plus a reflecting wall. Stuck paths dominate the mean, so suggests the median | No non-eternal example |
| 2512.04986, Escrivà et al. | USR plateau with total f_PBH ≈ 0.49 | Trapped regions inflate eternally; rate not tested |
| 2602.08338 | PBHs *from* patches called eternal (ζ ≳ 1) | A different criterion; not a proof that the two go together |
| 2610.27319, Guleryuz | States the flat-well limit μ² > π²/12 beside PBHs | No abundance map; leaves out USR |
| **2209.14183, Pi and Wang** | Two joined slopes giving all the dark matter; see section 4 | Does not mention eternal inflation in its TeX; authors say this version is excluded |

Two more matter for realism:
- arXiv:1912.05399: PBHs are always overproduced at a flat inflection point entered along the slow-roll attractor. Tilted ones do the same unless slow roll breaks or parameters are tuned.
- arXiv:1706.06784 (abstract only): PBH dark matter from canonical single-field inflation needs slow roll broken at order one.

**Papers citing 2507.15522.** INSPIRE lists 13: 2610.42044, 2610.27319, 2606.29796, 2606.24111, 2606.09690, 2605.31323, 2606.00176, 2603.17465, 2602.24061, 2512.04986, 2511.21388, 2510.04707, 2504.17680. We downloaded all 13, searched each for "eternal" and the citation, and read the passages found. None has a joint map for a realistic potential, or a no-go proof.

## 3. Formulas for a calculation

**Flat well, one variable** (1707.00537, 2402.08642). Reflecting at x = 1, absorbing at x = 0, μ² = Δφ²/(v₀M_Pl²).
- Rates: Λ_n = (π²/μ²)(n + ½)².
- Mean volume: cos[√3μ(1 − x)]/cos(√3μ). Eternal for μ ≥ π/(2√3) ≈ 0.907.
- Abundance: β = (4/π)Σ_n [1/(n + ½)] sin[π(n + ½)x] exp{−π²(n + ½)²[x(1 − x/2) + ζ_c/μ²]}. This includes a factor of 2.
- Source's own check: ζ_c = 1 with β < 1e-24 gives μ < 0.21, and β < 1e-5 gives μ < 0.47. We reproduced both.

**Tilted well, one variable** (2606.30087). dx/dN = −d + (√2/μ)ξ, with d = αM_Pl/Δφ_well.
- Our derivation: the lowest rate is s²/μ² + d²μ²/4, where s is the root in (π/2, π) of s cos s + (dμ²/2) sin s = 0.
- It gives a border at d ≈ 1.30, matching the paper's "~1.3" above which no width is eternal.
- At exactly d = 1.3, μ = 1.66 it gives 2.99, just eternal, while the paper lists a finite volume of 93 there. Rounding of d would explain it: d = 1.33 gives 3.06. Settle this before using that point.

**USR, field and momentum** (2101.05741). Flat well, x = (φ̄ − φ₀)/Δφ, y = π̄/π̄_crit, π̄_crit = −3Δφ, μ = 2√2πΔφ/H.
- dx/dN = −3y + (√2/μ)ξ and dy/dN = −3y.
- Adjoint: ∂_N P = [(1/μ²)∂_x² − 3y(∂_x + ∂_y)]P.
- Rates: (π²/μ²)(n + ½)² + 3m. **The lowest rate does not depend on the entry speed. Only its size in the tail does.**
- With drift dominant: 𝒫_ζ ≃ 2/[9μ²(y − x)²].
- General noise: ⟨ξ_f(N₁)ξ_g(N₂)⟩ = (1/6π²)(dk_σ³/dN) f_k g*_k δ(N₁ − N₂), at k_σ = σ_c aH.

**From β to dark matter** (2304.10903). M_k ≈ 6.8e49 g (k/0.05 Mpc⁻¹)^{−2} and Ω_PBH ≈ 6.2e25 β(M_k/g)^{−1/2}. All the dark matter at 1e19 g needs β ≈ 1.4e-17.

**The threshold matters more than the rate.** In one asteroid-mass case (2510.09303), β runs from 0.02 to 1e-16 depending on whether compaction or ζ is used and where the cut sits. Report results for several choices.

## 4. Our own estimates (unchecked by anyone else)

**Flat well.** β = 1e-16 with ζ_c = 1 needs μ ≈ 0.260, a rate of 36.5. All the dark matter at 1e19 g needs μ ≈ 0.253, a rate of 38.5. Both are far above 3. The "rate below about 36" in `registry/dominoes.toml` follows from the first.

**Joined slopes (Pi and Wang).** V has slope A₊, then a gentler A₋. They need A₊/A₋ = 4207 to 4574 with 𝒫 = 8.5e-10 before the kink, for all the dark matter.
- The later plateau then has 𝒫 = 8.5e-10 × (A₊/A₋)² = 0.015 to 0.018.
- Its rate is 1/(2𝒫) = 28 to 33, about ten times too fast to be eternal.
- The kink does not lower this in the one-variable equation. A bound state below the plateau rate needs σ²(κ₊ + κ₋) = v₊ − v₋, but the left side is at least √(v₊² − v₋²), which is larger.
- Caveats: Gaussian PBH count; slow-roll noise; no smooth end; no minimum or maximum, so not an inflection point in the source's sense. The authors say the long plateau overproduces ~1e14 g PBHs and is ruled out by gamma rays, so a real model must lower it.

**Flat shelf fed at CMB speed.** 𝒫 = 8.5e-10 means a speed of about 34,000σ per e-fold. Slowing to 10σ takes about 11,000σ of field. A shelf that wide has a rate near 1e-8, while avoiding eternal inflation needs a width below 0.64σ (one reflecting wall) or 1.28σ (two absorbing ends). So a USR shelf with truly zero slope is eternal by a huge margin.

**Maximum.** A wide maximum has λ₁ → |η_H|. The same number sets the fall of the spectrum after the peak, 𝒫 ∝ k^{2η_H}. So λ₁ > 3 needs a fall steeper than about k^{−6}.

**Minimum.** It has to be about σ wide or narrower, which is hard to square with the PBH peak. This is the main obstacle for the authors' class. CONJECTURE, not shown.

## 5. How to avoid fooling ourselves

- Solve the full range. A rate above 3 on a piece proves nothing.
- Use two independent methods; the source reports its own numerics failing. A Schrödinger-type form, or exact pieces matched together, should be steadier.
- Test field and momentum together for USR. The slow-roll noise is not right at the kink.
- Say which range is left out. Plateau models are eternal far enough up, whatever the flat spot does.
- Compute the PBH count from the actual distribution near the threshold, not from λ₁.

## 6. What was searched

- **INSPIRE:** papers citing 2507.15522, 2402.08642, 2501.05371, 2606.30087, 2606.09690, 2606.00176 and 1905.05198 (titles listed). Full-text searches joining eternal inflation with PBHs, "non-eternal", "avoid eternal inflation", mean volume and quantum well. Several `abstract` and keyword queries returned nothing, probably because of our syntax, so they count for nothing.
- **arXiv:** abstract searches for eternal inflation with PBHs, eternal inflation with stochastic inflation, and "eternally inflating".
- **Zenodo:** five queries, first 12 hits each. Only the FOREST code (record 15235932) is relevant.
- **GitHub:** four queries. PyFPT and StochasticInstantons turned up; neither is described as this scan. We did not open the code.
- **Web:** four searches. No reply to 2507.15522 found.

**Not opened, or only partly.**
- Silva Dias, DOI 10.65932/car-2026-1-1: abstract only. It uses a benchmark rate of exactly 3 for USR. Worth reading first.
- Winitzki gr-qc/0111048, credited by 0802.1067 for a similar criterion.
- 2206.05857, 2512.25044, 2510.15460, 2606.31362, 2609.07401 and the review 2009.08715.
- 1905.06300 was downloaded but not read. 0805.2154: Section on PBHs and eternal inflation only. 1904.04262 and 2301.09336 were searched for "eternal" only.

We found no earlier example of a realistic, CMB-compatible inflection-point model shown to be non-eternal over its full range with PBHs as the dark matter. That is as far as this search goes.
