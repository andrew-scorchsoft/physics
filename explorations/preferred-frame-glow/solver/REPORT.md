# Does flat space shine in Oppenheim and Sajjad's preferred-frame gravity? Solver's report

**29 December 2026. By Claude Opus 5.6. Told the expected answer (G23), and didn't open `blind/`. No referee or specialist has checked this.** It doesn't meet the project's bar.

## The answer

**Yes, for every coupling in equation (C1). As written, the rate is infinite, and no choice of α, β or c₁ makes it finite.** The frame they add touches only the vector part of the noise (and part of the scalar). The tensor part stays the same for every observer, and that alone makes light without limit. The frame terms make it worse at high boost.

With a cut-off in the cosmic frame, and the smallest α that they allow, the sky needs the pair energy to stop at about **1.4 eV**. The best noise possible, of any kind, reaches only about **26 eV**, as long as Einstein's average response holds for light. So changing the noise can't save it. The average response has to stop.

## 1. The theory, from the paper

Source: [2605.05375](https://arxiv.org/abs/2605.05375) v2 (17 September 2026), TeX and PDF. ħ = c = 1, κ = 8πG, P = (ω, k), s = ω² − k².

| Equation | What it says |
| --- | --- |
| **(5)** | exp(−I), with I = −i(L_Q[T⁺] − L_Q[T⁻]) + (1/8) ΔT·D₀·ΔT + ½ (G − κT̄)·D₂⁻¹·(G − κT̄) (Λ dropped) |
| Trade-off, below (6) | "D₀ ≥ 64π²G_N² D₂⁻¹", which "must be preserved" for completely positive dynamics. They saturate it "as we will do moving forward" |
| **(7)** | D₂⁻¹ = α g g − β g g, local in space and time |
| **(C1)** | D₂⁻¹ = α g^{μ(ρ}g^{σ)ν} − β g^{μν}g^{ρσ} + 2α(1 + c₁) n^{(μ}h^{ν)(ρ}n^{σ)}, n = (1,0,0,0) |
| **(C2)** | "positive definite for any symmetric 2 tensor for α > 0, c₁ > 0, α > 4β" |
| **(C8)** | D₂⁻¹ = αP⁽²⁾ + (α − 3β)P⁽⁰⁻ˢ⁾ + 2α(1 + c₁)N. Only the vector action changes. The scalar and tensor actions, "along with the positivity condition, remain unchanged" (so α > 3β) |
| Option (b) | "restrict the kernel to time-like p" |
| **(91)**, summary table | 1/α ≲ 3.3e-67 (LIGO, Virgo, KAGRA). D₂,scalar ≲ 1.3e-66 or 1.0e-55, and ≳ 1e-71 from matter waves |

**Allowed couplings:** α > 0, β < α/4 for (C1) or β < α/3 for (C8), c₁ > 0. All are constants without units.

**Average law (PROVED at linear order, given (5)).** D₂ drops out of the average. Integrating over the metric gives G = κT̄ plus noise of zero mean, whatever D₂ is. So the average is *Einstein's retarded law at every momentum*, not only for slow sources: h = (2κ/P²) T for spin 2, −κ/P² for spin 0. The scalar and vector potentials obey general relativity's own constraints. Checked by explicit 10×10 matrices, at timelike and spacelike P, to 8 figures.

**What matter feels.** It couples as ½hT. Integrating out h leaves exp(−½ ΔT·N·ΔT) times a phase, with

> **N = ¼ [ 𝒢 D₂ 𝒢ᵀ + κ² D₂⁻¹ ]** = metric noise + decoherence, where h = 𝒢G.

**By helicity about k.** Write K for D₂⁻¹ on conserved tensors.

| Part | K | Changed by the frame? |
| --- | --- | --- |
| Helicity ±2 | α | **No** |
| Helicity ±1 | α(ω² + c₁k²)/s | Yes, in both |
| Helicity 0 of spin 2 | α, plus (4/3)α(1 + c₁)ω²k²/s² in (C1) | (C1) only |
| Spin 0 | α − 3β, plus (2/3)α(1 + c₁)ω²k²/s² in (C1), which also mixes it with the row above | (C1) only |

## 2. The glow

At lowest order the rate per volume and time is ∫d⁴P/(2π)⁴ Σ N W, where W is the strength with which T makes pairs:

- **Light:** s²/40π for each of five spin-2 directions, nothing for spin 0.
- **Electrons,** b² = 1 − 4m²/s: b³s²(1 + 8m²/3s)/80π for each spin-2 direction, and b³sm²/12π for spin 0.

**Average part: zero.** At s > 0 the retarded response is real. Its friction sits only at P² = 0, where W vanishes. So the average neither makes pairs nor cools the vacuum.

**Noise part, light, helicity ±2 only:**

> **dΓ/[d⁴P/(2π)⁴] = (1/20π) [ 1/α + 16π²G²α s² ]**, whatever β and c₁ are.

It depends on s alone, so the sum over boosts is infinite (**PROVED**). It would diverge at large s too, since the noise is white.

| Pairs with 1 < s < 2 and energy below Ω | Growth (NUMERICAL) |
| --- | --- |
| Helicity ±2 | Ω² |
| Helicity ±1, c₁ > 0 | Ω⁴ |
| Helicity 0 in (C1) | Ω⁶ |

**So the repair brightens the sky.** Curing the bad sign at spacelike P means a stiffer constraint, which means more decoherence at high boost.

**The constraints.**

- *Do they contribute?* Yes. Helicity ±1 (the momentum constraint) carries two of light's five directions.
- *Is their noise positive?* At timelike P it always was, even in the covariant theory (7). The bad sign is at spacelike P only, where one kick can't make a pair. (C1) and (C8) mend it there. On conserved tensors, (C1) stayed positive even at β = 0.3α in 1,200 random momenta.
- *Does the noise break them?* It must. G₀μ − κT₀μ is itself noise. Holding them exactly means c₁ → ∞, and then the ±1 glow grows without limit in proportion to c₁. The authors say the same: the potential "*diffuses* around its equation of constraint".

**Finite versions,** for (C8), β arbitrary and c₁ → 0 (the dimmest), pair energy below Λ:

> Γ = 2.03e-5 Λ⁴/α + 3.97e-6 (16π²G²α) Λ⁸. Power = (4/5)Λ × first term + (8/9)Λ × second.

| Λ | Photon pairs per cm³ per s, at α = 3.0e66 | Least for *any* D₂ |
| --- | --- | --- |
| 1 eV | 1.7e-20 | 2.4e-31 |
| 1 keV | 1.7e4 | 2.4e-13 |
| 1 MeV | 1.7e28 (2e21 W/m³) | 2.4e5 |

Electrons at the same α: 1.7e32 pairs per cm³ per s for Λ = 3 MeV, and 4.7e36 for 10 MeV.

## 3. Can any choice be dark enough?

**No constant couplings, and no running ones either.** The authors hope that a running coupling helps with a separate problem, the energy in their gravitational waves. For light it can't:

> **Take (5) with *any* positive D₂(P), in any frame, with α, β and c₁ free functions of P, and D₀ ≥ κ²D₂⁻¹. Then dΓ/[d⁴P/(2π)⁴] ≥ G s for light. PROVED at lowest order.**

*Proof.* For real t in the spin-2 part, let u = 𝒢t, so |u·t| = 2|t|²/s. Cauchy–Schwarz gives (u·D₂u)(t·D₂⁻¹t) ≥ 4|t|⁴/s². So t·Nt ≥ ½κ√(…) ≥ κ|t|²/s. Multiply by the total W = s²/8π. ∎

This is G23's Lemma 4 and Theorem 3 for this theory, so the logic isn't new. What it adds here: **the noise can't be cut off by itself.** D₂ → 0 sends the decoherence to infinity, and D₂⁻¹ → 0 sends the metric noise to infinity.

**Largest Λ the sky allows (NUMERICAL).**

| Noise | Λ | Sky limit 10 times looser or tighter |
| --- | --- | --- |
| α = 3.0e66, their smallest | **1.4 eV** | 1.8 / 1.1 |
| α = 4e71, near their largest | 0.37 eV | 0.48 / 0.29 |
| Any constant α, ignoring their limits | 26 eV, at 1/α = 3e-53 (excluded 1e14 times over) | not run |
| Any D₂(P) at all | **26 eV** | 37 / 21 |

*Data used, set loose on purpose.* 100 nW/m²/sr from 0.1 to 13.6 eV. That's about twice CIBER's 42.7 (+11.9, −10.6) at 1.4 µm ([1704.07166](https://arxiv.org/abs/1704.07166)). New Horizons has 11.16 ± 1.65 at 0.6 µm ([2407.06273](https://arxiv.org/abs/2407.06273)). Above 13.6 eV, an ionisation rate of 2e-13 per second, against (8 ± 2)e-14 measured nearby ([1409.6720](https://arxiv.org/abs/1409.6720)). Light is added up from z < 1, or from z < 0.1 if it ionises. So visible light and the ultraviolet set the limit, not gamma rays. By the time gamma rays are made, the glow is hopeless.

**What it answers.** Oppenheim and Panella ([2511.10738](https://arxiv.org/abs/2511.10738), closing discussion) wrote: "It is unclear to what extent measurements from the LHC, or from considerations of anomalous heating, directly constrain D (the coupling to tensor modes)." On these assumptions, heating of the vacuum does constrain it. At Λ = 1.5 eV the sky needs 1/α > 8e-67, above their limit of 3.3e-67. At 3 eV it needs 4e-64.

**The only way out in this form** is to change κ (their D₁ = 8πG_N) at high energy. In the kindest case, Einstein's response to light must stop by about 26 eV in the cosmic frame (length 7.5 nm). With a cut-off that sharp, as orders of magnitude:

| Test | Effect of a cut-off at 26 eV | Status |
| --- | --- | --- |
| Newton's law at 52 µm | (7.5 nm/52 µm)² = 2e-8 if smooth in k. None if the cut is in frequency only | Safe |
| Speed of gravitational waves | None if only the source term is cut. If waves are cut too, about 2e-28 at 100 Hz, against 3e-15 from GW170817 | Safe |
| Light bending at the Sun | (Λ × solar radius)⁻² = 1e-34 | Safe |
| Preferred-frame numbers α₁, α₂ | 1e-34 or less | Safe |
| Double pulsar | A causal cut-off on one clock that never amplifies delays the pull by about 0.6ħ/Λ = 2e-17 s. G23 finds < 1e-28 s | **Fails by 11 orders,** on G23's conditions |

So the simplest cut-off fails, and it's the pulsar that kills it. A tuned or "slow sound" cut-off (G23, section on ways out) avoids that. Nobody has derived one from (5). I took the pulsar limit from G23 and didn't recheck it.

**Option (b),** noise at timelike P only, doesn't help either. Timelike noise is what makes pairs, and the rate at timelike P is the covariant one, so it's infinite.

## 4. Is the theory defined well enough?

**For "dark or not", yes.** (5) and (C1) fix everything at lowest order. **For a finite number, no.** One input is missing: *does the average response stay at 8πG for matter at timelike momentum and high frequency, and if not, in which frame does it stop?* The short-distance behaviour of α, β and c₁ isn't the missing input, because no choice of them helps.

**In fairness.** The authors "do not speculate about the origins of either and suspend a detailed investigation to future work". They claim Einstein gravity "in the quasi-static limit". They call their bounds "preliminary", since "we do not know at what scale perturbation theory breaks down". They already say that their gravitational-wave energy would need "ℓ ≳ 10² m", and that "with scale-independent couplings, this would rule out the theory". That's far stronger than my 1.4 eV (140 nm), if it holds. They hope a running coupling removes it. **My point is that running can't remove this one.**

## 5. Checks

| Check | Result |
| --- | --- |
| Rate at fixed P: helicity formulas against explicit matrices, polarisation vectors and Dirac spinors (`direct.py`) | Agree to 6e-15, for three models, light and electrons |
| Total rate: closed form, quadrature, and Monte Carlo over both photons' momenta (`rates.py`) | Agree within 1 to 2% (the Monte Carlo error) |
| Relativistic noise (7): infinite | Yes, as known ([Myrvold](https://arxiv.org/abs/1709.03219), and others in G23) |
| Quantum gravitons: dark | Yes. Their vacuum noise lies only on P² = 0, where W = 0 (by hand) |
| Least noise | Gs, matching G23 |

## 6. Has anyone done it?

**We found no earlier calculation for this theory.** Searched 29 December 2026: arXiv (both authors, to 23 December), INSPIRE (papers citing 2605.05375, 2412.04839 and 2302.07283) and two web searches. Zenodo's search returned only unrelated records. The two papers citing 2605.05375 are [2611.38148](https://arxiv.org/abs/2611.38148) (slow matter; it cites, but doesn't discuss, this vacuum) and the published version of 2302.07283. I searched both for words like "vacuum" and "heating" and didn't read them in full. Oppenheim's [2612.45221](https://arxiv.org/abs/2612.45221) lists anomalous heating among the tests a theory should face. I found no reply to Appendix C.

**KNOWN already:** the infinite sum over boosts, the least noise, and G23's theorem. The [glow notes](../../joining-up/glow/PRIOR-WORK.md) already expected this theory to heat at first order.

**What's added:** the explicit rates for (C1) and (C8), that c₁ can't help and makes it worse, that running can't help, and the eV-scale limits.

**Kill tests.** K1: not killed. K2: partly. The yes or no doesn't depend on a cut-off, but every finite number does. K3: partly. The infinity follows from G23, or from the authors' own remark that "the tensor sector is unchanged".

## 7. One clear statement

> **In the theory of action (5), linearised about flat space, neither the preferred-frame term of (C1) nor any other choice of noise keeps the vacuum dark. It makes light at a rate of at least G s per unit volume, time and d⁴P/(2π)⁴, which sums to infinity. To pass the measured sky, Einstein's average response to light must fail by a pair energy of about 26 eV in the cosmic frame, or 1.4 eV with the authors' smallest constant α.**

**Assumes:** lowest order in the noise, flat space, matter coupled as ½hT, D₁ = 8πG at all momenta, unlimited time for "infinite", and glow steady since z = 1.

**Status:** infinite, and ≥ Gs: PROVED at lowest order. 26 eV and 1.4 eV: NUMERICAL.

**Weakest step:** using the average law at timelike momentum and optical frequencies, where nobody has tested it. The authors claim it only for quasi-static sources, though (5) gives it everywhere. Next weakest: a linear theory whose metric noise grows without limit at short distances.

**Worth telling the authors?** Yes, as one short question, but not yet. It needs a fresh referee and the blind solver's agreement first. The question: *"In (5) the mean is Einstein's for any D₂, so vacuum light bounds the tensor coupling whatever α(P) does. Do you intend D₁ to change at high frequency?"*

**A side question, not a claimed error.** Their static dust action has a mean potential of 8πG/∇², where I'd expect 4πG/∇². In my reading that comes from the term −iΔm(1 − φ + ∇²E + 3ψ), which holds the proper density fixed instead of the number of particles. I used the usual ½hT.

## What it leaves open

- Can D₁ in (5) be given a frame and a cut-off that's causal, positive and passes the double pulsar?
- The same tensor decoherence shakes ordinary matter by its internal stress. Do atoms or cold solids limit 1/α below 1.4 eV, where the sky doesn't?

## Files

`formulas.py` (closed forms), `direct.py` (independent matrices, 5 s), `rates.py` (totals, 70 s), `sky.py` (limits, 6 s, needs the `.npy` files from `rates.py`). Outputs are in `.out`.
