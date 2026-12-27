# K06 referee report

27 December 2026. One agent, fresh to the work, told to break it. Steps 1a and 1b were derived from the source paper (arXiv:2507.15522, TeX) before opening `REPORT.md` or any script. The only thing taken from the authors' code is the potential and the numbers in `tuned.json`. My code is in `referee-code/`. No specialist has checked this page. I made no new literature search, so I say nothing about who got there first.

## Summary

The central answer survives: on the source's own test, a potential that always slopes downhill can make the dark matter as black holes and not be eternal, and a real dip wider than 0.64 of a kick can't avoid being eternal. **Four things need fixing before it is quoted.**

1. The safety margin is overstated. "λ₁ = 46" belongs to one way of counting black holes. A common textbook count gives 17 or 7.7, and with the noise computed from the modes the worst case falls to 2.9, on the eternal side.
2. The rate of 50 with momentum for the narrowest ripple is wrong. It is 10.2.
3. Claim 3 is labelled PROVED for a setting in which it says nothing. It can be repaired.
4. "Eternal inflation is a feature of having a real dip" is false as worded.

| Claim | Verdict |
|---|---|
| A. λ₁ ≥ s_min²/(2σ_max²), no v″ term | **Holds** |
| A with momentum | **Holds** for field-only noise, and can be made exact |
| A, "with other noise, replace σ²" | **Holds with fix**: useless as written, fine with κ varying |
| B. Background, n_s, r, e-folds, spectrum | **Holds** |
| B. λ₁ = 46.19 for that potential | **Holds** |
| B. "All the dark matter" and the size of the margin | **Holds with fix** |
| B. Border overproduces by 6e11 to 1e17 | **Holds with fix**: depends on the count; mine give 4e3 to 2e15 |
| C1. λ₁ ≤ π²σ²/(8ℓ²), so ℓ < 0.641σ | **Holds**; the constant is the best possible, not "loose" |
| Source models at 2,700 to 156,000 kicks | **Holds with fix**: 2,700 to 165,000 with H/2π |
| C2. Points with V′ = 0 | **Holds** in slow roll |
| C3. With momentum | **Holds with fix** |
| Ripple table, momentum column | First entry **false** (50 should be 10.2); the next two hold |

## 1. The criterion, from the source

∂_N P = ∂_φ[∂_φ(½σ²P) + 𝒱′P]: Itô ordering, N in e-folds, σ = H/2π, 𝒱′ = V′/V in slow roll. Absorbing at both ends of the inflating range, one of which may be at infinity. Volume grows as e^{3N}, so inflation is eternal exactly when λ₁ ≤ 3. The report uses the same definitions, with the field rolling the other way.

I write s for the downhill slope and L g = ½σ²g″ + s g′ for the backward operator.

## 2. The slope bound (claim A): holds

My blind derivation was the same as theirs: e^{λN}e^{−κφ} falls on average if λ ≤ κs − ½κ²σ² everywhere. Points I tried to break it on:

- **The v″ term.** It appears in the Schrödinger form, H = −½σ²∂² + s²/2σ² + s′/2, and a naive minimum of that potential would include it. The argument above never differentiates s, so no correction is needed.
- **Noise that varies.** Fine in Itô form, with σ_max. In Stratonovich form s shifts by ½σσ′, a relative change of order σ²; it doesn't matter here.
- **Infinite range, or a continuous spectrum.** The bound is on the survival probability itself, so self-adjointness and the existence of an eigenfunction aren't needed.
- **Reflecting wall at the CMB end.** It pushes the field downhill, which lowers e^{−κφ}, so it helps.

Numerically, 1,200 random slopes, half with varying noise: the smallest rate/bound is 1.003 (`slope_dip.py`).

**Momentum.** With φ′ = π and π′ = −(3 − π²/2)(π − s), the variable Z = φ + (1/√6) ln[(√6 + π)/(√6 − π)] obeys dZ = s dN + σ dW *exactly* for noise in the field. There is no need to drop terms of order ε/3. While inflating, |π| < √2, not √6, so Z is bounded by φ.

**Other noise.** The line "replace σ² by the variance of the noise in Z" fails if read over the whole range. On the final ramp the noise in Z reaches S² = 26, 376 and 1.1e5 times σ² at cut-offs 0.5, 0.1 and 0.01, so s_min²/(2S_max²) is far below 3. The quoted 17.6 to 21.8 is for a window around the floor, and cutting a window can only *raise* the rate. The repair is to let κ depend on φ: f = exp(−∫κ) gives

λ₁ ≥ min over φ of [κs − ½S²κ² + ½S²κ′].

With κ = min(constant, s/S²) this gives 17.5, 20.6 and 20.7 over the full range (`margin.py`). So the numbers survive, but only with this argument.

## 3. The example (claim B)

**The model is what they say.** My own background and modes (field perturbation in flat gauge, not ζ) give A_s = 2.100e-9, n_s = 0.9703, running −0.0002, r = 0.0032, 54.0 e-folds and peak power 0.0235 for the first row. Peak powers for the other three rows I ran agree too. Halving the step changes P by under 1e-5.

**The CMB.** Compatible at the pivot, by published error bars only:
- n_s is 1.3σ above Planck (0.9649 ± 0.0042, arXiv:1807.06211) and 1.2σ below ACT with Planck and DESI (0.974 ± 0.003, arXiv:2503.14452).
- Running is 1.2σ from ACT (0.0062 ± 0.0052, arXiv:2503.14454).
- r is below 0.036 (arXiv:2110.00483).
- No likelihood was run, by them or me. The CMB part of the slope is fitted, not predicted. V has no minimum to reheat in: it goes on falling after inflation ends, which the report should say.

**λ₁ is right.** I bracketed it with no shooting and no full-range matrix: the proved lower bound, and the lowest rate on a window, which can only be higher. Row one lies between 46.183 and 46.193. All nine rows agree with the report (`rate_check.py`).

**The black hole count is not robust, and the margin follows it.** f_PBH for the same nine models from plain Press-Schechter in the density contrast, linear threshold (`pbh_check.py`):

| Model tuned for | Top-hat, δ_c = 0.45 | Gaussian window, δ_c = 0.45 |
|---|---|---|
| Gaussian ζ > 1 (λ₁ = 46) | 1e12 | 5e-15 |
| Compaction > 0.5 (λ₁ = 130) | 2e7 | 3e-59 |
| Exponential tail, ζ > 1 (λ₁ = 491) | 3e-12 | about 0 |

So no single model here "makes all the dark matter" except by one chosen recipe. The fair test is to retune for each recipe, as the report does. My retuned models (`border.py`, `margin.py`):

| Count | Peak power | λ₁ | Rate bound with path noise, cut-off 0.5 / 0.1 |
|---|---|---|---|
| Top-hat, δ_c = 0.45 | 0.0045 | 271 | not run |
| Top-hat, δ_c = 0.55 | 0.0066 | 181 | not run |
| Gaussian window, δ_c = 0.45 | 0.048 | 17.0 | 6.5 / 10.1 |
| Gaussian window, δ_c = 0.55 (f = 0.79) | 0.071 | 7.7 | **2.9** / 6.7 |

The last row is the harshest case I could find. Pairing a Gaussian window with a threshold meant for a top-hat is inconsistent, so I don't think it is right, but it is used. The report's nine recipes miss it, so "still far above 3" is too strong. The honest reading is λ₁ ≈ 1/(2 × floor power): it is safe if and only if the peak power needed is well under 1/6, and with path noise the margin shrinks by a further 2 to 3.

**Exponential tails.** I simulated the e-folds after the step with field and momentum, by importance sampling (`tail.py`). In row one the chance of an extra e-fold is 6.6e-6, against 8e-7 for a Gaussian of the same total variance, a factor of 8. In the "first-passage, ζ > 1" row the factor is also 8. This uses the variance summed over all scales, so it isn't a black hole count. It shows tails raise the count, which lowers the power needed and *raises* λ₁. Tails therefore help the claim, and row one, tuned with none, would overproduce.

**The eternal border.** I reproduce the set-up (min s/σ = 2.45, peak power 0.097, slowest speed 6.6σ). Linear Press-Schechter gives f from 4.5e3 (Gaussian window, 0.55) to 1.9e15 (top-hat, 0.41). So overproduction holds for every count without path noise, but "6e11" is one recipe. Two cautions:
- The field never slows to the floor speed in that model. That is why the peak is 0.097 and not 1/6. How many black holes you get depends on how long the floor lasts, while λ₁ doesn't, so there is no general link.
- Linear theory isn't reliable at that power.

## 4. A real dip (claim C)

**Claim 1 holds.** I found the same number blind, with a one-sided trial function, which needs the CMB wall to be far away. Their two-sided cosine is better: it only needs V to fall for a distance ℓ before the minimum. The layer argument is right because ρ has a single peak on |t| ≤ ℓ. None of 626 random dips broke it.
- With varying noise it still holds, with σ² replaced by its maximum on |t| ≤ ℓ.
- **"Safe but loose" is wrong.** Steep walls either side of a nearly flat dip reach 0.997 of the bound. A dip of 0.6σ then has λ₁ = 3.42, not eternal. 0.641 is sharp; the 0.19σ is only the widest among the shapes they drew.

**The source models.** From the source's rounded parameters, ℓ/σ = 73,800, 164,600 and 2,730 with H/2π, and V does fall for ℓ before each minimum, so Claim 1 applies. With the source's constant-roll noise at the maximum (its table, cut-off 0.01) a kick is 6 to 11 times bigger, giving roughly 450 to 14,500. The conclusion is untouched.

**Claim 2 holds.** H = A†A with A = (σ∂ − s/σ)/√2, the trial function is even and decreasing, and the triangle inequality is an equality for the parabola. I reproduce 2.662 (one kick), 2.990 (1.5) and 3.000 (3) with a separate finite-volume code. It is a slow-roll statement only: see the next point.

**Claim 3 needs a fix.** If |s| ≤ η|φ − φ₀| holds for all φ and there is no exit, nothing ever leaves and λ₁ = 0, so the "PROVED" version says nothing. The content is in the cut that the report calls "argued". It can be closed for wide windows:
- Under the push, Z settles to a fixed Gaussian spread, so for a window of half-width R and a fixed time T the chance Q of staying inside and returning to a fixed central set tends to a constant q_T as R → ∞, and q_T is as near 1 as we like for a large set and long T.
- P ≥ Q exp[−(K + 1/e)/Q], where K ≤ η′T + constant is the cost. Chaining blocks of length T gives λ₁(R) ≤ [(η′T + constant)/q_T − ln q_T]/T.
- Take R, then T, to infinity: the limit of λ₁(R) is at most η′ = 3η/(3 − η).

This is a sketch and nobody has checked it. It has no error bar at finite R.

There is also a gap to state. For a pure hilltop with momentum the rate is the growing root, (−3 + √(9 + 12η))/2, which passes 3 at **η = 6**, not 3. That is the source's η_V ≥ −6. So with momentum the "2.99 within 1.5 kicks" rule isn't the true border, and Claim 3 covers only η < 3/2.

**The ripple table.** For the narrowest ripple (0.13σ) the report gives 50 with momentum. A deterministic grid (`dip2d.py`) gives 10.20 and 10.21 at two resolutions. A simulation started at rest in the dip with 40,000 copies gives 10.2 in its middle third (`dip_mc.py`). Theirs started at floor speed with 1,500 copies; I get 46 to 52 that way, because almost no copy finds the slow trapped state. It couldn't have been the full rate anyway, since the floor alone gives 46.2. For 0.26σ and 0.52σ I get 4.13 and 1.31, against 4.20 and 1.31. The narrow ripple is still not eternal. The simulated border near 0.3σ stands.

## 5. Is the test itself meaningful here?

What a sceptical cosmologist would say:

- **It isn't a Markov problem at the step.** Noise at the coarse-graining scale comes from modes shaped by the path's own past. The path noise differs from H/2π by up to 1.6 in size on the floor and depends on the cut-off (at 0.01 it nearly vanishes at the slowest point). A rate that moves from 46 to between 17 and 21 with a choice made by hand is an estimate, not a prediction. This hits the numbers, not the sign, except in the harshest case above.
- **In the ultra-slow-roll phase the slow-roll equation is simply wrong,** since the speed is not s. But λ₁ is about paths that survive for ever, and these forget their entry speed within an e-fold or so. For field-only noise the momentum argument in section 2 makes that exact. So the test is reasonable for the *floor*, and says nothing about the ultra-slow-roll entry that makes the peak.
- **λ₁ is the N → ∞ rate.** The source itself shows a model whose tail near one e-fold falls as e^{−32.7N} while its true rate is 0.4. Black holes and eternity probe different parts of the tail.
- **It counts the expected volume in one time slicing.** A patch with rate below 3 may still end everywhere almost surely; the average is carried by very rare paths. Whether that matters is the measure problem, which the source leaves open.
- **"Full range" means up to the CMB scale.** The continuation to Planck density relies on a slope written down by hand for 54 Planck units. I didn't recheck its 38.9.
- **Gravity.** Paths that linger sit inside type II fluctuations, where separate universes with one H each are at their weakest.
- **Is it an inflection-point model?** The source's abstract describes "a local maximum next to a local minimum". On that reading the answer is simply no, and B is a different class: a step onto a sloping floor, much like arXiv:2209.14183 with a smooth end.

## 6. Wording fixes

1. Replace "has λ₁ = 46 over the full range" with: "λ₁ is between 46 and 650 in our nine counts. A Gaussian-window Press-Schechter count gives 17 (δ_c = 0.45) or 8 (0.55). With noise computed along the background path these fall by 2 to 3 times, and the last is then at the border."
2. Replace "makes all the dark matter as black holes" with "can be tuned to make all the dark matter for any one counting recipe; the same model can be out by many orders of magnitude under another".
3. Replace "So eternal inflation is a feature of having a real dip, not of making black holes" with: "On this test, black hole dark matter doesn't force eternal inflation. A dip wider than 0.64 of a kick does. So does any wide enough stretch with a slope well below √6 σ, dip or not."
4. In A, say the slope bound with other noise needs κ to vary, and give the formula. Write |π| < √2.
5. Change 50 to 10.2 in the ripple table and drop "near the dip only". The run at friction 3 had not settled; the check at friction 60 (9.1) is fine, as I get 9.0.
6. Replace "the bounds are safe but loose" with "the length bound is sharp: steep-walled dips reach it".
7. Claim 3: "PROVED in the limit of a wide window, sketch only" or CONJECTURE until someone checks the sketch. Add that the hilltop border with momentum is 6.
8. Border: "f_PBH between about 4e3 and 1e17 depending on the count, in this family only".
9. "2,700 to 156,000 kicks": use 2,700 to 165,000, from the rounded parameters, and say it uses H/2π.
10. Say V has no minimum after inflation, so reheating is not modelled.

## 7. What I didn't check

The light-hole gamma-ray sums, the 38.9 bound up to Planck density, the first-passage recipe in `pbh.py`, the change in P(k) from ripples, loop corrections, and whether anyone has published these bounds before.
