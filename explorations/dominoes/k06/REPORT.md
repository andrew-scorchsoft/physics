# K06: can an inflection-point model make all the dark matter as black holes without inflating forever?

27 December 2026. A fresh AI referee [derived both bounds before seeing ours and rebuilt the example](REFEREE.md). The answer held, but our safety margin was overstated and one number was wrong. This page has the corrections. Another agent then [computed the published potential's rate without seeing ours](REFEREE-CUSP.md), and its numbers are used below. No specialist has checked anything. Definitions and earlier work are in [PRIOR-WORK.md](PRIOR-WORK.md), and a second search on the final claims is in [PRIOR-WORK-2.md](PRIOR-WORK-2.md).

## Answer

The question is from arXiv:2507.15522 (Tomberg and Dimopoulos): "Whether a non-eternal inflection point model can produce a high abundance of PBHs is an open question." Their test is that inflation is eternal when the lowest rate λ₁ is 3 or less.

- **Yes, if the potential always slopes downhill.** A potential published this month by others ([2612.03968](https://arxiv.org/abs/2612.03968)), with about a third of the dark matter as black holes, has λ₁ of about 95 from the CMB scale to the end. Our own smooth example can be tuned to make all the dark matter for any one counting recipe. Then λ₁ is between 46 and 650 in our nine counts. A Gaussian-window Press-Schechter count gives 17 (δ_c = 0.45) or 8 (0.55). With noise computed along the background path, the rates for our own model fall by 2 to 3 times, and the last is then at the border. (NUMERICAL, with proved lower bounds for the source's equation.)
- **No, for the authors' own shape, a minimum followed by a maximum, unless the pair is less than 0.64 of one quantum kick apart.** (PROVED for the source's equation.) Their three examples are about 2,700 to 165,000 kicks apart, using H/2π and their rounded parameters.

On this test, black hole dark matter doesn't force eternal inflation. A dip wider than 0.64 of a kick does. So does any wide enough stretch with a slope well below √6 σ, dip or not. *An earlier version said eternal inflation is a feature of having a dip. That was FALSE as worded.* **This does not meet the project's bar.** It answers a question the authors asked, under the assumptions below. It is not a step towards unification.

Notation: M_Pl = 1, σ = H/2π is one quantum kick per e-fold, and s = −d(ln V)/dφ is the slope, which is also the slow-roll speed per e-fold.

## Kill tests, in the order we ran them

1. **Is it already answered?** We read Silva Dias (DOI 10.65932/car-2026-1-1) as a web page. The word "eternal" does not appear. It assumes a rate of exactly 3 as a benchmark and solves no potential. Not an answer. A [second search](PRIOR-WORK-2.md) found nobody who answers the question, but much of A and B rests on published pieces.
2. **Does the rate survive the full range?** Yes. The bound in A below settles it without solving anything.
3. **Do the light holes kill it?** They kill the plain two-slope model (arXiv:2209.14183 says so). Here the floor lasts only a few e-folds, so they don't.
4. **Do momentum and the true noise kill it?** Not in the tests we could do. See "What isn't shown".

## A. A minimum slope is enough

**The bound is KNOWN in substance.** [gr-qc/0608019](https://arxiv.org/abs/gr-qc/0608019) has the test through the lowest energy of the matching quantum problem, and the maths is a case of the "Main Lemma" in [math/0208034](https://arxiv.org/abs/math/0208034). What we add is a short exact proof with no slope-derivative term.

**Claim (PROVED for the source's equation).** If s ≥ s_min > 0 and σ ≤ σ_max over the range, then λ₁ ≥ s_min²/(2σ_max²).

*Proof.* Let L g = s g′ + ½σ²g″ and f = exp(−κ(φ − φ_end)) with κ > 0. Then f ≥ 1 in the range and L f = (−κs + ½κ²σ²) f ≤ −λ f, with λ = κs_min − ½κ²σ_max². So e^{λN} f(φ_N) can only fall on average, and P(still inflating at N) ≤ f(φ₀) e^{−λN}. A reflecting or absorbing wall at the CMB end keeps this true, since f′ < 0 there. Choose κ = s_min/σ_max². ∎

- So the simple rule holds: **a slope that never drops below √6 σ (slow-roll power below 1/6) rules out eternal inflation**. The v″ correction we expected is not needed. The slow-roll criterion itself is KNOWN (arXiv:0802.1067). The method is a standard one.
- **With momentum (PROVED for field noise σ).** With φ′ = π and π′ = −(3 − π²/2)(π − s), the variable Z = φ + (1/√6) ln[(√6 + π)/(√6 − π)] obeys dZ = s dN + σdW exactly. So the same proof works with f = exp(−κZ), as long as |π| is bounded, which it is while inflating (|π| < √2). The entry speed drops out. (The leading form, φ + π/3, is KNOWN from [2101.05741](https://arxiv.org/abs/2101.05741). The exact form is the referee's.)
- **With other noise,** κ has to vary along the potential. If S² is the variance of the noise in Z, then λ₁ ≥ min over φ of [κs − ½S²κ² + ½S²κ′]. Putting S² straight into the simple bound is useless over the full range, because the noise grows on the final ramp.

## B. The examples

**One we didn't design.** The "smoothed cusp" of [2612.03968](https://arxiv.org/abs/2612.03968) always slopes downhill, has n_s = 0.976 and r = 0.031 by its authors' numbers, and makes about 32% of the dark matter as black holes. They don't mention eternal inflation. A fresh agent rebuilt it from the printed formula, with exact perturbations (NUMERICAL). Its n_s, r and peak power match the authors' table:

| Their threshold | n_s | Peak power | Slowest slope, in σ | λ₁, CMB scale to the end |
|---|---|---|---|---|
| 0.45 | 1.094 | 0.0039 | 16.6 | 138 |
| 0.55 (the main case) | 0.976 | 0.0055 | 13.8 | 95 |
| 0.60 | 0.906 | 0.0078 | 11.5 | 67 |

- Two methods for the rate agree to 1e-5. Including momentum changes nothing visible, and a local estimate with noise from the modes gives 79 to 111 for the main case.
- The overall height would have to be 33 times bigger before the rate fell to 3.
- Only the main case fits the CMB. Nobody here checked the authors' count of black holes.
- This holds up to the CMB scale only. Much higher up, at φ of about 17, the potential is flat enough to be eternal, as plateau models always are.
- Our own quick version, `cusp.py`, sets the height by slow roll and gives 170, 89 and 58. The table above is the better one.

**One tuned to all the dark matter.** It's a step onto a sloping floor, much like [2209.14183](https://arxiv.org/abs/2209.14183) with a smooth end.

s(φ) = [C₀ + C₁√((φ + 0.7)² + 0.09)]·½[1 − tanh((φ − φ₁)/w)] + s_f + κw₂ ln(1 + e^{(φ − φ₂)/w₂})

That is a CMB slope, a smooth step down to a small floor s_f, then a smooth ramp that ends inflation. C₀ = 0.00774, C₁ = 0.0161, φ₁ = 0.86, w = 0.002, κ = 1, w₂ = 1e-5. The other numbers are in `tuned.json`. V has true inflection points (V″ = 0) but no point with V′ = 0. It has no minimum after inflation either, so reheating isn't modelled.

Background and linear perturbations are solved exactly in linear theory (`model.py`). n_s = 0.970, r = 0.0032, and 51 or 54 e-folds after the pivot. Halving the step twice changes f_PBH by less than 0.1%.

We retuned the floor to make f_PBH ≈ 1 (0.91 to 1.08) for nine ways of counting black holes:

| Counting method | Peak power | Slowest slope, in σ | λ₁, full range | Light-hole sum |
|---|---|---|---|---|
| Gaussian ζ > 1 | 0.023 | 9.6 | 46.2 | 3e-10 |
| Gaussian ζ > 0.6 | 0.0084 | 16.7 | 139.7 | 5e-5 |
| Exponential tail (rate 3), ζ > 1 | 0.0023 | 31.3 | 490.9 | 2e-7 |
| Exponential tail (rate 3), ζ > 0.6 | 0.0018 | 36.0 | 646.8 | 2e-6 |
| First-passage tail, ζ > 1 | 0.013 | 13.1 | 86.1 | 0.28 |
| First-passage tail, ζ > 0.6 | 0.0055 | 18.6 | 172.8 | 4e-7 |
| Compaction > 0.42 | 0.0055 | 20.6 | 211.4 | 0.012 |
| Compaction > 0.5 | 0.0090 | 16.1 | 129.8 | 1e-5 |
| Compaction > 0.587 | 0.016 | 12.1 | 73.6 | 1e-8 |

"Light-hole sum" adds f/limit over masses above 2.5e13 g, using the gamma-ray formulas of arXiv:2002.12778. It must stay below 1. Mean masses are 2e20 to 4e20 g.

**The full-range rate, which the source could not compute.** λ₁ comes from shooting and from a matrix on about 12 million cells from the CMB scale to the end of inflation. The two agree to 0.001 or better, and both sit just above the proved bound (46.183 against 46.193 in the first row). Shooting is stable if you start at the CMB end, not at the end of inflation.

**No cut at the CMB scale is needed.** Continued upwards, this potential reaches Planck density at φ = −54, and the same type of bound gives λ₁ ≥ 38.9 for everything below that. We don't claim the formula is physical over such a range.

**The count matters a lot.** No single model here makes all the dark matter except by one chosen recipe: under another recipe the same model can be out by many orders of magnitude. The referee retuned it for plain Press-Schechter counts too:

| Count | Peak power | λ₁ | With path noise, cut-off 0.5 / 0.1 |
|---|---|---|---|
| Top-hat, δ_c = 0.45 | 0.0045 | 271 | not run |
| Top-hat, δ_c = 0.55 | 0.0066 | 181 | not run |
| Gaussian window, δ_c = 0.45 | 0.048 | 17.0 | 6.5 / 10.1 |
| Gaussian window, δ_c = 0.55 | 0.071 | 7.7 | 2.9 / 6.7 |

The last row pairs a window with a threshold meant for a different one, so it's arguably inconsistent, but people do use it. In short, λ₁ is about 1/(2 × floor power). The model is safe if the peak power needed is well under 1/6. Exponential tails lower the power needed, so they help.

**How far from eternal?** In this family, lowering the floor until (min s/σ)²/2 = 3 gives f_PBH between about 4e3 and 1e17 depending on the count, in this family only. Black holes overproduce before eternal inflation starts. (NUMERICAL, using linear perturbations past where they are reliable.)

## C. Why a real dip fails

**What's KNOWN.** The source already has the number 0.641σ for a parabola, calls eternal inflation "guaranteed" at the minima of its three models, and "likely" in general. We found no earlier example of Claim 1, which covers any shape and any depth, or of Claim 2.

All for the source's equation with constant σ. Cutting the range with absorbing walls can only raise λ₁, so an upper bound on a piece is an upper bound on the whole.

**Claim 1 (PROVED).** Suppose V has a minimum at φ_m, then a maximum at φ_M = φ_m + ℓ, and falls all the way from φ_m − ℓ to φ_m. Then **λ₁ ≤ π²σ²/(8ℓ²)**, whatever the depth. So λ₁ > 3 needs ℓ < πσ/√24 = 0.641σ.

*Proof.* With ρ = exp(2∫s dφ/σ²), λ₁ is the minimum of ½σ²∫ρg′²/∫ρg² over g that vanish at the ends. Use g = cos(πt/2ℓ), t = φ − φ_m, on |t| ≤ ℓ. There ρ rises to φ_m and then falls, so it is a sum of positive multiples of indicators of intervals [−p, q] containing t = 0. On each one ∫g′² ≤ (π/2ℓ)²∫g², because ∫₀^p sin² ≤ ∫₀^p cos² for this argument when p ≤ ℓ. Add them up. ∎

**Claim 2 (PROVED).** Let V′(φ₀) = 0 and |(ln V)″| ≤ η on |φ − φ₀| ≤ R, inside the range. Then λ₁ is at most the rate of a pure parabolic maximum of curvature η on that window, 2ηg with ₁F₁(g; ½; −ηR²/σ²) = 0 (the source's formula).

*Proof.* For any trial ψ vanishing at the window's ends, λ₁∫ψ² ≤ ½∫(σψ′ − sψ/σ)² ≤ ½∫(σ|ψ′| + η|φ − φ₀||ψ|/σ)². Take ψ as the parabola's ground state, which is even and falls away from φ₀. The last expression is then exactly the parabola's rate. ∎

So λ₁ > 3 needs |(ln V)″| above 2.66 within one kick of *every* stationary point, and above 2.99 within 1.5 kicks. This covers minima, maxima and exactly flat inflection points.

**Claim 3, with momentum (CONJECTURE: a sketch, for a very wide window).** *An earlier version called this proved when the slope limit holds everywhere. That says nothing, because then nothing ever leaves.* The [referee sketches a repair](REFEREE.md) that nobody has checked. For a pure hilltop with momentum the true border is a curvature of 6, not 3. If |s| ≤ η|φ − φ₀| with η < 3, then λ₁ ≤ 3η/(3 − η), which is below 3 for η < 3/2.

*Sketch.* Put φ₀ = 0 and add a push u to the noise. Paths that never leave under the push give λ₁ ≤ ½⟨u²⟩. Choose σu = −s − cZ, so Z settles to variance σ²/2c. From dπ = −3(π − s)dN, |π| ≤ |s| in root mean square. With φ = Z − π/3 this gives |s| ≤ η′|Z|, η′ = η/(1 − η/3). The cost is at most (η′ + c)²/4c, which is η′ at c = η′.
Cutting to a window of half-width R should add corrections of order exp(−η′R²/σ²).

**Checks (NUMERICAL, `nogo.py`).** None of 580 random dips broke Claim 1, or Claim 2 in 2,922 windows. The widest non-eternal dip we drew was 0.19σ, but the length bound is sharp: the referee's steep-walled dips reach 0.997 of it.

**The loophole.** We put a real minimum and maximum into the tuned model:

| Minimum to maximum, in σ | λ₁, source's equation | Rate with momentum | Largest change in P(k) |
|---|---|---|---|
| 0.13 | 7.9 | 10.2 | 0.1% |
| 0.26 | 2.6 | 4.2 | 0.3% |
| 0.52 | 0.62 | 1.3 | 0.6% |
| 1.04 | 0.08 | 0.26 | 1.2% |

The simulations put an exit wall a few σ past the dip, where the slope is about 10σ again. *An earlier version gave 50 for the first momentum rate. That was FALSE: the simulation hadn't settled. The 10.2 is the referee's, from a grid and a simulation.*

So a non-eternal model with a dip does exist on paper. But the dip is narrower than one kick, changes the spectrum by about 0.1%, and needs |(ln V)″| of about 70 there. It is a ripple on a sloping floor, not the authors' kind of model.

## Momentum and noise (`momentum.py`)

- **Momentum, NUMERICAL.** Simulating field and momentum together gives 46.193 and 73.623, the same as with one variable. The dip runs come back to the one-variable answer when friction is turned up to 60: within 16% for the narrowest dip and 3% from 0.52σ up.
- **Noise, NUMERICAL.** Using the noise computed from the exact modes along the background path, at cut-offs 0.5, 0.1 and 0.01, the rate falls to 17.6 to 21.8 (first row) and 28 to 32 (compaction > 0.587). Those are for a window round the floor. The referee's full-range bound gives 17.5 to 20.7 for the first row. See the table in B for a harsher count that falls to the border.

## What isn't shown

- **Whether this equation can be trusted so deep in the tail.** [2111.09332](https://arxiv.org/abs/2111.09332) and [2212.02535](https://arxiv.org/abs/2212.02535) argue that it may not be. The test is reasonable for lingering on the floor, and says nothing about the fast entry that makes the peak.
- **The true noise on rare paths.** It depends on each path's own history. We used H/2π, or the noise along the background path. Paths that linger on the floor should settle to H/2π, but we argue that rather than prove it.
- **The black hole count.** Every method here is a simple estimate. They disagree widely, which is why there are nine. None uses a full simulation of the tail or of collapse. Our result needs only that the true count wants a peak power well below 1/6.
- **Loop corrections**, which are debated for sharp steps, and gravity's back-reaction.
- **Naturalness.** φ₂ must be set to about 1e-5 in φ, and s_f is put in by hand. Nothing explains the shape.
- **CMB fit.** We checked amplitude, tilt and r at the pivot, not a likelihood.
- **What "inflection point" means.** If it means a maximum beside a minimum, as the source's abstract says, the answer is simply no.
- **Claims 1 and 2 with momentum.** The simulated border is near 0.3σ for one dip shape. There is no proof.

## What it rules out, and what next

- It rules out the idea that black hole dark matter from single-field inflation must bring eternal inflation with it.
- It rules out saving the usual minimum-then-maximum models by tuning, unless the dip shrinks below a kick.
- Next: noise computed along each path would test the biggest gap.

**Would the authors find their question answered?** We think so: yes for sloping inflection points, no for real dips. They may say their "inflection point" always means a dip, in which case C is the answer and B shows how to avoid it.

## Files

`model.py` (potential, background, perturbations), `pbh.py` (tuning, writes `tuned.json`), `rate.py` (full-range rate), `cusp.py` (the published potential), `momentum.py`, `nogo.py`, `extras.py` (Planck density, eternal border, light holes). Output is in `results.out`. Set `OPENBLAS_NUM_THREADS=1`. Each run takes under two minutes if you pass a few convention names at a time.
