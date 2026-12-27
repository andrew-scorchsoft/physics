# K06: can an inflection-point model make all the dark matter as black holes without inflating forever?

27 December 2026. Done by one agent. **No referee and no specialist has checked any of it.** Definitions and earlier work are in [PRIOR-WORK.md](PRIOR-WORK.md).

## Answer

The question is from arXiv:2507.15522 (Tomberg and Dimopoulos): "Whether a non-eternal inflection point model can produce a high abundance of PBHs is an open question." Their test is that inflation is eternal when the lowest rate λ₁ is 3 or less.

- **Yes, if the potential always slopes downhill.** We built a smooth example. It fits the CMB numbers we checked, makes all the dark matter as black holes of about 2e20 g, and has λ₁ = 46 over the full range. (NUMERICAL, with a proved lower bound of 46.18 for the source's equation.)
- **No, for the authors' own shape, a minimum followed by a maximum, unless the pair is less than 0.64 of one quantum kick apart.** (PROVED for the source's equation.) Their three examples are 2,700 to 156,000 kicks apart.

So eternal inflation is a feature of having a real dip, not of making black holes. **This does not meet the project's bar.** It answers a question the authors asked, under the assumptions below. It is not a step towards unification.

Notation: M_Pl = 1, σ = H/2π is one quantum kick per e-fold, and s = −d(ln V)/dφ is the slope, which is also the slow-roll speed per e-fold.

## Kill tests, in the order we ran them

1. **Is it already answered?** We read Silva Dias (DOI 10.65932/car-2026-1-1) as a web page. The word "eternal" does not appear. It assumes a rate of exactly 3 as a benchmark and solves no potential. Not an answer. We did no other new literature search beyond PRIOR-WORK.md.
2. **Does the rate survive the full range?** Yes. The bound in A below settles it without solving anything.
3. **Do the light holes kill it?** They kill the plain two-slope model (arXiv:2209.14183 says so). Here the floor lasts only a few e-folds, so they don't.
4. **Do momentum and the true noise kill it?** Not in the tests we could do. See "What isn't shown".

## A. A minimum slope is enough

**Claim (PROVED for the source's equation).** If s ≥ s_min > 0 and σ ≤ σ_max over the range, then λ₁ ≥ s_min²/(2σ_max²).

*Proof.* Let L g = s g′ + ½σ²g″ and f = exp(−κ(φ − φ_end)) with κ > 0. Then f ≥ 1 in the range and L f = (−κs + ½κ²σ²) f ≤ −λ f, with λ = κs_min − ½κ²σ_max². So e^{λN} f(φ_N) can only fall on average, and P(still inflating at N) ≤ f(φ₀) e^{−λN}. A reflecting or absorbing wall at the CMB end keeps this true, since f′ < 0 there. Choose κ = s_min/σ_max². ∎

- So the simple rule holds: **a slope that never drops below √6 σ (slow-roll power below 1/6) rules out eternal inflation**. The v″ correction we expected is not needed. The slow-roll criterion itself is KNOWN (arXiv:0802.1067). The method is a standard one.
- **With momentum (PROVED for friction 3 and field noise σ).** Take dφ = π dN + σdW and dπ = −3(π − s)dN. Then Z = φ + π/3 obeys dZ = s dN + σdW exactly, so the same proof works with f = exp(−κZ), as long as |π| is bounded, which it is while inflating (|π| < √6). The entry speed drops out. We dropped terms of relative size ε/3, which is about 1e-4 at the kink and far smaller on the floor.
- With other noise, replace σ² by the variance of the noise in Z.

## B. The example

s(φ) = [C₀ + C₁√((φ + 0.7)² + 0.09)]·½[1 − tanh((φ − φ₁)/w)] + s_f + κw₂ ln(1 + e^{(φ − φ₂)/w₂})

That is a CMB slope, a smooth step down to a small floor s_f, then a smooth ramp that ends inflation. C₀ = 0.00774, C₁ = 0.0161, φ₁ = 0.86, w = 0.002, κ = 1, w₂ = 1e-5. The other numbers are in `tuned.json`. V has true inflection points (V″ = 0) but no point with V′ = 0.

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

**How far from eternal?** In this family, lowering the floor until (min s/σ)²/2 = 3 gives f_PBH between 6e11 and 1e17. Black holes overproduce long before eternal inflation starts. (NUMERICAL, using linear perturbations past where they are reliable.)

## C. Why a real dip fails

All for the source's equation with constant σ. Cutting the range with absorbing walls can only raise λ₁, so an upper bound on a piece is an upper bound on the whole.

**Claim 1 (PROVED).** Suppose V has a minimum at φ_m, then a maximum at φ_M = φ_m + ℓ, and falls all the way from φ_m − ℓ to φ_m. Then **λ₁ ≤ π²σ²/(8ℓ²)**, whatever the depth. So λ₁ > 3 needs ℓ < πσ/√24 = 0.641σ.

*Proof.* With ρ = exp(2∫s dφ/σ²), λ₁ is the minimum of ½σ²∫ρg′²/∫ρg² over g that vanish at the ends. Use g = cos(πt/2ℓ), t = φ − φ_m, on |t| ≤ ℓ. There ρ rises to φ_m and then falls, so it is a sum of positive multiples of indicators of intervals [−p, q] containing t = 0. On each one ∫g′² ≤ (π/2ℓ)²∫g², because ∫₀^p sin² ≤ ∫₀^p cos² for this argument when p ≤ ℓ. Add them up. ∎

**Claim 2 (PROVED).** Let V′(φ₀) = 0 and |(ln V)″| ≤ η on |φ − φ₀| ≤ R, inside the range. Then λ₁ is at most the rate of a pure parabolic maximum of curvature η on that window, 2ηg with ₁F₁(g; ½; −ηR²/σ²) = 0 (the source's formula).

*Proof.* For any trial ψ vanishing at the window's ends, λ₁∫ψ² ≤ ½∫(σψ′ − sψ/σ)² ≤ ½∫(σ|ψ′| + η|φ − φ₀||ψ|/σ)². Take ψ as the parabola's ground state, which is even and falls away from φ₀. The last expression is then exactly the parabola's rate. ∎

So λ₁ > 3 needs |(ln V)″| above 2.66 within one kick of *every* stationary point, and above 2.99 within 1.5 kicks. This covers minima, maxima and exactly flat inflection points.

**Claim 3, with momentum (PROVED if the slope limit holds everywhere; the cut to a finite window is argued, not proved).** If |s| ≤ η|φ − φ₀| with η < 3, then λ₁ ≤ 3η/(3 − η), which is below 3 for η < 3/2.

*Proof.* Put φ₀ = 0 and add a push u to the noise. Paths that never leave under the push give λ₁ ≤ ½⟨u²⟩. Choose σu = −s − cZ, so Z settles to variance σ²/2c. From dπ = −3(π − s)dN, |π| ≤ |s| in root mean square. With φ = Z − π/3 this gives |s| ≤ η′|Z|, η′ = η/(1 − η/3). The cost is at most (η′ + c)²/4c, which is η′ at c = η′. ∎
Cutting to a window of half-width R should add corrections of order exp(−η′R²/σ²).

**Checks (NUMERICAL, `nogo.py`).** None of 580 random dips broke Claim 1, or Claim 2 in 2,922 windows. The widest non-eternal dip was 0.19σ, so the bounds are safe but loose.

**The loophole.** We put a real minimum and maximum into the tuned model:

| Minimum to maximum, in σ | λ₁, source's equation | Rate with momentum | Largest change in P(k) |
|---|---|---|---|
| 0.13 | 7.9 | 50, near the dip only | 0.1% |
| 0.26 | 2.6 | 4.2 | 0.3% |
| 0.52 | 0.62 | 1.3 | 0.6% |
| 1.04 | 0.08 | 0.26 | 1.2% |

The simulations put an exit wall a few σ past the dip, where the slope is about 10σ again.

So a non-eternal model with a dip does exist on paper. But the dip is narrower than one kick, changes the spectrum by about 0.1%, and needs |(ln V)″| of about 70 there. It is a ripple on a sloping floor, not the authors' kind of model.

## Momentum and noise (`momentum.py`)

- **Momentum, NUMERICAL.** Simulating field and momentum together gives 46.193 and 73.623, the same as with one variable. The dip runs come back to the one-variable answer when friction is turned up to 60: within 16% for the narrowest dip and 3% from 0.52σ up.
- **Noise, NUMERICAL.** Using the noise computed from the exact modes along the background path, at cut-offs 0.5, 0.1 and 0.01, the rate falls to 17.6 to 21.8 (first row) and 28 to 32 (compaction > 0.587). Still far above 3.

## What isn't shown

- **The true noise on rare paths.** It depends on each path's own history. We used H/2π, or the noise along the background path. Paths that linger on the floor should settle to H/2π, but we argue that rather than prove it.
- **The black hole count.** Every method here is a simple estimate. They disagree widely, which is why there are nine. None uses a full simulation of the tail or of collapse. Our result needs only that the true count wants a peak power well below 1/6.
- **Loop corrections**, which are debated for sharp steps, and gravity's back-reaction.
- **Naturalness.** φ₂ must be set to about 1e-5 in φ, and s_f is put in by hand. Nothing explains the shape.
- **CMB fit.** We checked amplitude, tilt and r at the pivot, not a likelihood.
- **Claims 1 and 2 with momentum.** The simulated border is near 0.3σ for one dip shape. There is no proof.

## What it rules out, and what next

- It rules out the idea that black hole dark matter from single-field inflation must bring eternal inflation with it.
- It rules out saving the usual minimum-then-maximum models by tuning, unless the dip shrinks below a kick.
- Next: a fresh referee for A and C, then a new literature search on the final claims. After that, noise computed along each path would test the biggest gap.

**Would the authors find their question answered?** We think so: yes for sloping inflection points, no for real dips. They may say their "inflection point" always means a dip, in which case C is the answer and B shows how to avoid it.

## Files

`model.py` (potential, background, perturbations), `pbh.py` (tuning, writes `tuned.json`), `rate.py` (full-range rate), `momentum.py`, `nogo.py`, `extras.py` (Planck density, eternal border, light holes). Output is in `results.out`. Set `OPENBLAS_NUM_THREADS=1`. Each run takes under two minutes if you pass a few convention names at a time.
