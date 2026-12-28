# Is the growing noise a real problem for real particles?

**28 December 2026. AI work by one agent. Nobody has refereed it, and no specialist has checked it.**

## Answer

**The growth is real on a fixed random web, but it belongs to one way of adding mass. It isn't a reason to give up random webs. A mass that changes with time, as ours did in the early universe, turns out to be the easy case.**

1. **You can't quantise it away or blur it away.** Every quantum state must grow with it, and a blurred detector sees the same rate, only later.
2. **Spin-1/2 is worse.** In our toy electron, noise doubles in about 10⁻³² s, not minutes, and finer webs make it faster. A smoother rule needs a blur of a centimetre.
3. **Changing masses do little harm.** Put the mass *at the receiver* in the kernel and insert only the difference. For the Higgs and top at the electroweak transition, the noise's growth exponent is then 0.005 to 0.2. It has to reach about 100 to matter.
4. **A mass that switches at one moment has an exact quiet rule in two dimensions.** It's Duhamel's formula with two quiet kernels. That answers half of the first test case in the main README. It doesn't cover a boundary standing in space, or a mass that never stops changing.
5. **The inserted mass is already ruled out by dull facts**, such as an electron that sits in a trap for months.

This doesn't meet the project's bar. It narrows the main question: **the hard case is a mass that differs from place to place for ever, not one that changed long ago.**

## Claims

| # | Claim | Label | How checked |
| --- | --- | --- | --- |
| 1 | The rate behind "2.7 times every four minutes" is right: 242 s, for the root mean square of a classical scalar, with Johnston's link sum in D = 4 | Leading order: CONJECTURE, as in the paper's own notes. Arithmetic checked | `rates.py`, a fresh derivation |
| 2 | On any web, a growing commutator forces growing vacuum fluctuations in every state | PROVED (one line). The inequality is KNOWN | Section 2, `quantum.py` |
| 3 | Picking another state can't remove it. Rescaling the field by fixed factors can't either, without spoiling the average | PROVED | Section 2 |
| 4 | Blurring leaves the rate alone and shrinks the start by about (ℓ/L)³ in D = 4 | Rate: NUMERICAL in D = 2, PROVED only as "still grows". Start: CONJECTURE, leading order | `smear2d.py` |
| 5 | In D = 2 typical webs grow too, at about the rate of the root mean square | NUMERICAL | 0.112 to 0.123 against 0.124 |
| 6 | Spin-1/2 toy, mean square: rate m/√2 in D = 2 at any density, and about 0.84√(m/ℓ) in D = 4 | Leading order from an exact equation for the toy. NUMERICAL | `dirac2d.py`, `dirac4d.py`. Nothing fitted |
| 7 | In Johnston's "square root" scheme the part of the spin-1/2 wave even in m is exactly −m times the scalar one, so it grows at least as fast | PROVED | Section 3 |
| 8 | Johnston's suggested fermion rule, {ψ, ψ†} = iΔ with a purely retarded Δ, always has states of negative norm | PROVED | Section 3 |
| 9 | If two webs share a fraction q of their points, the product of their responses still grows. The rate falls by about q in D = 2 | PROVED in D = 2 | `overlap.py` |
| 10 | Any change of mass that ends at some time leaves no late growth for a fixed source, if the receiver's mass is in the kernel | PROVED, from Theorem 9(a) of Gravity 13. The average is exact in D = 2 and approximate in D = 4 | Section 5 |
| 11 | For a mass that switches at one time, the one-crossing rule has the exact average in D = 2 and noise that grows no faster than a power | PROVED here, unrefereed | `step.py` |
| 12 | At Planck spacing the growth exponent from the electroweak switch-on is 0.005 to 0.2 | CONJECTURE: flat-space rate used in an expanding universe | `history.py` |
| 13 | A quantum field with mass switched on at random points in continuous space makes energy from nothing, without limit unless large momenta are cut off | PROVED for that model at first order. KNOWN in kind | `history.py` |

## 1. The four-minute number

A free hop has mean square F(τ) = (ρ/24π²)e^(−ρV) for Johnston's link rule. Each stop multiplies by −m²/ρ. So the mean square M obeys M = F + (m⁴/ρ)F∗M to leading order, which acts like a wave equation □M = s²M with

s² = (m⁴/ρ)·4π∫τF dτ, so **s = 0.255 m²ℓ** and the root mean square grows at 0.127 m²ℓ.

For the electron at the Planck length that's one factor of 2.7 per **242 s**.

- It holds for D = 4, the link sum, a classical scalar and an ensemble of webs. In D = 2 the rate for chains is m³/8ρ, a different law.
- It isn't in Gravity 13 itself. It's in `../../named-problems/q0031/no-go/REPORT.md`, claim E.
- **A finite lifetime doesn't help.** The noise travels in hops of proper time about ℓ, so a decay width Γ changes the rate by only about Γℓ. The Higgs decays in 10⁻²² s and its noise would still grow.
- **It needs boosts of about 10⁴⁵** (electron) or 10³⁵ (Higgs). If exact relativity stops before that, this channel closes. That's an escape, at the price of a preferred frame.

## 2. A quantum scalar field

The standard construction ([Johnston, 0909.0944](https://arxiv.org/abs/0909.0944); reviewed in [2306.04800](https://arxiv.org/abs/2306.04800)) builds everything from the retarded matrix. So the growth goes straight in.

**PROVED.** The commutator is iΔ. Any state has a positive W with W − Wᵀ = iΔ, so |Δ_xy|² ≤ 4W_xx W_yy. This is the uncertainty principle. If Δ grows, W grows in every state. Also, Δ is what a classical source does to the average field, and no state enters that.

- **Rescaling** φ_x by a fixed λ_x multiplies Δ_xy, and its average, by λ_xλ_y. The average is only right if every λ is the same. (We didn't treat a λ that depends on the web.)
- **What does average away:** the average of Δ over webs is exactly right. The trouble is only in things quadratic in Δ, such as a probability.

Runs in D = 2 (m = ρ = 1, blurred by 1.5 in space and 0.4 in time, two blobs T/2 apart):

| T | Webs | Commutator, rms: inserted | In the kernel | Vacuum spread √(W_AA W_BB), rms: inserted | In the kernel |
| --- | --- | --- | --- | --- | --- |
| 12 | 200 | 0.139 | 0.082 | 0.154 | 0.143 |
| 24 | 60 | 0.165 | 0.068 | 0.280 | 0.196 |
| 36 | 24 | 0.263 | 0.070 | 0.488 | 0.218 |
| 48 | 12 | 0.549 | 0.024 | 0.939 | 0.234 |
| 60 | 6 | 0.710 | 0.043 | 1.25 | 0.206 |

The last two rows rest on few webs. Every pair satisfied the bound. The earlier test in `../../one-cause/break/REPORT.md` used single points. This one uses blurred fields and gives the same picture.

## 3. Spin-1/2

**What exists.** We opened these.

- [Johnston's thesis, 1010.5514](https://arxiv.org/abs/1010.5514), chapter 6: two sketches, a checkerboard and a square root of the scalar propagator. Neither is finished.
- [Bhatt, zenodo.23029357](https://doi.org/10.5281/zenodo.23029357), September 2026, not peer reviewed: a spin-1/2 rule in 1+1 dimensions with the right average. Its Proposition 10.1 says that every term after the first has infinite variance. Blurring the ends cures the first of these.
- [Noldus, 1305.0443](https://arxiv.org/abs/1305.0443): a Dirac theory that allows negative norms. [Sverdlov, 0808.2956](https://arxiv.org/abs/0808.2956): spinors built from holonomies. We read only the openings, and saw no noise result there.

**Route A. Apply (i∂̸ + m) to a scalar.** The noise is the scalar's, so the rate is too. But the mass must be uniform, or an extra ∂̸m term appears.

**Route B. Johnston's square root.** He takes R₀² = −ρΦ and R_m = R₀(1 − (m/ρ)R₀)⁻¹. The part even in m is (m/ρ)R₀²(1 + m²Φ/ρ)⁻¹ = **−mK**, where K is the scalar rule with inserted mass. So E|R_m|² averaged over ±m is at least m²E K². PROVED. Inserting m in place of m² doesn't escape.

**Route C. Our toy: one relativistic hop at a time, with m inserted.** The hop is the slashed derivative of a smooth, bounded scalar hop G₀(τ). It uses directions, so it isn't built from order alone. It shows what relativity demands of a bounded hop.

- A massless spin-1/2 hop grows with the boost. Its mean square carries an extra factor of t² that a scalar's doesn't, so distant points near the cone count for more.
- D = 2: (m²/ρ)·∫½ρ²u²e^(−2ρuv − su/√2) du dv = m²/2s² = 1, so **s = m/√2. Density drops out.**
- D = 4: (m²/ρ)·4π·(6/s⁴)·∫K²dτ² = 1, so **s = 0.84√(m/ℓ). A finer web is worse.** The 0.84 depends on the hop's shape. The scaling doesn't.

| D = 4 toy, mℓ = 0.3 | t = 3.5 | 4.5 | 5.5 | 6.5 |
| --- | --- | --- | --- | --- |
| Average field squared | 1.71 | 2.01 | 2.40 | 2.86 |
| Mean square, equation | 1.897 | 2.630 | 3.943 | 6.166 |
| Mean square, 3 webs | 1.896 ± 0.034 | 2.624 ± 0.021 | 3.957 ± 0.055 | 6.27 ± 0.12 |

At mℓ = 0.03 the average stays at 1.03 while the mean square's late rate is 0.1457, against 0.1460 from the formula. In D = 2 the fitted rms rates at ρ = 2, 6 and 18 are 0.42, 0.37 and 0.33, against 0.354. The median grows with them.

**For the electron at Planck spacing: one factor of 2.7 per 2×10⁻³² s.** If each hop is spread over a length ℓ_k, the rate falls to about √m·ℓ/ℓ_k^(3/2). To survive the age of the universe, ℓ_k would have to be over **1 cm**.

**But a true fermion can't do this.** Two short proofs:

- *Negative norms.* Johnston's {ψ_x, ψ†_y} = iΔ, with Δ purely retarded minus its transpose, is a Hermitian matrix with zeros on its diagonal. Its trace is zero, so it has a negative eigenvalue unless it's zero. Some state then has negative probability. A term on the diagonal is compulsory.
- *Bounded response.* With positive norms, the anticommutator S obeys |S_xy|² ≤ S_xx S_yy. If the diagonal is bounded, **the response can't grow at all.**

So growth in a spin-1/2 rule doesn't mean that electrons blow up. It means that the rule has broken quantum mechanics. In the same spirit: if every web conserved total probability in continuous space, and the average were the exact Dirac wave, the variance would be 1 − 1 = 0. So exact average, exact probability and noise can't all hold there. PROVED, and only for a field living in continuous space.

## 4. Finite sources and detectors

Relative noise for source and detector of size L ≥ 1/m, D = 4: Var/signal² ≈ m²ℓ⁴ sinh(sT)/(2sL³), which is about **(ℓ/L)³e^(sT)**. So noise beats signal at T ≈ 3 ln(L/ℓ)/s. Blurring over a metre instead of a Compton length costs only half as long again.

D = 2 runs with 300, 200, 120 and 70 webs (m = ρ = 1), rms and median of the blurred response:

| T | Blur 0.7 | Blur 3 | Blur 3, mass in the kernel |
| --- | --- | --- | --- |
| 12 | 0.344, 0.089 | 0.097, 0.048 | 0.048, 0.027 |
| 24 | 1.07, 0.29 | 0.38, 0.17 | 0.055, 0.042 |
| 36 | 2.80, 1.13 | 1.61, 0.55 | 0.057, 0.047 |
| 48 | 35, 4.0 | 6.6, 2.4 | 0.051, 0.044 |

With 40 more webs at T = 60, the rate for rms×√T is 0.13 to 0.14 at all three blurs, and 0.11 to 0.12 for the median. Theory for the rms is 0.124. Rare webs make the rms jumpy, above all at the narrowest blur.

**Mean square or typical?** Gravity 13 proves typical growth for a different class of rule in D = 4. For the link rule in D = 4, a step of duration 1/s chooses among about 1/(sℓ)² points, or 10⁹⁰ for the electron. So we expect nearly Gaussian noise and typical growth at the same rate. CONJECTURE.

## 5. A mass that changes

**The rule.** Between y and x, use the kernel for the mass *at x*, and insert only μ(z) − μ(x). It uses order and labels only.

- **PROVED (claim 10).** Suppose the mass changes however it likes and then settles. The difference is zero after that. For a fixed source, the rest of its future is a bounded region. Theorem 9(a) of Gravity 13 then bounds the response for all later times.
- **PROVED (claim 11), for one sudden switch from m₁ to m₂.** Take

  G(y, x) = K₂(y, x) − ((m₁² − m₂²)/ρ) Σ_z K₂(z, x)K₁(y, z), with z over points before the switch.

  *Average:* the intervals (y, z) and (z, x) don't overlap, so the average of the product is the product of the averages. In D = 2 those are exact, and what's left is Duhamel's formula for the exact wave. *Noise:* both kernels are bounded by a constant k, so |G| ≤ k + k²|m₁² − m₂²|N/ρ, with N the number of points between. Its mean square is at most a power of τ. ∎
- It stretches to any fixed number of switches, with a higher power.

D = 2, ρ = 1, m² from 0.49 to 1.44 half way:

| T | Exact average | One crossing: average, rms | Difference inserted: rms | All inserted: rms |
| --- | --- | --- | --- | --- |
| 8 | 0.053 | 0.056 ± 0.006, 0.245 | 0.30 | 0.34 |
| 24 | −0.049 | −0.035 ± 0.013, 0.262 | 0.97 | 1.9 |
| 48 | 0.072 | 0.103 ± 0.032, 0.247 | 5.2 | 33 |

**What it doesn't do.** A wave can cross a *standing* boundary any number of times, so the sum never stops. A mass that keeps changing for ever needs more and more switches. Those are still open.

**Slow changes.** With the difference inserted, the exponent is X = ∫0.255|δm²|ℓ dt.

| | Exponent X |
| --- | --- |
| Before the electroweak switch, 9×10⁻¹² s | 0.005 Higgs, 0.009 top |
| After it, as the mass settles, down to 1 MeV | 0.11 Higgs, 0.21 top |
| Uniform thermal masses of size gT, from the Planck era to 160 GeV | about 0.6g² in all |
| Noise beats signal | about 120 |

The reason is simple. In the radiation era T²t is about 1/ℓ, so m²ℓt is about (m/T)² divided by a large number. **When a mass turns on, the universe is always too young for its noise to grow.** So the early universe isn't where a changing mass hurts most. The danger is a small offset that lasts: today the exponent would pass 1 if δm²/m² stayed above 3×10⁻¹⁶ (electron) or 5×10⁻²⁷ (Higgs) across the whole universe for its whole age.

**Localised changes** near atoms or stars are smaller than the 1/s wavelength of the growing mode. So we expect this channel to leak away (CONJECTURE). The slow growth in wells that bind (Gravity 13) is separate.

## 6. The fixed web

It's used in exactly one place: E[G²] puts **the same points** in both factors. For two webs that share a fraction q of their points, D = 2 gives

E[G_C G_C'] = g² + q(m⁴/ρ) g²∗E[G_C G_C'].

At q = 1 it's the usual growth. At q = 0 it's the average squared, with no noise. At T = 16 the runs give 0.677 ± 0.022, 0.068 ± 0.010 and 0.012 ± 0.007 for q = 1, ½ and 0, against 0.667, 0.071 and 0.008.

**What a sum over webs would need:** in every probability, the webs in the two halves must share no fixed fraction of their points, or the terms where they do must cancel. Averaging probabilities over webs isn't enough. Making web geometry classical ties the halves together and brings the growth back. Nobody has a rule for this sum ([2306.04800](https://arxiv.org/abs/2306.04800) calls it "beyond our current understanding"), and we don't offer one.

## 7. Bottom line

D = 4, mass inserted for ever, blurred over one Compton length.

| | Electron | Higgs-like | Top mass |
| --- | --- | --- | --- |
| Scalar at Planck spacing: factor of 2.7 | 242 s | 4×10⁻⁹ s | 2×10⁻⁹ s |
| Noise beats signal | **5 hours** | **0.24 µs** | **0.12 µs** |
| Hop spread over 10⁻¹⁹ m: factor of 2.7 | 6×10¹⁰ years | 1 year | 6 months |
| Noise beats signal | 3×10¹² years | 40 years | 20 years |
| Spin-1/2 toy, Planck spacing: factor of 2.7 | 2×10⁻³² s | 4×10⁻³⁵ s | 3×10⁻³⁵ s |
| Spin-1/2 toy, hop spread over 10⁻¹⁹ m | 10⁻⁸ s | 2×10⁻¹¹ s | 2×10⁻¹¹ s |

- **In the lab:** hours for an electron-mass scalar, far less for anything heavier.
- **In the early universe:** harmless if only the change is inserted. If all of it is, heavy scalars fail within 0.3 µs.
- **Across the universe:** hopeless at Planck spacing. With ℓ_k = 10⁻¹⁹ m only the electron-mass scalar gets by.
- These columns use masses only. Electrons and tops aren't scalars, and the top decays at once.
- **On 10⁻¹⁹ m.** [1512.02083](https://arxiv.org/abs/1512.02083) quotes it from collider data for *other* nonlocal theories, and gets 2×10⁻¹⁵ m from an oscillator. We know of no measured limit for causal sets. With a spread hop, the massless wave must also be written as a direct kernel, not stepped.

## 8. Is it real, or an artefact?

**An artefact of inserting a uniform mass, and a real warning about anything else that's inserted.**

- **Facts that contradict it.** One electron stays in a trap ["for as long as desired – regularly months at a time"](https://arxiv.org/abs/1009.4831). Five hours would be the limit for a scalar version. The Higgs field gives all electrons the same steady mass, and its own inserted mass would drown it in under a microsecond.
- **A sharper clash comes first.** Take a quantum field in continuous space whose mass acts only at random points. It feels a white-noise mass of strength κ = m⁴ℓ⁴, and creates pairs at κΛ⁴/128π⁴ per volume and time, where Λ is the largest momentum that feels it. With the electron's mass, the energy made by now passes the critical density if Λ is over 11 GeV. With no cutoff it's infinite at once. This hits a *difference* in mass too: at the electroweak transition it's safe only if Λ is below 7×10¹³ GeV. The infinity is KNOWN for relativistic noise with no memory (Pearle and Myrvold, cited in Gravity 13). **Whether it carries over to a field that lives only on the web is open**, as energy isn't defined there. The exponents of section 5 don't cure this one.
- **Who should care.** People who simulate massive or interacting fields on webs, and anyone building a spin-1/2 rule. For them, positivity is the better test: check that the anticommutator has no negative eigenvalues.

## Weakest steps

1. **Claims 1 and 4 in D = 4 are leading order.** The simulations at reachable masses also contain the average's own growing mode.
2. **The spin-1/2 rates are for our toy**, with a made-up hop and direction information. A cleverer rule, where jumps cancel stops, could do better. Bhatt's rule is less smooth than ours, and its variance is infinite.
3. **Section 5's cosmology** uses a flat-space rate and assumes that expansion changes only prefactors.
4. **Claim 11 is new to us and has had no search and no referee.** The proof is five lines, but in D = 4 the kernels are only approximately right.
5. The glow estimate is for a field in continuous space, not on a web.
6. The quantum table has 6 to 24 webs at late times.

## Mistakes on the way

Our first D = 4 spin-1/2 hop left out a delta function on the light cone. Its *average* blew up, which would have looked like fast noise growth. A second cut-off error did the same at small mass. Both are fixed, and the notes are in `dirac4d.py`.

## What this leaves open

- **A quiet rule for a boundary that stands still in space.** The one-crossing rule needs each path to cross once.
- **Is there a spin-1/2 rule on a web whose anticommutator has no negative eigenvalues?** If its diagonal is bounded, it can't grow.
- **Does a field that lives only on the web glow?**

## Files

`rates.py` (sections 1, 3, 4, 7), `quantum.py` (2), `dirac2d.py` and `dirac4d.py` (3), `smear2d.py` (4), `step.py` and `history.py` (5, 8), `overlap.py` (6). Each has a matching `.out`. The longest takes about 8 minutes on one core. `KILL.md` was written first.
