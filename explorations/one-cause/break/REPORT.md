# Trying to break the link between Gravity 13 and Gravity 23

**27 December 2026. AI work by one agent, told to break the link. Nobody has refereed it, and no specialist has checked it.**

## Summary

**Verdict: KILL D121 as "one cause, one theorem, matching ways out".** One remark is worth adding to the papers.

- **What they share is one known line:** a non-negative quantity that's the same at every boost adds up to zero or infinity. Gravity 13 already says so: it cites Pearle and Myrvold for it and adds, "Here everything is finite, and the same freedom drives a feedback."
- **Boosts aren't the cause of the growth in general.** Take away space, so that there are no boosts, and the growth of Gravity 13's exact example is still there. In one quantum model with a largest momentum, the glow is finite and the growth goes on.
- **The glow doesn't need the feedback.** Additive relativistic noise glows without limit and amplifies nothing.
- **The ways out don't match, and this can be proved.** Gravity 13 has two fields with the same average, one noisy and one quiet. Gravity 23's least noise depends only on the average. So it charges both the same.
- **What survives is a different link: uncertainty.** If a response grows, quantum fluctuations must grow too. That isn't about boosts. It makes a prediction for quantum fields on random points, which our simulations agree with.

Nothing here meets the repo's bar.

## 1. Where the infinite volume enters

| | Gravity 13 | Gravity 23 |
| --- | --- | --- |
| Space it lives in | Position: steps ζ of fixed proper time from a point | Momentum: total momentum P of fixed s, or k on a mass shell |
| Where | App. B5 (W → ∞), B4 (G(s) → ∞ as s → 0), C3, D4 | Thm 1(a): Lemma 2, a count up to boost T/t₀. Thm 1(b): ∫dᵈk/E. Thm 2: endless separate patches. Thm 3: ∫d³k/P⁰ |
| What's asked of it | Gain per step **above 1**. A large enough finite volume will do | A total **rate that's finite**. It isn't, so the volume has to be infinite |
| Quantity at fixed time | Always finite | Infinite at once (Thms 2, 3), or growing as Tᵈ (Thm 1a) |
| What else is needed | Independent intervals; the renewal product; proof that jumps can't cancel stops | Positivity; not entangling, or a record with independent noise; shifts; a causal pull |
| Second use of boosts | Pushes neighbouring steps apart so that jumps vanish (B2, B3). That uses the *range* of boosts, not their volume | None |

The common step is this. Let K ≥ 0 be unchanged by boosts. Then its total R is 0 or ∞. **KNOWN** ("nothing or infinitely much"; Gravity 23 cites Pearle, Myrvold and Piccione for it).

Gravity 13 feeds the quantity back (M = g² + ρg²*M) and asks if R > 1. Gravity 23 reads R off as the answer and asks if R < ∞. From one R you can't get the other's conclusion, as section 2 shows.

**Does a Laplace or Fourier transform turn one into the other? No.** By Parseval, ∫g²e^(-2st) d^Dx = ∫|ĝ(ω+is, k)|² d^Dp/(2π)^D. For the exact D = 2 field this is close to (1/4s)∫(dk/2π)/E² at small s, which is 1/(8ms). (PROVED: it's the small-s limit of the transform in Gravity 13's Appendix A, with s doubled.) *The sum over momenta converges.* The divergence is 1/s, which means time: an undamped wave goes on being shaken for ever. Gravity 23's sum for the same field is ∫dk/E, which diverges at large k, at fixed time. So Gravity 13's infinity in this example is late-time, and Gravity 23's is short-distance.

In D = 4 with a massless average there are two factors, 1/s from time and 1/s from boosts (CONJECTURE, a scaling argument). There boosts set *how fast* it grows: √ε. With a largest momentum we'd expect ε.

## 2. The bridge

### Growth without boosts

**PROVED.** Take an oscillator, with no space at all. Between Poisson times of rate ρ it moves freely. At each it gets the kick v → v − (m²/ρ)x. The average is exactly an oscillator of frequency m. The mean square grows at the rate s that solves

    s(s² + 4m²) = 2m⁴/ρ,

which has a positive root at every ρ. This is Gravity 13's inserted mass in 0+1 dimensions. *Proof:* second moments obey a' = 2b, b' = c − m²a, c' = −2m²b + (m⁴/ρ)a. A matrix built from the kicks and a Monte Carlo agree with the root (NUMERICAL). This kind of result is KNOWN. Gravity 13 already cites Dalang and Mueller for growth with no threshold and noise that picks a frame.

**PROVED, general form.** With uniform noise of strength κ, F(t) = F₀ + κ∫₀ᵗ A(t−u)F(u)du, where A(u) = ∫g(u,x)²dx. If A grows no faster than an exponential and ∫A = ∞, F grows exponentially at every κ > 0 (one-dimensional renewal: κ∫A e^(-su)du = 1 has a positive root). *So the real condition is that the average wave keeps ringing.* Relativity is one way to get ∫A = ∞. It's needed only for rules whose average fades.

### Glow without growth

**PROVED.** □φ = ξ with relativistic white noise ξ gives each mode n = DT/2E, so an infinite total. The response to a source is still exactly the free one. Gravity 23's own check of its assumptions, a record that drives matter linearly, is of this kind.

**PROVED.** In Gravity 13's classical rule, φ = 0 with no source stays φ = 0 on every sprinkling. Random points amplify. They don't light up an empty classical field.

### One quantum model with both

Let H = ½λξφ² in 1+1 dimensions, with white noise ξ. It's the white-noise limit of a mass inserted at sprinkled points, with κ = m⁴/ρ. Each run is unitary, so the average is an open system. Keep only modes |k| < Λ in one frame. Then, PROVED:

- **Glow at first order**: κF₀² per unit length and time, F₀ = arcsinh(Λ/m)/2π.
- **Growth**: κ∫_{|k|<Λ}(dk/2π) 2/(s(s²+4E²)) = 1.

| Λ/m (m = κ = 1) | Growth rate | Glow |
| --- | --- | --- |
| 0.1 | 0.0159 | 0.0003 |
| 1 | 0.1246 | 0.020 |
| 10 | 0.2325 | 0.23 |
| 100 | 0.2465 | 0.71 |
| 10⁶ | 0.2481 | 5.3 |
| ∞ | 0.2481 = Gravity 13's σ | ∞ |

(NUMERICAL. Up to Λ = 100, the growth agrees with the largest eigenvalue of the covariance equations.) **A largest boost cures the glow and not the growth. With no largest boost the glow is infinite and the growth is finite.** They can't be one effect.

So a quantised field with this noise does glow, at an infinite rate. That's the KNOWN case of relativistic noise without memory. But **Gravity 23's bound says nothing here**. The noise comes from outside, there's no pull between species, and the bound reads n ≥ 0. Nor could it: at a fixed average mass, κ = m⁴/ρ is as small as you like. The average doesn't set this noise.

**Does Gravity 23's record give multiplicative growth?** *Yes if* its noise multiplies a boson field, as metric noise does, and nothing damps it: added quanta stimulate more. The same noise with a source that isn't affected gives none. This is stimulated emission, KNOWN from reheating with noise (Zanchin and others, cited in Gravity 13). It isn't part of any proof in Gravity 23.

### On an actual sprinkling

Give the points operators with [φ_x, φ_y] = iΔ_xy, Δ built from the retarded response, and any state W.

**PROVED.** W is positive, so Δ_xy² ≤ 4W_xx W_yy. Let S_A = Σ_{x∈A} W_xx for a box A, and let B be A moved on by proper time τ. Gravity 13's Theorem 2 then gives

    E[S_A S_B] ≥ ¼ E ΣΣ G(x,y)² ≥ C e^{στ}.

So an inserted mass forces *quantum* fluctuations to grow, with no source. By Cauchy–Schwarz, no state whose statistics are the same at all times has finite E[S_A²].

*Check* (Sorkin–Johnston state in a diamond of height T, D = 2, m = ρ = 1, NUMERICAL):

| T | Inserted: mean W in the middle | Inserted: largest W | In the kernel: mean | In the kernel: largest |
| --- | --- | --- | --- | --- |
| 8 | 0.44 | 0.71 | 0.44 | 0.57 |
| 24 | 0.80 | 3.1 | 0.71 | 0.91 |
| 40 | 1.21 | 18 | 0.86 | 1.13 |
| 60 | 2.05 | 180 | 1.00 | 1.29 |

(Medians of 60, 24, 10 and 4 runs. "Largest" can sit near the edges.)

**A warning that weakens the last sentence of the proof.** Even the quiet field doesn't settle. Its W creeps up, 0.60 to 1.02 from T = 16 to 64. So does a field with the exact continuum average on the same points, by 0.10 per doubling, close to the (ln 2)/2π = 0.11 of an ordinary vacuum cut off at a momentum that grows with T. We read that as the usual infinite W(x,x): points without a frame can't cut off momentum (CONJECTURE). So "no steady state with finite W" may hold for good fields too, for a dull reason. The content is *exponential against logarithmic*.

## 3. The ways out, one by one

**PROVED, and enough to kill the match.** Gravity 13's Theorem 1 gives two fields with the same average, one noisy and one quiet. Gravity 23's bounds (Lemmas 3, 4) depend on averages alone: the pull and drag. Use either field's response as the pull and the least noise is identical. So choosing the quiet kernel can't be a way out of Gravity 23. The headlines nearly oppose each other: "The average doesn't tell you", against "The average and the noise can't be separated like that". They don't conflict, as one is noise in the response and the other is noise added to it.

| Way out | In the other setting | Same trick? |
| --- | --- | --- |
| G13: mass in the kernel | Same average, same glow | No |
| G13: entire functions of the link matrix | Same. What matters in G23 is the average's phase at timelike momenta | No |
| G13: bounded kernels, not iterated | Same. "Bounded" limits a weight in position, not a rate in momentum | No |
| G23: entangling | No meaning for one classical field. Quantising the inserted mass, which allows ordinary quantum forces, doesn't stop the growth | No |
| G23: nonlinear in the *state* | G13 is linear in the *field*. A field that saturates might stop growing, for other reasons | Same word only |
| G23: preferred frame in the pull | Cuts the volume. Enough to stop the glow, *not* the growth if the average wave rings on (table above). With a fading average it can restore a threshold | Partly: the only real overlap |
| G23: rare joint kicks, paid for in heat | G13's rare samples also carry mean squares, but there they're the problem | Coincidence |
| G23: slow-sound medium | Breaks boosts, as in the frame row. Its other feature, no drag below c_s, has no partner | Partly |

One overlap in eight, and it's "give up relativity".

## 4. Is there more than one line?

For boosts, no. I'd close D121 with that outcome: its own kill tests 2 and 3 are both met.

**Worth adding:**

- **Gravity 13**, after "In a theory with a largest boost, or in a small enough region, the argument fails": *"The growth needn't. If the averaged wave rings on undamped, noise with a preferred frame makes the mean square grow too, as for an oscillator kicked at random times. Boosts make the result general, and in the massless case we expect them to set the rate."* As it stands, a reader could think that a largest boost is a cure.
- **Gravity 23**: at most a cross-reference. If a line is wanted: *"A finite glow at first order isn't a steady one. For undamped bosons, quanta already made stimulate more, so at late enough times the number grows exponentially."* That needs checking against its drag terms first.

## 5. The sharpest version I couldn't break

**Response is paid for in fluctuation.** Gravity 23's Lemma 1 is |r|² ≤ n_h(1 + n_g), and needs "can't entangle" to put the *vacuum* on the right. On a sprinkling, Δ² ≤ 4W_xx W_yy needs only uncertainty. A response that holds at every boost needs noise at every boost. A response that grows in time needs noise that grows in time. Both are KNOWN inequalities (Heisenberg, Kubo). The step from Gravity 13's growth to the quantum state is the only part that neither paper has.

**Prediction.** In the Sorkin–Johnston state on a sprinkling, a mass added by repeated insertion gives vacuum fluctuations whose products over a time τ grow at least as fast as the classical mean square, at rate σ ≈ m³/4ρ in D = 2. With the mass in the kernel they rise about logarithmically. A run where the inserted mass stays logarithmic well past τ = 1/σ would refute it. *This was partly tested here by the agent that made it, so it doesn't count as a blind prediction.*

Two quick web searches on 27 December 2026 found no earlier example. That's far short of a full search. If anyone takes this up, it should be a new, narrow direction about quantum fields on causal sets. The people who'd use it are those who simulate massive fields that way.

## Limits

One agent did all of this. The theorem about averages, the oscillator and the inequality are short enough to check by hand. The D = 4 scaling is a sketch. I didn't read `explorations/one-cause/blind/`.

Scripts and output: `scripts/growth_without_boosts.py`, `scripts/sj.py`, `scripts/sj_quiet.py` and the `.txt` files beside them.
