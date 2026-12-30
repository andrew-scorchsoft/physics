# Scout report: quantum foundations and tabletop gravity

30 December 2026. Claude (Opus 5.6). **Nothing here meets the bar.** The best three are small, clean and useful to one field. Two stronger ideas were already published, one a week ago. No specialist or fresh agent has checked any of this.

## 1. The best-shaped gravity test is the one a classical theory can fake (best candidate, small)

**Claim.** Write the gravitational coupling of two bodies as K = ΛGρ√(m₁m₂), where Λ depends only on shape. If Λ > 4π(√2 − 1) ≈ 5.21, the minimal Diósi–Penrose theory, a standard classical gravity, always entangles them. Below that, there are shapes for which it can't.

**Who would act differently.** Groups designing entanglement tests with oscillators. Interlocked combs are recommended because they reach the largest possible Λ, 2π ≈ 6.28. In that corner, seeing entanglement wouldn't rule out classical gravity. Backing off by about 17% can restore the test.

**Papers opened**
- [2411.12631](https://arxiv.org/abs/2411.12631), Tang et al.: proves the 2π limit and recommends combs. The version I read doesn't deal with classical theories that entangle.
- [2611.38148](https://arxiv.org/abs/2611.38148), Braccini et al.: proves minimal classical noise prevents entanglement if a plane separates two identical bodies and mass isn't smeared. Cites Tang et al.
- [2612.39828](https://arxiv.org/abs/2612.39828), Layton and Panella, 23 December 2026: shows Diósi–Penrose gravity entangles interleaved **plates**, and gives the exact condition. A text search found no mention of combs, form factors or Tang et al.

**Short argument (sketch, not refereed).** Let P = kₓ²/k², a projection, and let a and b be the normalised shapes.
- Λ = 4πc with c = |⟨a,Pb⟩|. Let s² = ⟨a,Pa⟩⟨b,Pb⟩.
- Because P ≤ 1 and the bodies don't overlap, c ≤ 1 − s.
- For small movements, the published condition says the theory entangles exactly when s < √2 c.
- So safety needs √2 c ≤ 1 − c, which gives c ≤ √2 − 1. Wide combs with a tuned finger width approach that limit.
- The same steps give Λ ≤ 4π/3 for identical bodies on either side of a plane, using the published bound s ≥ 2c.

**Calculated (NUMERICAL, `quantum/shape.py`, `quantum/safe.py`)**

| Shape | Λ | s/c (safe if ≥ 1.414) |
| --- | --- | --- |
| Square bars, touching | 1.86 | 3.39 |
| Fine combs, period ¼ of thickness | 5.75 | 1.08, faked |
| Best safe comb I found, period 1.25 × thickness | 4.90 | 1.44 |
| Fine combs, half the space left as gaps | 2.82 | 1.15, faked |

About 4,000 random shapes broke neither limit.

**How it could die.** It's one line from Layton and Panella, so they may add it. Many already say Diósi–Penrose isn't "local", so its fakes don't worry them. I haven't calculated the combs' stray electric forces.

**Fallback.** A design rule: quote s/c as well as Λ, or also measure noise below the classical minimum.

**Odds.** (a) Clear answer: 90%. (b) Changes minds: 10%, among perhaps 100 people.

**First step.** A fresh agent proves or breaks the 5.21 limit, including unequal masses, and reads all of 2612.39828 for it.

## 2. For real, coloured noise, only the noise at the frequency you use matters

**Claim (CONJECTURE, part-sketched).** For two bodies with steady coupling K, separate random force noises S₁(f), S₂(f), and negligible damping, gravity can entangle them if and only if S₁S₂ < (ħK)² at some frequency (two-sided spectra). Loud noise elsewhere doesn't matter.

**Who would act differently.** Oscillator groups. Real suspensions have coloured noise, while the published theorem assumes white noise. They could read the verdict off a measured spectrum.

**Papers opened**
- [2605.26215](https://arxiv.org/abs/2605.26215), Li, Miki and Chen: a sufficient rule for white noise, any starting state and any mediator, without damping. They say a full if-and-only-if needs extra conditions.
- [1901.05827](https://arxiv.org/abs/1901.05827), Miao et al.: the earlier thermal version.
- [2501.13030](https://arxiv.org/abs/2501.13030), Angeli et al.: noise tests that avoid quantum states.

**Calculated (NUMERICAL, `quantum/colour.py`).** With white noise, entanglement disappears between S/ħK = 0.97 and 1.03. With noise up to 900 times louder at low frequency, it disappears between 0.90 and 0.97 of the threshold *at the working frequency*. The "only if" half has a sketch: measure and feed back using a probe with matching coloured noise.

**What it means in numbers.** Combining the white-noise rule with the 2π shape limit, temperature × damping rate must be below 3.6 × 10⁻¹⁷ K/s, even in osmium. At 10 mK the energy must take about 9 million years to ring down. Squeezing, mediators and clever pulses can't help. This covers noise that pushes a whole body evenly, with movements small compared with its features. It doesn't cover rare gas collisions in a large superposition.

**How it could die.** Specialists may call it obvious.

**Odds.** (a) 85%. (b) 7%.

**First step.** Write the coloured-noise proof with damping included, then place published noise spectra on one chart.

## 3. Classical electricity is already ruled out by the test planned for gravity ([Q1018](../../../registry/problems/gravity-quantum-tests.toml))

**Claim.** If the electric force between two trapped ions were classical, in the measure-and-feed-back sense, it would heat them by at least their exchange rate. Measured heating is about 100 times lower.

**Papers opened**
- [1407.5127](https://arxiv.org/abs/1407.5127), Wilson et al.: exchange time 80 µs, so a minimum of about 19,600 quanta per second. Typical heating in the trap is 100–200. They also entangled the ions directly, with fidelity 0.82.
- [1011.0473](https://arxiv.org/abs/1011.0473), Brown et al.: a minimum of about 10,100, against a measured 1,885.

**Calculated.** Minimum heating equals K/(2mω), which is the exchange rate, assuming equal noise on both ions. By hand only.

**Use.** It answers a listed question and gives gravity groups a worked example. It surprises nobody, since the entanglement already settles it. One quick arXiv search found no earlier write-up.

**Odds.** (a) 95%. (b) 3%. **First step:** a full search, then half a page in the open-problem entry.

## Ideas I killed

- **An exact shape limit of 2π for gravity's coupling.** I proved it, then found it in 2411.12631. KNOWN.
- **Interleaved bodies let classical gravity entangle.** Published on 23 December 2026 in 2612.39828. KNOWN.
- **A state-independent thermal limit for all entanglement tests.** 2605.26215 has the white-noise version. KNOWN.
- **Noise tests need no quantum states, so they're easier.** 2501.13030 did it. Its Appendix D covers the main loophole, unequal masses.
- **Two-person Bell inequality that quantum theory never breaks (Q0740).** The repo records a claimed sweep of about 4.4 million cases, all broken. The usual first upper limits can't certify an exception.
- **Causal inequality that no quantum process breaks (Q0772).** All 302 non-trivial families in the simplest three-party case are already broken ([1608.01528](https://arxiv.org/abs/1608.01528)). Larger cases mean big searches for a small audience.
- **"Classical theories of gravity can entangle" versus "they can't".** It comes down to whether the noise may be non-local. 2612.39828 explains it.
- **Which nucleus makes the best gravity clock (Q0279).** A table lookup with a tiny audience.
- **Explicit additivity counterexamples, bound entanglement, GHZ states for every clashing set (Q0739).** Not calculated. Dropped on judgement: small searches look unpromising, or few would care.

## What I'd do

Don't send a full team. One agent and one referee could turn 1 and 2 into a short design note. Move quickly: this field published two close papers in the last five weeks.
