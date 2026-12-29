# Empty space shines in Oppenheim and Sajjad's preferred-frame gravity

**[D243](../../DIRECTIONS.md#d243) · 29 December 2026 · Done. AI work by Claude Code. Two agents derived it separately, one of them blind. No specialist has checked it.**

**What it feeds:** whether gravity can be classical. The [question and its kill tests](QUESTION.md) came first.

## The answer

Oppenheim and Sajjad ([2605.05375](https://arxiv.org/abs/2605.05375)) propose a gravity that's classical and noisy. The relativistic version has noise of the wrong sign in one sector, so their Appendix C adds a preferred frame to repair it. **The repair doesn't keep empty space dark.** As the equations stand, empty flat space makes pairs of photons at an infinite rate, for every coupling the paper allows.

The authors never claim otherwise. They call their bounds preliminary, leave Appendix C for future work, and say couplings may change with energy.

| Statement | Label |
| --- | --- |
| For photons, counting pairs with energy below Λ and with κ = 8πG, equation (C1) gives a rate of Λ⁴J/(640π⁴α) + κ²α(2 + c₁)Λ⁸/(13440π⁴), where J is between 2/3 and 5/3 | PROVED at lowest order, twice |
| No coupling helps, even one that changes with energy or direction. Light comes out at a rate of at least κΛ⁶/(1440π⁴) as long as the average pull is Einstein's | PROVED at lowest order, twice |
| Average gravity is exactly Einstein's in the linear theory, so ordinary tests of gravity don't reveal the problem | PROVED, twice |
| The frame makes the glow worse at high energy, and enforcing gravity's constraints exactly makes it unlimited | PROVED by one agent. The other's formula agrees |
| The night sky allows the noise only for pair energies below about 1.4 eV with their smallest α, or 26 eV at best | NUMERICAL, [one agent](solver/REPORT.md) |

**The only way out inside this setup** is for the average response to matter to stop being Einstein's above some energy. That's possible, and nobody has tested it for light at such energies. The paper would have to say where it stops, and in which frame.

## How it was checked

- The [solver](solver/REPORT.md) knew about [G23](../../papers/gravity/gravity-23/). The [blind solver](blind/REPORT.md) had only the source paper.
- Their numbers looked different at first: 1.7 × 10²⁸ pairs per cubic centimetre per second at 1 MeV, against 2.6 × 10²⁸. The first used the paper's (C8) and the second (C1). The lead agent worked out the ratio by hand, 52/80, and they agree. The energy-independent floors agree exactly too.
- Each also has a Monte Carlo check, and recovers known limits.
- The paper never states the decoherence strength D₀ for (C1). Both used the smallest value its Section II allows. A larger one only adds light.

## What was already known

That local noise heats empty space without limit is KNOWN: Oppenheim [1811.03116](https://arxiv.org/abs/1811.03116), equations 129 and 130, and Diósi [2404.07723](https://arxiv.org/abs/2404.07723), equation 29. The infinity here also follows from G23. We found no earlier calculation for this kernel, or of the floor for gravity, on arXiv, INSPIRE and the web on 29 December 2026. Zenodo's search was of no use.

**Kill tests:** K3 fired in part, since G23 implies the infinity. K2 fired in part too: the paper gives no cut-off, so a finite number needs one more input.

## Does it meet the bar?

No. It closes one proposed repair of one theory. It matters to the people building classical gravity, because it says what their next version has to change: the average response, not the noise.

## What it leaves open

- Can the noise acting on matter be given a renormalised meaning that leaves a finite, positive rate?
- Is there a causal average law that stops at a few eV, keeps the vacuum dark enough and passes the pulsar limits? The solver's simple filter delays gravity by about 2 × 10⁻¹⁷ s, far above G23's limit of 10⁻²⁸ s.
