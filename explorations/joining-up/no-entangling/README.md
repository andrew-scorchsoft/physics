# If gravity can't entangle, must empty space glow?

**27 December 2026. AI work. The proof is written but nobody has refereed it, and no specialist has checked it. It doesn't meet the project's bar.**

## The short answer

**Yes, but only if relativity holds in two places that people might not think to check.** Many groups want to test whether gravity can entangle two objects, which is a quantum link that no classical messenger should make. Suppose it can't. Then gravity must also shake matter at random. We show that if gravity's *average* effects obey relativity exactly, that shaking makes particles from empty space, equally at every speed. There's no top speed, so the total is infinite.

The two places are:

- **Drag, not just pull.** Shaking can be made small by adding friction. If the friction picks out a rest frame, the glow can be finite, even though the pull is perfectly relativistic.
- **Causality at tiny distances.** Suppose gravity acts only on particles that already exist, and never makes pairs. Then empty space stays dark. The price is an effect that leaks outside the light cone, by about 4 x 10⁻¹³ m for electrons.

## What we claim

| Claim | Status |
| --- | --- |
| **The rule.** If species 1 pushes species 2 with strength F, and gravity can't entangle them, then \|F\| <= sqrt(G_2)(sqrt(A_1) + sqrt(G_1)). G is the rate of random kicks that add energy, A of those that remove it | PROVED at lowest order. **The method and the simple cases are KNOWN** |
| **The theorem.** If the pull is causal, relativistic and not zero, and so is the drag, the vacuum makes matter at an infinite rate at order G | PROVED at lowest order, **not refereed** |
| Gravity that acts only on existing particles: relativistic, can't entangle, dark, not quite causal | PROVED at lowest order |
| Drag with a rest frame, relativistic pull: finite glow | PROVED at lowest order. The total is NUMERICAL |
| The theorem holds if one kick can act on both species at once | Open |

**What we assume.** Flat space. Gravity is weak and linear in the quantum state. Averages don't change under shifts in space and time. Each random kick acts on one species at a time, through local operators. "Can't entangle" means that no unentangled pure state becomes entangled at first order (we use the partial transpose test, and no helper systems). **It must hold for excited matter,** such as two colliding photons beside an empty electron field. Tested on the vacuum alone, it says nothing.

**We don't assume a classical record,** or that the noise is independent of anything. That was the weak spot of [the glow result](../glow/README.md). This version covers the two examples that got past it, and leaves no exception for pure friction. Neither result contains the other: some classical models *can* entangle.

## What an experiment would and wouldn't tell us

- **Seeing entanglement** would mean that this result doesn't apply to nature.
- **Seeing none** wouldn't show that gravity can't entangle. And it couldn't show that space must glow. Lab tests use slow, weak kicks on matter that's already there. The theorem needs "can't entangle", relativity and causality to hold at energies high enough to make particles.
- **What it does say** is what a theory must give up. If you build gravity that never entangles, choose one: a rest frame in the average law, a breach of causality, or a glow without limit.
- **Drag matters.** Most noise bounds leave it out.

## What isn't ours

Noise as the price of not entangling (Kafri and Taylor), the test we use (Benatti, Floreanini and Piani), its matrix for oscillators (Angeli and Carlesso, [2501.16253](https://arxiv.org/abs/2501.16253)), and the thresholds for two oscillators, equal and unequal (Mari, Zippilli and Vitali, [2504.05998](https://arxiv.org/abs/2504.05998)). [Our search](SEARCH.md) found no earlier example of the step to relativity and the vacuum. It was done before the final wording, so it needs repeating. A 2022 community paper ([2203.11846](https://arxiv.org/abs/2203.11846)) asks for a no-go theorem of this kind. Ours would be a partial answer, for flat space and weak fields.

## What it leaves open

- Can one kick on both species at once, as in models built on flashes, keep the glow finite?
- How much drag with a rest frame do pulsars and particle beams allow? That would close or keep the main way out.
- Can the "existing particles only" theory be made exactly causal? We think not, by the theorem.
- Light alone has no floor here. What's the least total energy, shared over the known particles?

**What would change our mind:** a causal theory in this setting with relativistic pull and drag, one species per kick, and finite glow. Or a hole in [section 3](PROOF.md#3-from-one-kick-to-a-field) of the proof.

## Files

[Proof](PROOF.md) · [Dead ends](DEAD-ENDS.md) · [Search](SEARCH.md) · `scripts/` (under a minute, output in `outputs.txt`)
