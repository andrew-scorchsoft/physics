# If gravity can't entangle, must empty space glow?

**27 December 2026. AI work. Refereed, with repairs that nobody else has read. No specialist has checked it. It doesn't meet the project's bar.**

## The short answer

**Yes, at lowest order, if relativity holds in two places that are easy to miss.** Many groups want to test whether gravity can entangle two objects, a quantum link that no classical messenger should make. Suppose it can't. Then gravity must also shake matter at random. We show that if gravity's *average* effects obey relativity exactly, that shaking makes particles from empty space, equally at every speed. There's no top speed, so the total is infinite.

The two places are:

- **Drag, not just pull.** If gravity's friction picks out a rest frame, the glow can be finite at lowest order, even with a perfectly relativistic pull. Whether a sound theory can do this is open.
- **Causality at tiny distances.** Suppose gravity acts only on particles that already exist, and never makes pairs. Then empty space stays dark. The price is an effect that leaks outside the light cone, by about 4 x 10⁻¹³ m for electrons.

## What we claim

| Claim | Status |
| --- | --- |
| **The rule.** If species 1 pushes species 2 with strength F, and gravity can't entangle them, then \|F\| <= sqrt(G_2)(sqrt(A_1) + sqrt(G_1)). G is the rate of random kicks that add energy, A of those that remove it | PROVED at lowest order. **KNOWN in substance** |
| **The theorem.** If the pull is causal, relativistic and not zero, and the drag is relativistic too, no such theory has a finite rate of making matter from the vacuum | PROVED at lowest order. Refereed, repairs unread |
| Gravity on existing particles only: dark, can't entangle, not quite causal | PROVED at lowest order. Whether it stays relativistic beyond that is open |
| Drag with a rest frame, relativistic pull: finite glow | PROVED at lowest order. The totals are NUMERICAL |
| The theorem still holds if one kick can act on both species at once | **Open** |

**What we assume.** Flat space. Gravity is weak and linear in the quantum state. Averages don't change under shifts in space and time. Each random kick acts on one species at a time, through local operators. "Can't entangle" means that no unentangled pure state becomes entangled at lowest order. **It must hold for excited matter,** such as two colliding photons beside an empty electron field. Tested on the vacuum alone, it says nothing.

**We don't assume a classical record,** or that the noise is independent of anything. That was the weak spot of [the glow result](../glow/README.md). Neither result contains the other: some classical models *can* entangle.

## What an experiment would and wouldn't tell us

- **Seeing gravity entangle** would mean that this result doesn't apply to nature.
- **Seeing none** wouldn't show that gravity can't entangle, or that space must glow. Lab tests use slow, weak kicks on matter that's already there. The theorem needs its assumptions to hold at energies high enough to make particles.
- **What it does say** is what a theory must give up. If you build gravity that never entangles, you need at least one of these:
  - a glow without limit
  - a rest frame in the average pull or drag
  - a breach of causality, or kicks that aren't local
  - kicks that act on both species at once. These exist for slow matter. Nobody has a relativistic version, as far as we found
  - a law that isn't linear in the quantum state, or that subtracts the vacuum by hand.
- **Drag matters.** Most noise bounds leave it out.

## What isn't ours

- Noise as the price of not entangling: Kafri and Taylor.
- The rule's main half, for two qubits: Benatti, Gebbia and Pisoni ([2305.05008](https://arxiv.org/abs/2305.05008)). For oscillators: Angeli and Carlesso ([2501.16253](https://arxiv.org/abs/2501.16253)), and Mari, Zippilli and Vitali ([2504.05998](https://arxiv.org/abs/2504.05998)).
- The exact inequality in [section 6](PROOF.md#6-an-exact-inequality-with-no-small-coupling): Størmer, and Rahaman, Jaques and Paulsen.
- The boost argument, and leaving the vacuum alone at the cost of a small leak: Pearle, Poulin and Diósi, among others.

**What's left for us:** together, these rule out a dark vacuum, or a finite glow, under the assumptions above. [Our final search](SEARCH-FINAL.md) found no earlier example of that. A 2022 community paper ([2203.11846](https://arxiv.org/abs/2203.11846)) asks for no-go theorems of this kind. This is a partial answer, for flat space and weak fields.

**Who could use it?** The few groups who build gravity that can't entangle. They'd have to say which way out they take, and write down their drag.

## What it leaves open

- Can one kick on both species at once, as in models built on flashes, keep a relativistic glow finite? This is the biggest gap.
- Is there a causal, stable theory whose drag has a rest frame and whose pull doesn't?
- Can gravity on existing particles only stay relativistic beyond lowest order?
- Light alone has no floor here. What's the least total, shared over the known particles?

**What would change our mind:** a causal theory in this setting with relativistic pull and drag, and a finite glow. Or a hole in the [repairs](PROOF.md#8-what-changed-after-the-referee).

## Files

[Proof](PROOF.md) · [Dead ends](DEAD-ENDS.md) · [Referee](REFEREE.md) · [Blind solver](blind/REPORT.md) · [Final search](SEARCH-FINAL.md) · [First search](SEARCH.md) · `scripts/` (under two minutes)
