# Report: the case against a blurry network

26 December 2026. No fresh referee or specialist has checked this. **Nothing here meets the bar for a breakthrough.** Proofs are in [PROOF.md](PROOF.md), numbers in `checks.py`.

**Short answer.** We can't rule a blurry network out. Exactly finite regions are ruled out, which was already known in substance. Nearly symmetric finite regions aren't ruled out, and in one sense they're surprisingly cheap. But blur has a price. A question comparing two views of one link only says something if observers sometimes contradict each other.

| Claim | Status |
| --- | --- |
| Exact symmetry: if some region has finitely many states, everything strictly inside it is trivial (fixed, and commutes with everything) | KNOWN in substance (Wightman's inequality, arXiv:1809.05151). PROVED here with fewer assumptions |
| It needs no boosts. Small translations and "distant things commute" are enough | PROVED |
| A finite number of qubits in every region *in each branch*, with exact symmetry | Possible, PROVED: qubits on randomly scattered events. No links or dynamics |
| In an invariant state, exclusive blurred comparisons are exact coin tosses, unrelated to anything measurable | PROVED |
| Sharp comparisons make some pair of observers contradict each other: chance at least 1/32 for three, near 1/8 for many fast ones | PROVED |
| Nearly symmetric for every state, with finitely many states: only the trivial action | PROVED, from Kazhdan's theorem. Probably KNOWN |
| Nearly symmetric in the vacuum needs links, or qubits, growing like exp(2h) | FALSE |
| It needs about exp(2h) *states*, or h/e^2 if that's fewer, when observers' copies differ enough | PROVED, up to factors like h^2 and logs |
| Shared large-scale quantities can only be scalars and invariant tensors | KNOWN in kind, short proof given |
| Directions of long chains can become shared, with finitely many chains per event | FALSE at every length |

**Rung 3, exact.** Shrink a region slightly. If the number of states is finite, the algebra must stop shrinking somewhere. There it's unchanged by small shifts, so by all shifts, so it equals its own distant copy and commutes with everything. Positive energy, a vacuum, continuity and additivity aren't needed. Examples show the rest is. The real escape is that the events in a region aren't definite. Then the infinity sits in *where* things are.

**Rung 3, nearly.** Everything depends on "nearly symmetric in which states?"
- *In all states:* impossible beyond a trivial action, and D must grow without limit as h does.
- *In the vacuum:* a model with about exp(2h) ln²(1/e)/16 states works. That's roughly 2.9h qubits, against exp(2h) shared links. At fixed accuracy, about h/e^2 states do. These models have no translations, locality or dynamics.

**Rung 2 against rung 1.** A flat vacuum has nothing for the classical no-go to forbid: distances are scalars. But the no-go returns for chains. Either the average number per event diverges with scale, or their directions stay blurred for ever.

**What this means for a builder**
1. Don't look for exclusive, blurred link comparisons that say something. They can't.
2. If the comparisons are sharp, expect contradictions between observers at the rates above.
3. Bounded valence means sharp distances must come from something other than chain directions.
4. Kinematics isn't the obstacle. Interactions (rung 4) are where a no-go could still live.

Field theory and lattices, tried as counterexamples, break none of these.

**Weak points**
- "Geometry forbids two yeses" is an assumption about what makes it one link. Without it, only the contradiction result applies.
- For symmetry up to h in all states, we have no formula for how D grows.
- We compared vacuum averages of one family of boosted copies, not every observable.
- We read only abstracts for Shtern and Furstenberg.

**Search, 26 December 2026.** Web and arXiv: finite local algebras, Wightman's inequality, approximate Lorentz invariance, near-representations, invariant measures, Specker's parable, overlapping qubits. We found no earlier example of the coin-toss result, the contradiction rates or the exp(2h) bound. One may exist.

**What would change this.** A lower bound on D that uses locality and translations as well as boosts.
