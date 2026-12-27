# Earlier work

Searched on 26 December 2026 by an agent that didn't write the idea. Every source below was opened, except Snyder 1947 (abstract only). No specialist has checked this.

| Rung | Verdict |
| --- | --- |
| 1. Finite, whole-number, symmetric | **PARTLY KNOWN.** The escape is known. Our exact 1/2 wasn't found |
| 2. Sharp at large scales | **PARTLY KNOWN.** Conjectured, or shown in toy models |
| 3. Finite states per region | **KNOWN** impossible exactly, in fixed flat spacetime. "Nearly" isn't settled |
| 4. Interactions stay symmetric | **PARTLY KNOWN.** Symmetric models exist, but none also has finite states |
| 5. Gravity | Not searched |

## Rung 1

- **[Snyder, 1947](https://inspirehep.net/literature/4034)**, abstract: "an example of a Lorentz invariant discrete space-time".
- **[Rovelli and Speziale](https://arxiv.org/abs/gr-qc/0205108)**, introduction. Boosted observers' area operators don't commute. They give no symmetric state with a finite average.
- **[Livine and Oriti](https://arxiv.org/abs/gr-qc/0405085)**, equations 8 to 10. In a whole-number toy model, a boost turns a sharp length into a superposition. The mean grows, so it isn't invariant.
- **[Varadarajan, January 2026](https://arxiv.org/abs/2601.01198)**, sections 5 and 6. In a 1+1 model, lattices at every boost share one huge (non-separable) state space, and boosts act exactly. An invariant state inside one lattice sector "seems impossible".
- **[Doplicher, Fredenhagen and Roberts](https://arxiv.org/abs/hep-th/0303037)**, section 5. Their quantum spacetime is covariant, but there's "no obvious Lorentz invariant choice" of state because the group "is not amenable". That's our no-go's root cause, published in 1995.

We found nobody using yes/no questions between observers, Specker's principle or the bound E_i + E_j <= 1 on boosts.

## Rung 2

- Livine and Oriti, section III, conjecture a covariant blur growing as the square root of length, so relative blur shrinks. They call it "only a conjecture".
- Doplicher and co-authors recover flat spacetime at large scales, plus an extra unobserved space.
- **[Caravelli and Markopoulou](https://arxiv.org/abs/1201.3206)** superpose graphs. Waves look relativistic only if long links are suppressed.

## Rung 3

**Exact version: already ruled out.**
- **Wightman's inequality**, as stated in [Lledó and Martínez](https://arxiv.org/abs/1809.05151), theorem 4.5: a larger region always has strictly more observables, so each region has infinitely many. It needs nested regions, symmetry, weak additivity and a non-commuting whole.
- **[Casini, 2002](https://arxiv.org/abs/hep-th/0211253)**, section III. If states per region are finite, add up over separate regions and respect cause and effect, the count comes from a conserved current. That "breaks the Lorentz symmetry". Section IV drops adding up and gets an area law instead.
- **[Bao, Carroll and Singh](https://arxiv.org/abs/1704.00066)** accept the clash and ask whether approximate symmetry could do.
- **[Headrick's lectures](https://arxiv.org/abs/1907.08126)**, section 4.5: no regulator is known that's finite, Lorentz symmetric and quantum mechanical. The only one may be gravity.

**A shorter version (ours, unchecked).** Boosts aren't even needed. The number of independent observables is a whole number that never falls as a region grows, so it's constant over some small range of sizes. Shift the smaller region slightly and it stays inside the larger one, so its observables are unchanged. Repeat, and every shifted region shares them. Distant regions commute, so everything commutes. Probably just Wightman's proof.

**Ways out already claimed**
- **[Raasakka, 2017](https://arxiv.org/abs/1705.06711)** and [2019](https://arxiv.org/abs/1908.09293): finite regions, with boosts linking different regions. He gives no model.
- **[Banks, 2023](https://arxiv.org/abs/2306.07038)**: one finite space per observer's path, and boosts move between them. Lorentz symmetry is argued for only in the infinite limit.
- **[Fewster and others](https://arxiv.org/abs/2403.11973)**: measuring relative to a quantum observer can give finite entropy.

**"Nearly" is too loose.** [Jordan, Lee and Preskill](https://arxiv.org/abs/1111.3633) approximate an interacting relativistic theory with finitely many qubits per lattice site. So a blanket proof that finite states can't work even nearly would fail. The issue is tuning, which their single kind of particle mostly hides.

## Rung 4

- **[Collins and others](https://arxiv.org/abs/gr-qc/0403053)** already name random causal sets and Rovelli and Speziale as possible ways round a preferred frame.
- **[Polchinski](https://arxiv.org/abs/1106.6346)** says supersymmetry is the one known protection if symmetry is broken.
- **Interacting symmetric quantum spacetimes exist**, averaged over all orientations: [Carlson, Carone and Zobin](https://arxiv.org/abs/hep-th/0206035). [Saxell](https://arxiv.org/abs/0804.3341) shows causality fails in them. Their averaging runs over an infinite group, and [Kase and others](https://arxiv.org/abs/hep-th/0212176), section 4, absorb a divergent factor to normalise it.
- **[Sorkin](https://arxiv.org/abs/gr-qc/0703099)**: "discreteness plus Lorentz invariance entails nonlocality".

None has finitely many states per region.

## What's still open

> In 3+1 dimensions, take an interacting quantum theory with at most N states per region of a given size, and no tuning or supersymmetry. Must different particles' top speeds differ at low energy by at least some amount fixed by N and the couplings? Or is there an explicit model where they don't?

We found no theorem or model for this. It joins two problems specialists usually treat apart.

- **A general theorem, or an explicit untuned model, would probably be seen as a breakthrough.** "No tuning" must be defined first.
- **An exact no-go wouldn't be.** It's known.
- **Rungs 1 and 2 alone wouldn't be.**

## Searches and gaps

arXiv, INSPIRE and the web. Terms: Lorentz with discreteness, minimal length, finite-dimensional, superposed graphs or lattices, joint measurability, Specker, entropy bounds, type I, II and III algebras, covariant cut-offs, quantum reference frames, indefinite causal order and causal sets.

Not searched well: papers only in books or journals (including Wightman's 1964 original), string theory, tensor networks, deformed relativity, and Hardy's or Oreshkov's own papers.
