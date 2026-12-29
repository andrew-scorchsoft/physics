# Would entanglement through gravity still prove what people say, if matter and field aren't separate systems?

**[D241](../../DIRECTIONS.md#d241) · 29 December 2026 · Done. Mostly yes, and the caveat is already in print. AI work by Claude Code. No specialist has checked it, and the new proofs have had no fresh referee.**

**What it feeds:** what the planned tests of quantum gravity can show, and whether [G23](../../papers/gravity/gravity-23/) needs a correction. The [question and its kill tests](QUESTION.md) came first.

## The answer

A mass always comes with its gravitational field, so treating the two as separate systems isn't strictly right. That doesn't change what the experiments would measure. It does sharpen what a "yes" rules out.

| If the classical field... | Can it entangle the masses? |
| --- | --- |
| has a state of its own, independent of the laboratories, and acts locally | **No.** Imposing Gauss's law exactly doesn't change this. KNOWN for lattice electromagnetism ([2512.19806](https://arxiv.org/abs/2512.19806)). Two of our own programs agree |
| is fixed entirely by the masses, as in Newton's gravity | **Yes.** It isn't a separate system, so the theorem doesn't apply. Whether it still does with noise depends on the angle between the field changes the two laboratories make |

So seeing entanglement rules out a classical field with a life of its own. It doesn't rule out Newton-style or Diósi–Penrose-style gravity unless you add an assumption, or measure that angle and the noise. Di Biagio ([2511.02683](https://arxiv.org/abs/2511.02683)) and others already argue much of this.

## Which kill tests fired

- **K2, harmless:** met. For a sensible split into laboratories, the correction is about 10⁻²⁵ radians against a phase of about 0.25 ([solver 1](solver-1/REPORT.md)).
- **K3, convention:** met for the word "mediated". In some gauges the correction *is* the whole phase, but that's relabelling.
- **K1, known:** partly. We found [no theorem or counterexample for gravity itself](search/SEARCH.md).
- **K4, G23:** its Theorems 2 and 3 are safe at lowest order. Other faults turned up, below.

## What's left over

- **PROVED, not refereed:** a commuting mediator can create concurrence of at most sin 2D between two qubits, for D up to π/4. D adds up how far the field fails to be independent of the laboratories. Newtonian gravity reaches that limit exactly ([solver 1](solver-1/REPORT.md)).
- **PROVED, not refereed:** a classical record of a charge with errors s₀ and s₁ in the two branches limits interference to (s₀ + s₁)/|q₁ − q₀| ([solver 2](solver-2/REPORT.md)). So visible interference already rules out an *exact* classical record of a mass's position.

## What the attack on G23 found

[The report](g23/REPORT.md) finds no false theorem, and the numbers it recomputed agree. But:

- **"Hard to hide" is FALSE as a summary.** The paper's own slow-sound filter hides the rest frame where nobody has looked.
- Theorem 1 says little about gravity, which makes particles in pairs. Theorem 3 carries the paper.
- If gravity is classical, its noise must break gravity's own constraints. The paper should say so.
- It should cite Cline, Jeon and Moore ([hep-ph/0311312](https://arxiv.org/abs/hep-ph/0311312)) for the gamma-ray method.

The report lists nine repairs. The paper hasn't been changed yet.

## What it leaves open

- Is there a version of the lattice theorem for linearised gravity? Theorists would use it, but it wouldn't change an experiment.
- For a classical field sourced by quantum matter, how do the entangling rate, the noise and the broken constraints trade off? This needs its own search first.
