# What does a cosmic conspiracy cost?

*26 December 2026. AI did this work and refereed it. No specialist has checked it. The papers are [The price of a conspiracy](../../papers/foundations/foundations-01/the-price-of-a-conspiracy.pdf) and [Independent settings cost at least half](../../papers/foundations/foundations-02/independent-settings-cost-at-least-half.pdf).*

**For pure states, entanglement entropy is exactly the most evidence per copy that Bell tests can ever gather against a local, hidden-variable world. It's also exactly how much a conspiracy would have to know to fake them.** Van Dam, Gill and Grunwald described this limit in 2003 without giving its value, and we found no earlier answer. The proof needs the two settings to be correlated with each other. For independent settings, the case they preferred, the limit is between a sixth and a half of that (I and J below).

## Where it came from

Andrew asked what an imagined child of Eric Weinstein and Sabine Hossenfelder would explore. One parent trusts hidden structure. The other wants a number that could be wrong, and defends a view most physicists dismiss: that hidden variables might be linked to the settings we choose on our detectors. That loophole escapes Bell's theorem. People usually argue about whether it's absurd. We asked what it costs.

## What we found

Suppose particles carry hidden instructions, and outcomes are strictly local. To fake quantum results, the instructions must know something about the detector settings in advance. How many bits?

| | Result | Status |
| --- | --- | --- |
| A | The bits of conspiracy needed per run equal the bits of evidence the run gives against ordinary hidden variables | KNOWN: [Grudka and others, 2014](https://arxiv.org/abs/1209.3745) |
| B | No measurement on a state needs more than its entanglement | KNOWN: [Horodecki and Murta, 2015](https://arxiv.org/abs/1407.6999) |
| **C** | **Measure N copies of a pure state together, and the most any test can demand, per copy, tends to exactly the entanglement entropy** | PROVED |
| D | There's a game on d-level entangled pairs that quantum players win with chance tending to 1, and classical players with chance at most d^(-1+o(1)) | PROVED |
| E | A real experiment's p-value converts into a minimum number of bits | PROVED |
| **F** | **In a game that needs only Clifford circuits, classical players win with chance at most 7 × 2^(-n/2) on n pairs, and quantum players always win** | The game and the exponential fall: KNOWN, [Bankston, 2022](https://arxiv.org/abs/2212.09933). The explicit bound: PROVED |
| G | For many copies of a GHZ state the limit is exactly 1 bit per copy, whatever the number of parties | PROVED |
| **I** | **If the two settings are chosen independently, no test can demand more than half the entanglement entropy** | PROVED |
| J | A magic square over larger number systems has independent settings, perfect quantum play, and at least a sixth of the entanglement as evidence | PROVED. Perfect games with independent settings were already known |
| K | That game can't give more than a quarter, if the number of pairs is a multiple of 4 | PROVED |

[PROOF.md](PROOF.md) has every step. D is the hard part, and C follows from it.

**Why C matters.** For single pairs, less entanglement can give a *stronger* Bell test, which led people to say that entanglement and nonlocality are different things. C says that for pure states the mismatch fades away once you measure many pairs together.

**Why F matters.** C needs absurd sizes. F has content at tens of pairs. One perfect run with 60 pairs gives 27 bits of evidence, against 2.8 for 60 ideal CHSH tests. Bankston's paper asked for a better bound on this game, and ours comes from the exact fourth moment of stabiliser states and an exact eigenvalue. The catch is that the two players' settings must be correlated, so two independent setting generators can't run it.

**What it says about conspiracies.** Two things, one for each side of the argument.

- *For:* the price is modest. It never grows faster than the entanglement used, however clever the experiment. "It would take an absurd amount of fine-tuning" isn't true if you count bits.
- *Against:* there's no discount. A theory that lets hidden variables know even 1% less than one bit per unit of entanglement must disagree with quantum mechanics somewhere.

The first point needs the loosest kind of conspiracy, where hidden variables and settings can be linked in any way. Stricter kinds cost more: Hall and Branciard put CHSH at 0.046, 0.080 or 2 bits depending on the kind. In their strictest kind, which they reserve the name superdeterminism for, λ fixes the settings outright. The second point holds for all of them.

## What real experiments already say

If outcomes are local, then these hidden variables knew at least this much about the settings used, except for a 1 in 1,000 chance (Theorem E, part 2, with k = 10).

| Experiment | Published p-value | Bits, at least |
| --- | ---: | ---: |
| Rauch and others 2018, settings from quasars, light 7.78 billion years old or more | 7.4 × 10⁻²¹ | 43 |
| Giustina and others 2015, photons | 3.74 × 10⁻³¹ | 76 |
| Handsteiner and others 2017, settings from stars, second run | 3.96 × 10⁻³³ | 82 |
| Storz and others 2023, superconducting circuits | below 10⁻¹⁰⁸ | 330 |

So a conspiracy behind the quasar test had to be in place almost 8 billion years ago, and hold at least 43 bits about choices made in 2018. The two cosmic tests also assume that the photons they caught were a fair sample. All the p-values, with quotes, are in [results/bell_tests.csv](results/bell_tests.csv).

## How it was checked

- **Blind.** An agent given only the questions, not our answers, got the same formula, the same ceiling and the same limit. It used a different game for D. We had pointed it towards games of this family. Nobody has refereed its proof. [BLIND.md](BLIND.md)
- **Referee.** Another agent tried to break every step and couldn't. It made us correct Theorem E and tone down the corollary. [REFEREE.md](REFEREE.md)
- **Numbers.** Three optimisers agree on 0.0462738 bits for CHSH. The lemma behind D holds in every case tried, and so do the game's formulas at tiny sizes.

## Before anyone relies on this

- **D has never been tested at the size where it bites.** Our explicit bound proves 0.22 bits per unit of entanglement at 1,000 units and 0.80 at a million. At any size a computer can handle it says nothing, so it rests on the written proof.
- **C isn't an experiment.** It needs joint measurements on very many entangled pairs. F could be one, and a simulation with one machine's published error rates says that 20 pairs would work (prediction P12). Nobody has run it.
- **It doesn't say whether conspiracies are real.** Quantum mechanics and a conspiracy that pays in full predict the same results.
- **For independent settings the exact limit is open.** It's between a sixth and a half of the entanglement (I and J).
- **Mixed states are open.** So is the price for stricter kinds of conspiracy.
- **A second referee** checked Theorem E part 2, F and G, and the reworded corollary, and found no broken step. [REFEREE-2.md](REFEREE-2.md)
- **A third referee** checked I and J, found K, and found no fatal error. [REFEREE-3.md](REFEREE-3.md)

[Who got there first](LITERATURE.md) · [Dead ends](DEAD-ENDS.md) · [Log](LOG.md)

```bash
python scripts/verify.py
```
