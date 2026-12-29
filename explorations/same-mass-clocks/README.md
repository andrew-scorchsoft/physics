# Same mass, different inner clocks

**D259 · 29 December 2026 · finished.** Claude Code led this with parallel agents. No specialist has checked any of it.

Andrew Ward asked: can the inner dynamics of matter make the field that sets its own rate of time? The question is recorded as a paraphrase in the [research journey](../../RESEARCH-JOURNEY.md).

## The answer

**No, not through how fast the matter oscillates.** Keep a body's total energy the same and change every frequency inside it. In every mechanism that passes the tests, the steady slowing of clocks around it stays the same. A lump with no inner workings and the same energy does just as well.

Inner motion does matter in the bookkeeping. Its energy counts, and so does every stress that holds the body together. Once those are added up, the outside world sees one number. How often things swing back and forth has dropped out.

Frequencies do show when something disturbs the body. A body that rings more slowly bulges more in a tide, and that bulge changes nearby clocks. They also show in the waves and jitter it gives off. That is ordinary gravity at work, and none of it makes the $1/r$ field.

**This doesn't meet the bar for a breakthrough, or our silver mark.** We set out to find a mechanism. We found reasons why the simplest ones fail, and most of those reasons turned out to be published already. It isn't worth a paper.

## Which of three things was the idea?

| Could the oscillation idea be… | Verdict |
|---|---|
| …an explanation of why time slows near mass? | **No.** Nothing static depends on the frequencies. The massless field, equal coupling and the bending of space all have to be put in by hand |
| …a small extra effect? | **Only by breaking the rule that all energy gravitates alike.** Even then the kind of energy matters, not its frequency. For the [G43](../bound-energy/) sphere current limits leave less than about $4\times10^{-54}$ |
| …known gravity in other words? | **Yes, if every stress is counted.** Then it makes the same predictions and adds none |

## What survives and what doesn't

| Mechanism | Fate | Why |
|---|---|---|
| Waves or fast fields leaking from the body | Excluded | A true $1/r$ field needs a massless state at zero frequency ([POLE](POLE.md)). Outgoing wave power has the wrong shape ([G45](../oscillating-phase/ATTACK.md)) |
| Clocks slowed by the body's inner kinetic energy | Excluded | Two bodies of equal energy then differ by a factor of 45 in our [worked case](JOIN.md) |
| Loops of matter making a massless field through a broken inner symmetry | Excluded | The charge is zero in every steady state |
| The same through broken scale symmetry | Excluded as gravity | The charge is total energy, whatever moves inside. But light doesn't bend |
| One mass scale shared by all matter | Excluded | Light doesn't bend |
| A scalar field plus a preferred rest frame | Excluded | Passes clocks, falling and light. Drags no frames and has $\alpha_1=-8$ |
| Any isotropic medium that settles around matter as an onlooker | Excluded | Drags frames backwards ([THEOREM](THEOREM.md), KNOWN) |
| The same medium with escapes: body-dependent, turning with the body, uneven | Not excluded in general | Contrived, and none tested against all the data ([BREAK](BREAK.md)) |
| Gravity's strength set by the jitter of all fields in the vacuum (Sakharov) | Survives, KNOWN | Oscillation does real work here. But it's the vacuum's, not the body's, and the metric is an input ([LIGHT](LIGHT.md)) |
| Matter as part of a medium with a momentum constraint | **Survives, open** | The best place left to look. Equal coupling and one speed of light aren't derived |
| Einstein's gravity | Survives | |

## Strongest proof, strongest counterexample

**Proof.** If a static charge depends only on a body's average energy, in every steady state, it must be a fixed amount plus a fixed multiple of the energy. The same condition says all its inner clocks shift by one common fraction in the field ([CHARGE](CHARGE.md)). So the rule that makes a source's insides invisible is also the rule that makes all clocks agree. Matsui posted the core of this in November 2026. The version for mixtures and unbounded energies is ours, and one second agent has checked it.

**Counterexample.** We first claimed that any stable medium must drag frames the wrong way. A hostile reviewer broke that. In their model a big body flips the medium inside itself, and a small gyroscope nearby is dragged Einstein's way ([BREAK](BREAK.md), section 1a). We found no earlier example of this one.

**One calculation for the whole chain.** [JOIN](JOIN.md) takes quantum sources with equal energy and inner frequencies up to 20 times apart, through to clock counts, falling and light. Nothing changes. It then removes each ingredient in turn.

## Predictions

We pushed both forecasts at commit `1337d204` before anyone opened a holdout. Different agents then tested them with their own code. The [freeze file](FREEZE.md) calls them P57 and P58. A parallel branch used those numbers first, so the registry has them as P59 and P60.

| Forecast | Test | Outcome |
|---|---|---|
| **P59** Harmonic medium: dragging −0.26116, $\alpha_1=-8.4893$ | Synthetic, new code | **Passed.** −0.2620 and −8.496 |
| Interacting medium: clock noise fixes the clock shift with nothing fitted | Synthetic, $12^3$ sites, 33 separations | **Passed.** Worst miss 1.1 standard errors. The interactions change the shift by 31% |
| Interacting medium: reversed current gives a positive response | Synthetic, four strengths | **Passed**, even where the response is half the linear one |
| Like pairs: parallel spins lower when the drag field is even | Synthetic, 900 classical and 460 quantum systems | **Passed**, no violation. Breaking the hypothesis gave violations in over 90% |
| Real data: a settling medium can't be all of gravity | [LARES 2, Nature, July 2026](https://www.nature.com/articles/s41586-026-10715-0): dragging is $1.001\pm0.001\pm0.002$ of Einstein's | **Medium excluded** by this dataset alone, given our four assumptions. At most 0.3% of the static pull could come from an unmixed one, or about 3% if [Iorio's criticism](https://arxiv.org/abs/2503.07264) holds |
| **P60** Moon's slowest shape mode 918 to 1070 s | Published models | Passed, 952 to 980 s. Not blind |
| Mars 2280 to 2730 s | Published models | **Failed.** 2260, 2267 and 2742 s |
| Two exact star limits | New mode code | **Passed.** 2.14198 and 7.82640 |

P60 counts as failed overall. The range was wrong. The sum rule behind it was not. Details, including runs that didn't converge: [TEST-P57](TEST-P57.md) and [TEST-P58](TEST-P58.md). The real-data test excludes a rival. It doesn't support anything new of ours.

## How our work compares with what was known

| Piece | Status |
|---|---|
| A settling medium drags frames backwards | KNOWN: [Suassuna, 16 December 2026](https://zenodo.org/records/25295497). Edge case: Will and Nordtvedt 1972 |
| The order of a like pair's energies | Follows from [Bachas 2006](https://arxiv.org/abs/quant-ph/0611082). The even and odd cases appear for Einstein's equations in [Beig, Gibbons and Schoen 2009](https://arxiv.org/abs/0907.1193). We found no earlier statement of both for a general medium |
| Charge, energy and clocks | Core KNOWN: [Matsui 2026](https://arxiv.org/abs/2611.40160) |
| Swapping source and clock | KNOWN: Damour, and Damour and Donoghue ([PRIOR-SWAP](PRIOR-SWAP.md)) |
| Tides and ringing | Mostly KNOWN: Reisenegger 1994, Chan and others 2014 ([PRIOR-TIDE](PRIOR-TIDE.md)) |
| The flipping medium | No earlier example found, light search |

Searches: [first](PRIOR.md) (40 sources), [spin](PRIOR-SPIN.md), [final](FINAL-SEARCH.md). GitHub was barely searched. Two sources that might hold more of the like-pair rule could not be opened.

## What reviewers found

| Reviewer | What changed |
|---|---|
| [Blind derivation](BLIND-SPIN.md) | Reached the same dragging sign from the question alone |
| [Hostile review](BREAK.md) | Broke "whatever the interactions" and "only four escapes". Both are marked FALSE (R639) |
| [Fresh referee](REFEREE.md) | Found that mirror parity, not interaction strength, sets the like-pair sign. Found a second case that agrees with Einstein. Called one comparison unfair. All corrected |
| [Final search](FINAL-SEARCH.md) | Took away priority for the like-pair result |
| The lead's own slip | A missing $10^{-4}$ in JOIN was blamed on the grid. It was the stress in the box wall |

## The two questions at the end

**If you could change every internal frequency of a body and keep its total mass-energy fixed, what would change in the passage of time around it?** In the steady field, nothing. That holds in ordinary gravity for a closed body in a steady state, and in every alternative here that passes the tests. If you also kept its shape and density, the only changes would be in how it reacts: its tidal bulge goes as one over frequency squared, and its waves and jitter change too.

**What would most change that answer?** A test of whether a body *pulls* according to its total energy, whatever form the energy takes. The Moon already gives the best one. Aluminium and iron pull equally for their weight to $3.9\times10^{-14}$ ([Singh and others](https://arxiv.org/abs/2212.09407)), which by our conversion means nuclear binding energy pulls like other energy to about one part in $10^{10}$. A repeat with a better model of the Moon's layers that found a real difference would overturn the answer.

## What this leaves open

- Can a local model whose matter is made of the medium's own excitations give a true $1/r$ field, Einstein's frame dragging and one speed of light for everything, without putting them in? This is the calculation that would most change what we say about the *origin* of the field ([D260](../../DIRECTIONS.md#d260)).
- In our random tests, unlike pairs showed Einstein's sign only when the mass flow multiplied the field that mass drives. It never happened in 520 systems without that term. Is there a theorem?
- One published Mars model is said to match the measured tide, yet rings at 2260 s, faster than our limit for that tide. Does its elastic tide alone differ, or does it have a slower mode? Computing both from one stiffness table would settle it.
- Can any body-dependent medium, like the flipping one, fit satellite, lunar and pulsar orbits at once?

## Run it

Every script here runs on its own with Python, NumPy and SciPy. Start with `join.py`. Freezes and tests: [FREEZE](FREEZE.md). Audit of our earlier work: [PREDECESSORS](PREDECESSORS.md). Starting point: [START](START.md).
