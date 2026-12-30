# Can Wolfram-style networks have relativity?

**Finished, 26 December 2026 (T04-102 and T04-103). Not exactly, but perhaps at large scales.** A network with finite links and a finite dimension can't look exactly the same to every moving observer. It can still give the right times and distances over long stretches. Nothing here meets the project's bar, and no specialist has checked it.

## What we found

| Claim | Status |
| --- | --- |
| Seen from a frame moving at rapidity h, any finite spread of link directions changes by at least tanh(h/2) on average. More links don't help. In one space dimension there's no such limit | **PROVED.** A blind agent got the same formula. We found no earlier example of the constant |
| A network with finite links per event and slower than exponential growth can't have exact Lorentz symmetry | **PROVED**, by us, a blind agent and a referee. A short step from known mathematics |
| Superposing such networks doesn't help, if all observers judge the same links | **PROVED.** Three observers are enough to show it |
| A hand-built network with finite links and close to four-dimensional growth gives exact proper time at large scales | **PROVED**, rebuilt by a referee. It doesn't show that a simple rule could grow one |
| No finite, four-dimensional network can look relativistic at large scales | **FALSE.** The network above does |
| If all branches share one causal graph, no quantum outcome can move mass | **FALSE** as worded. A stricter version holds |
| Any observation favours Wolfram's picture | We found none |

## What was already known

The reason behind the first two results isn't ours. [Bombelli, Henson and Sorkin](https://arxiv.org/abs/gr-qc/0605006) and [Hossenfelder](https://arxiv.org/abs/1504.06070) ruled out exact symmetry. [Doplicher, Fredenhagen and Roberts](https://arxiv.org/abs/hep-th/0303037), section 5, had already met the root cause: the Lorentz group "is not amenable", so there's no obvious even-handed average over it. [Boguñá and Krioukov](https://arxiv.org/abs/2610.03247) explained in October 2026 why one space dimension is different. The full list is in [PRIOR-WORK.md](PRIOR-WORK.md).

## What it means for Wolfram's models

- **Gorard's fix fails for link directions.** He argues that zooming out until events have very many links restores Lorentz symmetry. At every finite stage the mismatch is just as big.
- **It could still work for distances.** The hand-built network shows that nothing forbids it.
- **A hidden frame should leak.** [Collins and others](https://arxiv.org/abs/gr-qc/0403053) expect it to split particles' top speeds by 0.1% to 10%. Electrons and light agree at least 10^15 times better than that. So any such model needs a reason why the leak doesn't happen. One published reason works for [grids with equal steps in space and imaginary time](../one-speed/EQUAL-STEPS.md).
- **The ruliad doesn't settle it.** "All rules at once" has every symmetry, including ones our universe lacks.

## What next

- [Blurry networks](../blurry-network/BRIEF.md) (T04-104): what if observers don't have to agree on which links exist?
- T04-105: can a simple rule grow a network like the hand-built one?

## Where things are

[PROOF.md](PROOF.md) has the main proofs. The agents' own reports are in [grids](grids/REPORT.md), [rules](rules/REPORT.md), [data](data/REPORT.md), [quantum](quantum/REPORT.md) and [blind](blind/PROOF.md), with the [referee's report](referee/REFEREE.md). [BRIEF.md](BRIEF.md) is the first draft, kept with its mistakes marked.
