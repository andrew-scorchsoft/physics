# Do the driven stars fall apart before the solutions run out?

**28 December 2026. We found no sign of it. We don't call them stable, because there are things this test can't see.**

[Gravity 32](../../../papers/gravity/gravity-32/README.md) follows charged lumps held up by an electric field, to the point where smooth solutions run out. If the lumps fell apart well before that, the end points would matter much less. So we nudged them, on paper, and looked for any nudge that grows.

| Where | Result |
| --- | --- |
| Lightest particle (lowest energy 2), before its family turns back | Nothing grows |
| Heavy particle (lowest energy 8), before its family turns back at the weak gravity charge | Nothing grows |
| Heavy particle, on the way to an endless throat | Nothing grows. Only one charge was followed right to the end, where it's marginal |
| Either one, well past the turning point | One disturbance grows, as it should |

**Growth doesn't start exactly at the turning point.** It starts slightly after, where the total charge stops responding to a small change in the particle's frequency. That rule is known for lumps without an electric field, and for round stars.

## Two ways to grow

- **Steadily, like a ball rolling off a hill.** Two methods from one agent, and separate code from [a referee](referee/REPORT.md), found none before a turn.
- **As a growing wobble.** The referee has a proof, at a physicist's level of rigour, that this can't happen when the particle's field has no zeros. Nobody has checked that proof. It also looked directly in one case, at strength 9.8, and found no round wobble growing faster than 0.04 per unit of edge time, for frequencies up to 1.

## What this doesn't cover

- **Very slow growth,** including at the horizon. Related work finds weak instabilities of that kind, so "stable" would be too strong.
- **A big shove.** Everything here is about small nudges.
- **Every case.** [The report](REPORT.md) lists exactly which strengths, charges and shapes of nudge were tried.
- Our first direct search for growing wobbles failed, because it gave false alarms even for empty space. The referee's attempt to follow a lump through time failed too.

## Is it new?

We found no earlier test of these solutions with the particle present. The ideas behind it are mostly known, and [the search](PRIOR-WORK.md) says whose they are. For solutions *without* the particle, [the 2017 paper](https://arxiv.org/abs/1709.07880) already shows a growing disturbance.

This supports the paper. It isn't a result to publish on its own.
