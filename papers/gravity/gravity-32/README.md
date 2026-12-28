# How much charge keeps a driven universe smooth?

**Gravity 32 · Version 2, 28 December 2026 · Research draft for review**

[Read the paper](how-much-charge-keeps-a-driven-universe-smooth.pdf) · [LaTeX](manuscript.tex) · [Notes, reports and code](../../../explorations/charge-limit/README.md)

In 2017, physicists found that a charged particle can stop an unhidden singularity from forming in a box-like universe. The charge it needs looked exactly like the one asked for by the weak gravity conjecture, which says that gravity is always the weakest force. People quote that match as a clue about quantum gravity.

**We find that the match is close, but not exact.** In the 2017 paper's own example, the most charge that's needed is 0.982 of the weak gravity value. For heavier particles it goes over 1, and for heavy enough ones a stricter rule takes over, which comes from large black holes.

**We also have a partial reason for the closeness.** The field holds a tiny charged lump in a kind of bowl. At the balance point, the bowl's steepness in three directions adds up to exactly 3, whatever the field. That puts the charge needed near the weak gravity value, and we can roughly estimate the gap. One step of that estimate is a guess, and [its referee](../../../explorations/charge-limit/why-close/referee/REPORT.md) set out its weak points.

**The solutions don't seem to fall apart first.** For the two particles we tested, with lowest energies 2 and 8, we found no small disturbance that grows before they run out. There are things that test can't see, so we don't call them stable. [How we tested it](../../../explorations/charge-limit/stability/README.md).

## What changed in version 2

- **A stability test** (Section 6). It was the biggest gap in version 1.
- **Why one of our numbers differs from the 2017 paper's.** We get a peak curvature of 765 where their figure reads 407. We can reproduce their curve [if one setting was kept from their first version](../../../explorations/charge-limit/curvature-check/README.md). That's our inference, and we haven't seen their code. It doesn't change what their figure shows, or our main result.

The main results haven't changed. [Version 1](https://github.com/andrew-scorchsoft/physics/blob/536a6b7/papers/gravity/gravity-32/how-much-charge-keeps-a-driven-universe-smooth.pdf) is still there to read.

## What it doesn't show

- **No singularity is shown to be exposed,** and the weak gravity conjecture isn't shown to be wrong.
- It only covers solutions that don't change with time and have no black hole. We haven't shown that they're stable, only that we found no small disturbance that grows.
- It's all numerical. No specialist has checked it.

## Check it

| What | Where |
| --- | --- |
| Build the figures and PDF | `bash build.sh` |
| Light particles: programs, logs and a referee's report | [light](../../../explorations/charge-limit/light/README.md) |
| Heavy particles: two programs and a referee | [heavy](../../../explorations/charge-limit/heavy) |
| The simpler round problem | [throats](../../../explorations/charge-limit/throats) |
| Every prediction, with its score | [PREDICTION-THROATS.md](../../../explorations/charge-limit/PREDICTION-THROATS.md) |
| Why they're close: predictions, tests and a referee | [why-close](../../../explorations/charge-limit/why-close/README.md) |
| Stability: the test, its referee and the search | [stability](../../../explorations/charge-limit/stability/README.md) |
| The 407 against 765 | [curvature-check](../../../explorations/charge-limit/curvature-check/README.md) |
| The referee of version 1 | [report](../../../explorations/charge-limit/paper-referee/REPORT.md) |
| The reader of version 2 | [report](../../../explorations/charge-limit/paper-referee/VERSION-2.md) |
| The searches for earlier work | [the last one](../../../explorations/charge-limit/PRIOR-WORK-FINAL.md) |

## What to try to break

1. **Strength 10 and 0.985 of the weak gravity charge, for the lightest particle.** We say that a smooth solution exists. Three published curves say it doesn't.
2. **The overshoot of 0.18% at Δ = 6.** The field to use is in [best-fields.json](../../../explorations/charge-limit/light/runs/heavier-climb/best-fields.json).
3. **Stability.** Find a disturbance that grows before a family turns back. The least tested places are growing wobbles that aren't round, and the end of a throat.

## What it leaves open

Can anything grow slowly, such as at the horizon? What do the solutions turn into when they run out? What sets the exact gap from the weak gravity value? And is there a sharp ceiling over every shape of edge field?
