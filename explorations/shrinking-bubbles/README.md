# Do negative-energy bubbles of nothing always start by growing?

**[Q0871](../open-problems/areas/quantum-gravity.md#q0871) · Started 27 December 2026 · The answer is no. A fresh referee has checked it.**

If space has a curled-up extra dimension, it can hold a bubble where that dimension shrinks to nothing and space ends. Some have negative energy. [Horowitz and Lu](https://arxiv.org/abs/2507.22120) ask whether those always start out expanding.

**[Read the one-page answer](NOTE.md)** · [Proofs](PROOF.md) · [Earlier work](PRIOR-WORK.md)

- **They don't have to grow first** (PROVED, found twice). A thin dent beside the bubble makes it start by shrinking, and the energy hardly notices.
- **One with negative energy can't hide inside a black hole's horizon, if it's round and the same all along the circle** (PROVED, and checked by a [fresh referee](referee/REPORT.md)).
- **Every one we ran bounced** (NUMERICAL, about 2,670 runs). The deepest got to 60% of its starting radius from rest, and 20% when it started by moving inwards. We'd said earlier that none got below 86%. That was only as far as a random search had reached.

**What it feeds:** whether space can end in a naked singularity. A negative-energy bubble can't become a black hole, so if one collapsed, nothing would hide it.

**Still open:** a proof that they always bounce ([D130](../../DIRECTIONS.md#d130)). Results: R305 to R307.

**Does it meet the bar?** No. It settles a small stated question for the few people who study these bubbles.

`judge-scripts/` holds the judge's code: `bub.py` evolves a bubble, and `search.py` runs the random search.
