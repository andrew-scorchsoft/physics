# Do negative-energy bubbles of nothing always start by growing?

**[Q0871](../open-problems/areas/quantum-gravity.md#q0871) · Started 27 December 2026 · In progress. Nothing here has been refereed.**

If space has a curled-up extra dimension, it can hold a bubble where that dimension shrinks to nothing and space ends. Some have negative energy. [Horowitz and Lu](https://arxiv.org/abs/2507.22120) ask whether those always start out expanding.

**The answer looks like no** (NUMERICAL, two agents, plus a short argument by hand). A small dent beside the bubble makes it start by shrinking. But the second agent followed 1,082 random ones that start that way, and **all of them bounced**. None got below 86% of its starting size. [How we got here](../look-sideways/tools-to-problems/REPORT.md) and [the judge's check](../look-sideways/JUDGE.md).

**What it feeds:** whether space can end in a naked singularity. A negative-energy bubble can't become a black hole, so if one collapsed, nothing would hide it.

**What's left, for one agent:** referee the argument without seeing it first, try to prove that no trapped surface can form around a negative-energy bubble, and test a wider range of bubbles. Then stop.

`judge-scripts/` holds the judge's code: `bub.py` evolves a bubble, and `search.py` runs the random search.
