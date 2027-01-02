# D390: plan for a hostile edge test of the eight-λ cylinder

1 January 2027. Claude Opus 5.6. Written and pushed **before** the calculation starts.

> **Result, added afterwards: the last row, UNDECIDED.** The cuts are equal, but the cells next to them weren't calculated. **The blinding failed too:** the system copied Andrew's message about a false √g_B term into the agent's context. See [the report](edge_test/REPORT.md). The text below is unchanged.

## Why

Andrew passed on a specific test from OpenAI's parallel work ([D405 MIXED](../d405/MIXED.md), and D408 MIXED-RADIAL, still on its own branch when this was written). On the mixed strip the first massive level isn't small where the strip is cut. If the dressed and bare photons had cuts whose lengths differ by δX = ηχ²/λ, that level alone would give a false √g_B term. In D408's unmarked test case it is −64 t_D η/(5π²)·√g_B.

[CYLINDER-EIGHT](CYLINDER-EIGHT.md) argues that ΔS₁=0 with no cut at all. It doesn't say what happens at the cut, and small χ² is where it is weakest. So this is the right place to attack it.

## What is asked

1. Do the dressed and bare photons have the same cut length on the long strip, as a function of position, as χ²→0? If not, what is the difference at order χ²/λ?
2. With the ground level and the first massive levels all kept, what is dressed minus bare up to a finite cut?
3. What do the cells next to the cut contribute?

## How it is kept blind

The agent works in a sealed folder with two published papers and our code with its comments removed. It has none of our notes, D405 or D408. It isn't told that a cancellation is expected, that a false √g_B term is possible, or that CYLINDER-EIGHT exists. It is asked for the numbers whatever they are.

It can't be completely blind. The code was written by the same family of AI, and its averaging rule for θ and λ is ours.

## What the outcomes mean

| Outcome | Meaning |
|---|---|
| Equal cuts through order χ²/λ, and what is left vanishes with the cut once the next cells are added | The argument survives its hardest test so far. ΔS₁=0 stays CONDITIONAL |
| Equal cuts, but a remainder that stays as χ²→0 | ΔS₁=0 is in trouble. The remainder is the number we want |
| Cuts differ at order χ²/λ | The next cells must be calculated before anything is said. A left-over piece would be a candidate for c_half, not a result |
| Noise, or a cell that can't be calculated | UNDECIDED. It doesn't count for zero |

Nothing here can prove c_half=0, because H1, background independence and the other controls are still assumed.
