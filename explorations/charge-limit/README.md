# Does hiding singularities really need gravity to be the weakest force?

**Started 27 December 2026. Nothing here meets the bar yet.** Problems [Q0976](../open-problems/areas/black-holes.md#q0976), [Q0885](../open-problems/areas/black-holes.md#q0885) and [Q0891](../open-problems/areas/black-holes.md#q0891) on our list.

## The question

Two of the big conjectures about gravity seem to be linked, and nobody knows why.

- **Singularities are always hidden.** Where gravity becomes endlessly strong, a black hole's horizon hides it. This is cosmic censorship.
- **Gravity is always the weakest force.** Some particle must feel its electric push more than its own gravity. This is the weak gravity conjecture, and it's used to decide which theories could ever come from quantum gravity.

In 2017, [1702.05490](https://arxiv.org/abs/1702.05490) found a way to make an unhidden singularity in a box-like universe, by turning up an electric field at its edge. Then [1709.07880](https://arxiv.org/abs/1709.07880) found that adding a charged particle removes it, and that the charge needed seems to be exactly the one the weak gravity conjecture asks for. People quote that match as evidence for the conjecture. [1901.11096](https://arxiv.org/abs/1901.11096) says nobody has explained it.

## What sparked this

Agents checking [our front-runners](../open-problems/SCREEN.md) ran a quick test. The match was only tested for edge fields that fade faster than 1/r. For fields that fade as 1/r, which is where the first counterexample came from, the hard equations become much easier. **In the quick test, the match failed:**

- A light charged particle (Δ = 2) kept everything smooth at only 0.65 to 0.8 of the weak gravity charge.
- A heavy one (Δ above about 5) at exactly the weak gravity charge didn't upset the bare solution before that solution stopped existing, though smooth solutions with the particle present do exist beyond that point.

**This is NUMERICAL: one agent, one method, no referee.** The scripts are in [first-test](first-test).

## What would kill it

We wrote these down before running any of them.

1. **It's published already.** A separate agent does a full search.
2. **The equations or the units are wrong.** A second agent, who isn't told our answer, solves the same question by another method. It has to reproduce the published numbers first: 0.678 for the largest field with no particle, and the published match for a faster-fading field.
3. **The easy case isn't a fair test.** The easy equations describe a field that is infinitely strong at the centre. A real edge field is smooth there. A full two-dimensional solution with a smooth centre has to agree.
4. **The smooth solutions aren't stable,** or something else, such as a different kind of black hole, takes over first.
5. **It isn't surprising.** The 2017 paper may already say its match only holds for faster-fading fields, or give a reason why 1/r is special. We need its exact wording.

## Where the tests stand

| Test | Result |
| --- | --- |
| 1. Already published? | **Mostly no.** We found nobody who had put a charged particle in a 1/r field with gravity included. A 2019 thesis says this gap exists. [Full search](PRIOR-WORK.md) |
| 2. A blind second solution | Running |
| 3. The full calculation with a smooth centre | Running |
| 4. Is it stable, and is the horizon really smooth? | **The main worry.** Similar solutions without the particle can look fine but tear a falling observer apart at the horizon ([1504.03723](https://arxiv.org/abs/1504.03723)). Ours may do the same. Both running agents are checking |
| 5. Is it surprising? | **Partly.** The 2017 paper calls the limit "both necessary and sufficient", but only "for this class of examples", which means fields that fade faster than 1/r. Two later reviews quote the match as exact. A mismatch for light particles would bear on those, but most papers only use the other half: that enough charge fixes the problem. Our result leaves that half alone |

**Dropped:** the idea that a small correction to electromagnetism makes things worse (Q0891). That's KNOWN in a closely related form, for fields that fade faster ([1906.00235](https://arxiv.org/abs/1906.00235), Table 1).

## What each outcome would mean

- **The match fails for 1/r fields.** The agreement isn't a general law, and it's weaker evidence for the weak gravity conjecture than people say. That wouldn't show the conjecture is false.
- **A smooth centre or an instability restores the match.** Then we've learnt what enforces it, which is the question physicists asked.
- **Nothing here could be observed.** It's about a universe with an edge, which isn't ours. It bears on which theories of quantum gravity to take seriously.
