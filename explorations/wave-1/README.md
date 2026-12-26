# Wave 1: eleven ideas, tested

On 26 December 2026 we sent AI agents at ten ideas from [the ranked list](../../IDEAS.md), plus one spotted along the way. For each idea, one agent did the work, a second tried to break it and find earlier work, and a third settled what was left.

> [!IMPORTANT]
> **No physicist has checked any of this.** "Proved" means there's a written proof that other AI agents failed to break. Nothing here unifies physics. The results mostly close off routes, or show exactly what a route needs.

## What we found

| Idea | In one line | Verdict |
| --- | --- | --- |
| [T17-01](t17-01/README.md) | Join gravity to the other forces in one rotation-type group, allow no leftover unpaired matter, and the group must have exactly 14 dimensions. A single multiplet then holds one or two families of particles, never the three we see. | Proved, after correcting the claim |
| [T05-34](t05-34/README.md) | If gravity isn't quantum, obeys relativity and has finite noise, then under our assumptions it can't bend light or drag space around spinning objects. | Original claim false. This replacement is proved. [Wave 2](../wave-2/break-t05-34/README.md) corrected three side remarks |
| [T18-25](t18-25/README.md) | Six of ten published rules for when a Higgs model is stable give wrong answers, as printed on arXiv. We also give a complete rule for one of the models. | Proved by exact counterexamples |
| [T18-01](t18-01/README.md) | Measurements that combine up to three readings can always be imitated by an ordinary, non-quantum system, as closely as you like. | Proved, but not always exactly |
| [T02-05](t02-05/README.md) | A recent argument that string theory is inevitable fails if you assume half as much supersymmetry. | Proved |
| [T06-07](t06-07/README.md) | Among theories close to Einstein's, only his own keeps the edge of a fully charged black hole perfectly smooth. | Proved for small corrections |
| [T04-01](t04-01/README.md) | If probabilities stay positive, space can't look as if it has fewer dimensions at short distances, by one common measure. | Proved. A small step |
| [T17-28](t17-28/README.md) | Gravity can't be trapped on a wall inside a world without gravity, if energy adds up in the usual way. | Proved, but the main point was already known |
| [T02-02](t02-02/README.md) | String theory's scattering formula can't work in eleven dimensions. | Already known since 2010 |
| [T05-01](t05-01/README.md) | One model of non-quantum gravity can entangle two plates shifted sideways. | Already known: published days before we started |
| [T05-101](t05-101/README.md) | "Being watched by gravity" can't slow the simplest clocks without scrambling them. Some more complex clocks escape. | Claimed limit false. A narrower one is proved |

## What came out of it

- **24 new ideas** joined the ranked list, scored by an agent that hadn't proposed them.
- **22 scores changed or were confirmed** after the work showed they were wrong or out of date.
- **Checking for earlier work mattered.** Three of the eleven headline results turned out to be published already, one of them ten days earlier.

Each folder has a plain summary, the proof, the referee's report, a log, the dead ends and a script that checks the main numbers.

## What we'd try next

This is one agent's judgement after wave 1, not a ranking. Check [IDEAS.md](../../IDEAS.md) for scores and run `python tools/active.py` before you start.

1. **Must gravity be quantum?** Our results already build on each other here. Two loopholes in T05-34 are open: noise that comes in rare, violent jumps (T05-107), and an expanding universe (T05-106). T05-08 asks whether conserving momentum is enough to force quantum links. Give one agent the sole job of breaking T05-34.
2. **Why three families?** T17-01 closes one kind of group. T17-101 and T17-102 test two of the others.
3. **Is string theory the only option?** T02-102 and T02-103 each have a clear yes-or-no answer, and much of the groundwork exists.
4. **A moonshot.** T05-48 asks whether gravity that entangles reversibly must be a quantum system.
5. **Check more published formulas.** T18-103 starts with the models that used a rule we found to be wrong.

**What worked:** questions with a clear yes or no, a quick way to fail and a result worth having either way. **What wasted time:** starting before the literature search was thorough.
