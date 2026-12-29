# Can a random spacetime carry a wave whose mass changes from place to place?

**[D17](../../DIRECTIONS.md#d17) · Started 28 December 2026 · Finished 29 December 2026**

**What it feeds:** whether ordinary matter can live on a causal set (a spacetime made of random points and their order of cause and effect). Particles get their mass from a background field, the Higgs field, and nobody has a quiet rule for a background that changes.

## The short answer

**Yes for a mass that switches a few times or drifts one way, if you accept limits. Not yet for a wall standing still in space, or a mass that goes up and down for ever.** (This page first said "yes for a mass that changes in time". That was too wide: [an oscillating mass breaks the rule](oscillating/README.md).) All of it is for random webs in flat spacetime. No specialist has checked it, and it isn't a breakthrough.

In four dimensions, there's a rule using only causal order and the local mass that lets one classical wave cope with a mass that switches once in time, or drifts steadily. Its average gets closer to the right one as the points get closer, and after a switch its noise can't grow exponentially. In our runs it's useful only when the mass is well below the grain scale and the source and detector are spread out, and its accuracy fades with time.

| Finding | State |
| --- | --- |
| **The frozen rule in two dimensions.** Exact average for every bounded mass, and quiet for a switch in time or a steady drift. Not quiet for a wall at rest, or for [a mass that oscillates for ever](oscillating/README.md) (R484) | [R469](../../RESULTS.md), PROVED, refereed. [Proofs](check-repairs/THEOREMS.md) |
| **An exact rule that's quiet at every uniform mass**, by splitting the points at random | [R470](../../RESULTS.md), PROVED, refereed. [Proof](build/PROOF.md) |
| **A no-go.** Exactly right for every mass, including flicker finer than the points, forces exponential noise | [R471](../../RESULTS.md), PROVED twice, refereed |
| **A wall at rest can be crossed** by rebuilding positions, with errors of about the size of the wave. That's a cheap yes (K1) | [R472](../../RESULTS.md), NUMERICAL, two programs |
| **The frozen rule in four dimensions** passes F1, F2 and F3 for a switch and a drift, and fails for a wall | [R473](../../RESULTS.md), NUMERICAL, two programs. [Test](four-d/REPORT.md), [referee](referee-3/REPORT.md) |
| **It fails in an expanding universe.** Counting points is a poor clock there. This hits Gravity 13's own quiet kernels too | [R474](../../RESULTS.md), NUMERICAL. [Report](expanding/REPORT.md), [referee](referee-6/REPORT.md) |
| **Exactly right on every nearly flat web** forces the step-by-step rule, and its noise | [R475](../../RESULTS.md) and [R476](../../RESULTS.md), PROVED, refereed. [Referee](referee-4/REPORT.md) |
| **A quantum field or a spin-1/2 particle doesn't escape** the step-by-step noise | [R477](../../RESULTS.md), PROVED, not refereed |
| **A definite web would give away where an atom is** | [R478](../../RESULTS.md), CONDITIONAL. [Breaker's report](breaker/REPORT.md) |

**What's known already.** The frozen rule is the parametrix method from probability (Bally and Kohatsu-Higa, [1510.06909](https://arxiv.org/abs/1510.06909)). The uniqueness proof is textbook statistics. We found no earlier example of either on a causal set. [Full search](search/PRIOR-WORK-FINAL.md).

**Which kill tests fired.** K1 fired for the rebuilt rule. K2 fired, but only if the class includes flicker finer than the grain, or every nearly flat web. K3 didn't fire for the whole, though the parts are known. K4 and K5 didn't.

**Where it's written up.** Section 9 of [Gravity 13](../../papers/gravity/gravity-13/README.md), version 11. A [fifth referee](referee-5/REPORT.md) checked the last unread proof steps, and a [sixth](referee-6/REPORT.md) the two warnings.

## Ways out of the no-go

It isn't a no-go for grainy spacetimes. It says that some mass, flickering finer than the points, defeats every exact rule, ours included. It doesn't touch a one-way drift, where ours stays quiet. You escape it by any one of these:

- Accept a small fixed error in the average.
- Ask for fewer backgrounds, such as smooth ones.
- Let the points carry more than the mass.
- Use a web that isn't a Poisson sprinkling.
- Say that detail finer than the points means nothing.
- Spread out the source and detector (this softens it, and we haven't proved how much).

## What it leaves open

- **A wall standing still, or a mass that oscillates for ever.** Is there an order-only rule that's right on average and quiet? [D208](../../DIRECTIONS.md#d208)
- **An expanding universe.** Does the longest chain of points make a good enough clock? [D209](../../DIRECTIONS.md#d209)
- **A mass in two places.** Which quantum rule for growing a web allows it? [D207](../../DIRECTIONS.md#d207)

What failed is in [DEAD-ENDS.md](DEAD-ENDS.md).

## The question

Fix one random web of points in flat spacetime, at density ρ. Each point z carries a number, the mass squared μ(z) of the background there. Is there a rule K(y, x) for the wave at x from a source at y that passes all three?

| | Must have |
| --- | --- |
| **R1. Uses only the web** | K depends only on the causal order of the points between y and x, their μ values, and ρ. No coordinates, no chosen frame |
| **R2. Right average** | Averaged over webs, K is the retarded wave for □ + μ(x). **Exact** means at fixed density, for every background in a stated class. **Approximate** means the error goes to zero as the spacing shrinks |
| **R3. Quiet** | At fixed density, the mean square of K grows more slowly than any exponential of the time from y to x, at every background in the class |

The two test cases, in two dimensions first: a step between two masses, and a mass that varies slowly.

## What would kill it

Written on 28 December 2026, before any work.

| Test | What it would mean |
| --- | --- |
| **K1. Cheap yes** | A rule passes by rebuilding the coordinates from the order and then solving the ordinary wave equation. That answers the question as asked, but it's no surprise. We'd have to say so, and ask what a better question is |
| **K2. No-go** | A proof that R1, R2 (exact) and R3 can't hold together. We'd state the exact class, and list every way out |
| **K3. Known** | A published rule or no-go covers it |
| **K4. Only on paper** | The growth can't be seen by any quantum field, spin-1/2 particle or finite detector, at any time that matters |
| **K5. Wrong in simulation** | A second, independent program disagrees |

**Scope, whatever we find:** this is about random webs in flat spacetime. A no-go here would not be a no-go for all grainy spacetimes.

## Jobs

| Agent | Told our earlier results? | Folder |
| --- | --- | --- |
| Builder | Yes | `build` |
| Blind no-go | No, only the question | `blind` |
| Realism | Yes | `realism` |
| Full search | Yes | `search` |
| Referees, one job each | Only the claim | `referee-1` to `referee-6` |
| Repairs checked | Yes | `check-repairs` |
| Judge | All seven reports | `judge` |
| Four dimensions, expanding universe | Yes | `four-d`, `expanding` |
| Joining the dots, then breaking it | Yes | `joining`, `breaker` |

## The one follow-up: four dimensions

Written on 28 December 2026, after [the judge's report](judge/REPORT.md) and before any run in four dimensions.

**The rule.** Let k_m be the rule for one constant mass (in four dimensions, Gravity 13's K_m, which is only approximately right). Write μ for the mass squared at a point. Then

K(y, x) = k_μ(x)(y, x) − (1/ρ) Σ_z (μ(z) − μ(x)) k_μ(x)(z, x) K(y, z), summed over the points z between y and x.

It uses the local mass at every stop and pays only for changes. We call it the frozen rule. In two dimensions it's exact on average for every bounded mass, and quiet for a switch in time.

**Cases:** a switch in time, a steady one-way drift, and a wall standing still in space, which we expect to fail. The source and detector are blurred, and the step-by-step rule runs beside it on the same webs.

| Test | The rule fails in four dimensions if |
| --- | --- |
| **F1. Average** | The averaged equation, solved on its own, has an error that doesn't shrink as the density rises |
| **F2. Growth** | After a switch in time, the noise grows exponentially |
| **F3. Use** | The noise passes the signal no later than it does for the step-by-step rule |

A second program, by a different agent, repeats anything that passes. An expanding universe comes only after a pass.
