# Can a random spacetime carry a wave whose mass changes from place to place?

**[D17](../../DIRECTIONS.md#d17) · Started 28 December 2026 · In progress**

**What it feeds:** whether ordinary matter can live on a causal set (a spacetime made of random points and their order of cause and effect). Particles get their mass from a background field, the Higgs field, and nobody has a quiet rule for a background that changes.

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

## The one follow-up: four dimensions

Written on 28 December 2026, after [the judge's report](judge/REPORT.md) and before any run in four dimensions.

**The rule.** Let k_m be the rule for one constant mass (in four dimensions, Gravity 13's K_m, which is only approximately right). Write μ for the mass squared at a point. Then

K(y, x) = k_μ(x)(y, x) − (1/ρ) Σ_z (μ(z) − μ(x)) k_μ(x)(z, x) K(y, z), summed over the points z between y and x.

It uses the local mass at every stop and pays only for changes. We call it the frozen rule. In two dimensions it's exact on average for every bounded mass, and quiet for a change in time.

**Cases:** a switch in time, a steady one-way drift, and a wall standing still in space, which we expect to fail. The source and detector are blurred, and the step-by-step rule runs beside it on the same webs.

| Test | The rule fails in four dimensions if |
| --- | --- |
| **F1. Average** | The averaged equation, solved on its own, has an error that doesn't shrink as the density rises |
| **F2. Growth** | After a switch in time, the noise grows exponentially |
| **F3. Use** | The noise passes the signal no later than it does for the step-by-step rule |

A second program, by a different agent, repeats anything that passes. An expanding universe comes only after a pass.
