# Must every small universe without supersymmetry fall apart?

**[Q0182](../../OPEN-PROBLEMS.md) and part of [Q0150](../../OPEN-PROBLEMS.md) · Started 28 December 2026 · Part 1 done and audited, part 2 parked.**

**Start with [the independent audit of 30 December 2026](independent-audit/README.md).** It confirms the main result, gives a second proof, and says what we know about the bubble's wall.

String theory and its cousin M-theory have solutions with a negative vacuum energy and no supersymmetry. A well-known conjecture (Ooguri and Vafa, [1610.01533](https://arxiv.org/abs/1610.01533)) says that all of them decay. If it's right, it limits how our own universe can come out of string theory. If one solution survives every test, the conjecture is in trouble.

**What it feeds:** which universes quantum gravity allows. Our universe has no visible supersymmetry, so this matters beyond string theory's own models.

## Where it began

[A scout](../open-problems/screen-2/B.md) ran a check that the authors of [2610.08939](https://arxiv.org/abs/2610.08939) had left undone: do the hidden dimensions in their "flag space" solutions have a vibration that grows? It found one at all 387 points tried. **Nobody has checked this yet.**

## Part 1: is the scout right?

Written on 28 December 2026, before any check began.

| Test | The claim dies if |
| --- | --- |
| **U1. The symmetric point** | A blind agent, given only the question, finds no transverse primitive (1,1)-form on the flag space with Laplacian eigenvalue between 2c² and 6c², the window in [0810.2707](https://arxiv.org/abs/0810.2707) |
| **U2. The rest of the family** | The same agent's own equations put every mode at or above −4 at either dark bubble point, p1 or p2 |
| **U3. The list** | There's another symmetric six-dimensional space that carries the flux, and it's stable. Then "only CP3 is left" is false |
| **U4. Already known** | A paper or record has the flag-space answer already |

### Results so far

| Test | Result |
| --- | --- |
| **U1** | **Passed.** NUMERICAL. A [blind agent](checks/blind.md) gets the same eigenvalue, (9 − √33)c², and the same mass, −4.4674 |
| **U2** | **Passed.** NUMERICAL. The lowest modes found are −6.251 at p1 and −7.200 at p2, and the 8 is below −4.45 at all 46 points it tried. It wrote its own equations and froze its answers before it saw ours. Both calculations fix the gauge the same way, so they aren't fully independent |
| **U3** | **Failed.** "Only CP3 is left" is FALSE. [The referee](checks/referee-1.md) found two families with a flat torus that sit exactly on the bound. The list is complete only for simply connected spaces |
| **U4** | The symmetric point is partly known. We found no earlier answer for the rest of the family. See below |

**What stands now**

- **Every solution in the flag family has a growing vibration. PROVED, with computer algebra.** There's always a mode below −4.45, and the closest approach is −4.45275812 (exact to eight decimals since [the audit](independent-audit/README.md)). [A second referee](checks/referee-2.md) replaced the fitted formula with an exact symbolic one and closed the gap. All 15 masses match the blind agent's code at 30 points. It isn't a hand proof: the key determinant has 35,460 terms.
- **The eigenvalue at the symmetric point is exactly 9 − √33**, so the mass is 30 − 6√33. PROVED with computer algebra, two ways. At s = (4,4) the mass is exactly 40 − 8√33.
- **The October paper's own conclusions near p1 and p2 stand.** Its three uniform modes leave out a fourth, but no sign changes.
- **Dividing the space by a symmetry doesn't rescue it.** Only a few such divisions are allowed, and every one stays unstable (NUMERICAL).
- **CP3 passes the vibration test exactly on the bound, but it's already known to decay** through a bubble ([1703.03105](https://arxiv.org/abs/1703.03105)).
- **Not settled:** how the two torus solutions decay, if they do. With the bubble's wall there's only [a conditional answer](independent-audit/WALL.md).

## What the search changed

**28 December 2026.** [A full search by a separate agent](PRIOR-WORK.md) made this smaller. It didn't check the maths.

- **Survivors of the vibration test are already in print in type IIA**, on the six-dimensional sphere. One passed the vibration and brane tests, and then a bubble was found that destroys it. So surviving our tests wouldn't put the conjecture in trouble by itself.
- **The scout's window for the flag space in type IIA was published in 2010** ([1001.0003](https://arxiv.org/abs/1001.0003), eq. 4.4). KNOWN.
- **The number behind the quadric's instability is published** ([math/0404165](https://arxiv.org/abs/math/0404165)). We found nobody who had applied it to this question.
- **The symmetric flag point may follow from a 1999 spectrum** ([hep-th/9909137](https://arxiv.org/abs/hep-th/9909137)). Someone has to check that the right vibration is in it.
- **What's left in part 1:** the family with unequal fluxes, which is the one the dark bubble papers use. We found no earlier answer.

## Part 2: how far does stability reach in type IIA string theory?

Narrowed on 28 December 2026, after the search and before any new calculation. It only starts if U1 and U2 pass, and only if it still looks better than our other work.

- **The question:** for AdS4 solutions on the quadric and on CP3, how far from the point z = −1/3 does every vibration stay at or above the bound of −9/4? CP3 is expected to be stable close to that point, because stability there is inherited from supersymmetry. The quadric is the more interesting case, because the searcher knows of no bubble that destroys it.
- **What counts as surviving:** every mode, for every representation, not just the kinds that are easy to compute.

**Parked on 28 December 2026.** The search showed that survivors are already in print, so another one wouldn't change much. What would bring us back: a bubble or brane decay that might apply to the quadric, or someone asking for its full spectrum.

## Outcome

Written up as [Gravity 36](../../papers/gravity/gravity-36/README.md). Results R366 to R368, find N201. It's a useful step for people who work on these models. It hasn't met the project's bar.
