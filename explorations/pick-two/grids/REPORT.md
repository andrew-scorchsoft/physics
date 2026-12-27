# Can Leuenberger's grids break "pick two"?

26 December 2026. One agent, no referee, no literature search beyond the papers named. Proofs: `PROOFS.md`. Source: arXiv:2110.03388.

**Short answer.** Claim A survives. Claim B's core is true for exact symmetry, but its wording has four faults. It's false if "Lorentz symmetry" means large-scale distances, which is what this paper tests.

## What the paper says

- **Valence:** nothing about a bound. One grid has seven links out per vertex.
- **Growth or density of events:** nothing.
- **"(3+1)-dimensionality"** means "One temporal and three spatial dimensions", judged by path lengths, not by counting events.
- Theorem 3.2 says the frames fill the whole Lorentz group. FALSE: they're countable.

## The rebuild

It reproduces the sharing rules, the 7 and 37 grids, "just two" steps to a shared vertex, and all three speed-of-light figures (8.84e-23, 4.15e-39, 6.42e-13 m/s).

## What we found

M_n has N = (3·5^n − 1)/2 grids.

| Finding | Status |
|---|---|
| Events per unit volume: (3N+1)/8, growing like 5^n. Brute force agrees to n = 3 | PROVED |
| Links out per event, averaged over M_n, stay below 28/3 | PROVED |
| The origin is on every grid: valence 14N, infinite in M_∞ | PROVED |
| A random root-grid event is on (3/2)^k depth-k grids on average, so infinitely many in total | PROVED |
| Shifting where grids meet can't give M_∞ bounded valence | PROVED |
| At least (3·5^(r−2) − 1)/2 events lie within r ≤ n+2 steps of a root event | PROVED |
| For fixed n, growth settles to at most r^4 | PROVED |

## Claim A

PROVED for any spread that can be normalised. On M_n (n ≤ 6), averaged over the six grid directions, the change is at least 0.667, against a limit of 0.333. M_∞ has no average spread.

## Claim B

**True (PROVED).** If every event has finitely many causal links, and the exact symmetries fix no frame, light ray or pair of light rays, events within r steps grow exponentially.

**Wrong:**

1. **The causal-set pair fails its own test.** Infinitely many links means infinitely many events within one step. Use "finitely many events per region" instead.
2. **"One frame or one light-ray direction" is FALSE.** Symmetries can swap two light rays.
3. **M_∞ is the wrong third example,** as its valence isn't finite. A Cayley graph works: ours has valence exactly 10 and only causal links.
4. **Infinite events per region needs translations.** With them it's PROVED. Without them, a network on integer points has finite valence, finitely many events per region and a discrete Lorentz group about one event.

**The big gap.** Take one grid and add ever sparser bundles of straight worldlines in ever more directions. Average valence is finite and growth is about r^4, yet longest paths tend to exact Minkowski proper time in every direction (PROVED). With 4,687 directions, explicit paths reached at least 93.5% of proper time in 12 test directions (NUMERICAL). Local links still pick a frame.

## Discrete Poincaré group

Z^4 ⋊ SO(3,1;Z) is finitely generated, so valence is finite. Growth is exponential (KNOWN). On lattice points, infinitely many vertices share each point. A related group gave 128,495 vertices within 8 steps, 432 at the origin.

## Prior work

Partly KNOWN: Bombelli, Henson and Sorkin (gr-qc/0605006, abstract) say a sprinkling can't be given a finite-valency graph consistently with Lorentz invariance.

## Suggested Claim B

No network has all of: finitely many causal links per event, finitely many events per region, and exact symmetry under four independent translations plus Lorentz maps that fix no frame, light ray or pair of light rays.
