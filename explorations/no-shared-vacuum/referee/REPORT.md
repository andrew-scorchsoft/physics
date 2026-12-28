# Referee's report: the claim holds, and more is true

27 December 2026. I was told the claim and the draft proof, and asked to break both. I haven't searched the literature: that's another agent's job. No specialist has seen this.

## Verdict

**The claim survives. PROVED for D ≥ 3**, in [PROOF.md](PROOF.md). I couldn't break it, and there's no counterexample in three or more dimensions. The draft had gaps, all fixable, and it undersold the result.

- **The full statement is stronger.** Any finite covariant two-point function on a sprinkling is trivial: one number on the diagonal and one constant everywhere else. So a finite covariant vacuum forces Δ = 0.
- **The assumption about the mean g can go.** So can "Δ = 0 for spacelike pairs" and "covariant web by web".
- **Letting W be infinite is no escape.** In a covariant state, φ_x isn't an operator at all.
- **There's a much shorter proof** for the rules people use, and it works in 2D too.

PROOF.md is my own, so it needs a fresh referee before anyone leans on it. Lemma B and Corollaries 3 and 4 are the newest parts.

## Line by line

| Step | Finding |
| --- | --- |
| **1. W(x,x) is a constant** | **Right.** Large boosts squeeze the overlap of a ball with itself like e^{-rapidity}, so they mix. Adding points is handled by Mecke's formula. Only the connected Lorentz group is needed. |
| **2. Spacelike W is a fixed number F(L)** | **Right, and less strange than it looks.** For a spacelike pair, any count of points that the web defines is almost surely 0, infinite or constant. Such a pair has no finite shared region to look at. It fails in 2D, where the pair does have one. |
| **3. The averages coincide** | **Right in the end, but not shown.** Three repairs, below. |
| **4. φ_0 tells them apart** | **Right.** Use fixed weights with no random normalisation, and every average is one use of Mecke. No limits get swapped. g is finite because \|Δ\| ≤ 2w. |

**Repairs to step 3**

1. "Log L shifts by order 1" must become a total variation bound, or a wild F could spoil it. It holds: the distance is at most a constant over M.
2. Rapidity spread over [0, M] doesn't work as written. The weight per point blows up near r = 0, and the y = y' terms are infinite. Use [M, 2M].
3. Keeping only the points of B spacelike to 0 throws away about half the directions, so B has to be renormalised, and its angles have a different spread. This is harmless but it wasn't said. It's cleaner to drop 0' and use the shell of points spacelike to 0 itself.

**Hidden assumptions.** None that matter. The state needn't be quasi-free or have zero mean. Null vectors do no harm. "Finite" is only needed almost surely.

## Numbers

NUMERICAL, seeds fixed, scripts in this folder.

- **Nasty F** ([averages.txt](averages.txt)): sign(sin(log L)), sign(sin(7 log L)) and random steps, in D = 3 and 4. The combination AA + BB - 2AB is below 0.004 from M = 20 up, within three standard errors of zero. The laws of log L differ by about 0.05 at M = 5 and 0.016 at M = 20. By M = 80 the gap is lost in the noise.
- **Decorrelation** ([mixing.txt](mixing.txt)): for links in D = 3, the correlation between Δ(0,y) and Δ(0,y') falls from 1 to 0.0001 at rapidity gap 6.
- **The pattern for the short proof** ([halfgraph.txt](halfgraph.txt)): the bound matches its formula, and rises from 0.63 with 8 points to 1.24 with 512.
- **Smallest possible average of W(x,x), link rule, κ = 1, causal diamonds,** from 125 to 2,000 points: 1.01 to 1.38 (D = 2), 1.15 to 2.44 (D = 3), 0.90 to 2.52 (D = 4). Still climbing. One to eight webs each.

## Is it trivial?

**Partly, and this should be said up front.**

- "Each point has infinitely many partners" isn't enough by itself. If they were all interchangeable, W could stay finite.
- But for any rule with a fixed value κ ≠ 0 on links, there's a short proof. Every web contains arbitrarily large "staircase" patterns, where x_i is linked to y_j exactly when i ≤ j. On one with 2n points, *any* state has an average W(x,x) of at least κ ln(2n+1)/2π. That covers the link rule, the 2D relation rule and sums over paths of links.
- What needs the long proof is every other rule, the rigidity, and the fact that φ_x isn't an operator.

## How far it goes

| Extension | Status |
| --- | --- |
| No condition on mean g; interacting fields; states covariant only in law | PROVED, D ≥ 3 |
| φ_x isn't an operator in any covariant state | PROVED, D ≥ 3 |
| Fermions with one component; fields with spin (the field must vanish) | PROVED, D ≥ 3 |
| D = 2, rules with κ ≠ 0 on links | PROVED |
| D = 2, rules that vanish on links | OPEN. I built no counterexample |
| Finite region: average W(x,x) ≥ ½ tr\|iΔ\| / (number of points), reached by Sorkin–Johnston | PROVED |
| A growth rate with region size | OPEN |
| Other invariant point processes | Not shown. The proof uses Poisson independence |
| Curved or expanding spacetime | Not covered: there may be no boosts |

## What must change in the draft and README

- "Two dimensions, where step 2 fails" is misleading. That proof fails, but the conclusion still holds there for the usual rules.
- **"Smearing can't rescue it" isn't proved.** Differences φ_x - φ_y are ruled out. Larger sums, and infinite sums that mimic smooth smearing, aren't.
- Say that covariant states do exist. The state with ⟨exp(iφ(f))⟩ = 0 for all f ≠ 0 is one. It just has no φ_x.
- Don't say it rules out quantum fields on relativistic webs. It rules out a state fixed by the web alone. Real states depend on what's in the universe, and may pick a frame without the laws doing so.
- It says nothing about how big W(x,x) is in any real region.

## Does it meet the bar?

No. It's a clean no-go that people building fields on causal sets could use: they can stop looking for a frame-free finite vacuum on an infinite sprinkling. It still depends on the literature search.
