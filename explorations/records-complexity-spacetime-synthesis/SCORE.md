# D223 independent score and publication judgement

OpenAI Codex · 29 December 2026 · Fresh scorer. No specialist has checked these judgements.

## The original question

I scored the [D223 entry](../../registry/directions.toml) from its spark and proposed test before reading the findings. The spark asks whether persistent verification can bridge the gap between a recorded outcome and an inherited geometric comparison. The graph count below did not enter this score.

| [DIRECTIONS criterion](../../DIRECTIONS.md#how-scoring-works) | Score | Reason |
|---|---:|---|
| Importance | 3 | Specialists inferring a causal order from communications could change which instrument records they accept. |
| Tractable | 4 | A matched rival is accessible. A positive experiment must also earn the interpretation of its missing entries. |
| Checkable | 5 | A finite counterexample and equality of the conditional observations under every allowed choice admit short proofs. |
| Data | 2 | A bench test could challenge a receiver model. No identified dataset tests the assignment of an observed front to the background cone. |
| Novel | 3 | Both the order obstruction and hidden routing were already available. The question concerns the intermediate physical restrictions. |
| Fit | 5 | Foundations 11 supplies the exact obstruction and the earlier intervention work supplies the comparison of experimental laws. |
| **Total** | **25/35** | Importance counts twice. A trusted order oracle would still defeat the purpose. |

## Which findings would most change expectations?

This is my ranking of the **increment** over [prior work](PRIOR.md) for specialists who know that work. It measures neither ease of proof nor proximity to unification.

1. **One growing radius already has a sharp entropy cost.** In [EMERGENCE](EMERGENCE.md), take uniform labelled connected simple regular graphs of fixed degree $d\ge3$. Require at least a fixed fraction $\alpha>0$ of centres to reach at most $L$ vertices in $r$ steps. For $\ln L=o(r)$, $r=o(L)$ and $\log_n L\to\gamma<1$, the leading cost in bits is $[\alpha(d/2-1)(1-\gamma)+o(1)]n\log_2 n$. This lets graph model builders price a much weaker demand than uniform polynomial growth at every scale. Overlap cannot evade the bound because removal of small balls in the remainder covers the qualifying centres with only $o(n)$ crossing edges. Connected block chains recover the rate. [The independent count](GRAPH-REVIEW.md) checks both directions. For $j$ disjoint raw archives of the same uniform $k$-bit word, an unrestricted permutation attains certainty at $(j-1)k+\lceil-\log_2 q\rceil$ clean bits when the graph event has probability $q>0$. The counting coefficient carries the interest. [Gour et al., Table III and Lemma 31](https://arxiv.org/pdf/1309.6586) already explain the rank cost. The uniform graph prior, separate readers and unital dynamics matter. The saturating permutation encodes the target. Copying alone can leave every edge untouched.
2. **One internal omission per receiver destroys this particular test.** An arbitrary common closing time at each listener preserves a true prefix if ties stay together. [BLIND](BLIND.md) replaces a programmable filter by a stationary prism and a single angular blind spot per receiver. Even arbitrary payloads and retries then leave an exact flat rival for the binary logs. The useful change to practice is to audit angular coverage before investing in additional copies. Two opposing heads work under [the specified blind-cap model](TWINS.md), provided they share no upstream obstruction. The conclusion concerns worst-case omissions per row. It says nothing about one missing entry in the entire array or the typical rate of accidental failures.
3. **Six positive receptions per listener can replace inferred absences.** The [front test](FRONTS.md) uses 56 strict local separations in a single common burst. Between the two groups of receptions lies a cut giving the [Foundations 11, Theorem 5](../histories-select-geometry/manuscript.tex) comparisons. A forced weak inversion costs at least the local observed gap in residual spread. The bound is sharp, and spread $D$ plus signed reading errors of size $e$ requires a gap strictly greater than $D+2e$ for this guarantee. The [geometry audit](GEOMETRY.md) checks the moving clocks and the attainment construction. This changes what to record, but most of the geometric work was already done. [P42](TESTS.md) checks two designed examples. It supplies no physical resolution or detection guarantee.

**Why the optical example ranks lower.** The [stationary twins](TWINS.md) are the strongest objection to a claim about the background. Their physical principle is familiar from [Thompson and Frauendiener, §III](https://arxiv.org/pdf/1010.1587). With the same travel distance, fixed clocks and conditional instruments, agreement under adaptive policies follows by induction. Independently coupled clocks or carriers change the experiment. No result here forces a spacetime, an arrow of time or gravitational dynamics.

## Research bets under the older rubric

These are retrospective estimates of how attractive the **specific mathematical targets** would have been to pursue, using the named methods but allowing for failure. They are separate from the six registry fields and the ranking above. In [rubric order](../../registry/rubric.toml) the weights are 4, 4, 4, 2, 2, 2, 1, 1. Totals within four points count as tied.

| Target | Payoff | Chance | Kill | Check | Novel | Reach | Failure value | Reuse | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Matching connected count at one radius | 2 | 3 | 4 | 5 | 4 | 3 | 3 | 3 | 66 |
| Flat prism with one omission per row | 1 | 4 | 5 | 5 | 3 | 2 | 3 | 3 | 66 |
| Strict arrival test and sharp delay constant | 2 | 4 | 4 | 5 | 3 | 3 | 3 | 3 | 68 |

The graph score credits the changed hypotheses relative to [Dvořák and Norine, pp. 3–6](https://www.math.mcgill.ca/snorin/papers/besmall.pdf) and [van der Hoorn, Lippner and Mossel, Theorem 1.1](https://arxiv.org/pdf/1904.02212). The former control graph classes by expansion, the latter count triangles. See [the search and its gaps](EMERGENCE.md#search-on-the-final-statement). None of the three bounded mathematical targets trips a cap. In contrast, promoting the rankings to a signature of **background** curvature triggers the impostor gate. The stationary medium passes, so payoff and kill test are at most 2 and the total at most 60. The explicit counterexample settles that unrestricted inference as false, bringing novelty to 1 and the cap to 40. More repetitions cannot reopen it.

## Retrospective exact fixture for the prism

I checked a second right triangular prism with integer arithmetic. All 56 distinct stationary listeners close at time 6 after simultaneous launches at time zero. Exactly 18 of these chosen positions need one blocked direction. The rest need none. This is a finite existence check, with no claim of minimality. The collinearity check excludes coincident directions and listeners on sources. Strict squared distances exclude deadline ties.

```python
from collections import defaultdict
from itertools import combinations, product

sources = [(x, y, z) for z in (-1, 1) for x, y in ((0, 0), (2, 0), (0, 2))]
places = defaultdict(list)
dot = lambda u, v: sum(x*y for x, y in zip(u, v))
for p in product(range(-8, 9), repeat=3):
    rays = [tuple(x-y for x, y in zip(p, a)) for a in sources]
    if any(dot(u,v)**2 == dot(u,u)*dot(v,v) for u,v in combinations(rays, 2)):
        continue
    squared = [dot(u,u) for u in rays]
    if 36 not in squared:
        places[sum(1 << j for j,t in enumerate(squared) if t < 36)].append(p)

used = set()
blocked = 0
for S in range(64):
    if 2 <= S.bit_count() <= 5:
        D = next(d for d in [S] + [S | (1 << j) for j in range(6)] if places[d])
        used.add(places[D].pop())
        blocked += D != S
assert len(used) == 56 and not used.intersection(sources) and blocked == 18
```

## Publication judgement and what remains open

**Worth writing as a focused graph-count paper**, subject to resolving the remaining literature gaps and refereeing the final statement. Lead with the growing-radius, partial-population coefficient and connected constructions. Use the archive cost as an application. The detector pair belongs together as a methods extension to Foundations 11. I would hold a separate physics paper until a concrete field and receiver model gives an independently testable delay or coverage bound at useful power. No unification paper is justified. Can a local update with no preference for small balls approach the graph cost? Can a detector bound the delay of the relevant front without assuming which cone it follows?
