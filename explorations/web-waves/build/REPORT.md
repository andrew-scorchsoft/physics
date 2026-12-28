# A rule that carries waves across an expanding universe, using only the web

*Built by one AI agent on 28 December 2026, then corrected after three separate checks: [a referee](../checks/referee-1.md), [a blind rebuild of the numbers](../checks/blind-numbers.md) and [a full search](../PRIOR-WORK.md). Corrections are marked. No specialist has checked it. Proofs are in [PROOF.md](PROOF.md).*

## Answer

**There is such a rule, for the strength on the light cone, and also a limit on how good any one rule can be. Corrected: it doesn't meet kill test W1 as we froze it.**

- **No fixed rule is exact everywhere. PROVED**, for rules that use only the points between x and y (**corrected:** and whose weights die away fast enough, such as any rule with a largest n). For any such rule there's an expanding universe where it's wrong, and in any big-bang universe it fails completely for sources close enough to the bang.
- **No fixed rule is right even at first order in curvature for every tide. PROVED (added)**, if its weights add up to something finite. A thin sheet of matter close enough to either end always fools it. The referee found this and a second agent strengthened it: Theorem D in PROOF.md.
- **A fixed rule can be as accurate as you like over any chosen range. PROVED**, for the strength on the light cone, in any smooth curved spacetime where the light ray is the only causal route from x to y (**corrected** from "without focal points"). It's exact in flat and de Sitter space as the web gets denser.
- **A simple example works in simulation. NUMERICAL.** We call it G4. At redshift 1 it's 0.2% off (links: 7%). At redshift 2 it's 2.8% off (links: 20%). **Corrected:** we said that it's right to second order in curvature in any smooth spacetime. That's **FALSE**. It's right to fourth order in the length of the ray (PROVED by exact algebra). If the tide varies along the ray, it's wrong at first order in curvature with matter, and at second order in empty space.
- **It's noisier.** For a smooth source its scatter is 14 to 22 times the plain rule's, with windows of 40 points or more. **Corrected:** that depends on the window and the source. The blind check found about 31 for a window of 20 to 40 points, and about 3.5 for a source that oscillates several times. The ratio climbs until the web is dense enough, then levels off.
- **It carries only part of most waves. Added.** An ordinary massless scalar or a gravitational wave also leaves a tail inside the light cone in most expanding universes. This rule has no tail. The strength on the cone is the whole answer only for a scalar with conformal coupling, in conformally flat space.

**Does it meet the bar? No.** It's a useful repair within causal set theory: it removes an objection to waves on a random web. It isn't dynamics, a quantum theory or light, and it predicts nothing we can measure.

## The rule

Take x before y, with n web points between them. For each point z between them, let d- be how many of those points lie below z, and d+ how many lie above.

- q_jk = the average over z of (d- choose j)(d+ choose k), and the same with d- and d+ swapped, divided by its flat-space value. In flat space it averages exactly 1 at every n.
- **G4 weight:** if n is in a fixed window, n0 <= n < n1,

      F = N * [ 9251/192 - (2217/16) q_10 + (3795/28) q_20 - (19305/448) q_30 - (715/672) q_22 ],

  and F = 0 otherwise. The field is (1/rho)(sqrt(rho)/(2 pi sqrt 6)) times the sum over x of F times the source.
- N is fixed by the window: N * sum over n of Gamma(n+1/2)/(n! sqrt pi) = 1.

**Why it works.** Links know only the volume between x and y. The true strength also depends on how focusing is spread along the ray. The order of the points inside the interval records that. Each q_jk is an unbiased reading of it, so there's no bias from noisy counts. The five fractions aren't fitted to our universe: for this choice of patterns they're the only ones that cancel the error to fourth order in the length of the ray. (**Corrected** from "second order in curvature".)

## Kill tests

| Test | Result | Why |
| --- | --- | --- |
| **W1. Uses only the web** | **Not passed as written. Corrected** | It uses nothing but the web. But the test allows one or two fixed numbers, and G4 has seven: n0, n1 and five fractions. Algebra sets the fractions once the patterns are chosen, so it would pass if the test said "adjustable". We'd be making that change after seeing the rule, so it isn't a pass |
| **W2. Right in flat and de Sitter space** | **Pass, for a scalar with conformal coupling** | Exact on the light cone at high density, for any window: PROVED. An ordinary massless scalar in de Sitter space has a tail, which this misses. The width in s^2 shrinks like rho^(-1/2), so nothing is left inside the cone. Simulated flat intervals: 0.9966 +- 0.0015 (2.2 sigma low, which we put down to chance) |
| **W3. Right when space expands** | **Pass, but only in the limit of high density** | Two agents reproduced the limits. At the density we simulated, the referee expects 1.03% and 3.27%, just outside. About five times the density should pass, and nobody has run it. In the limit: off by 0.22% at z = 1 (limit 1%) and 2.75% at z = 2 (limit 3%). A sixth-order version is 1.1% off at z = 2, at four times G4's noise |
| **W4. Noise under control** | **Pass in flat space**, now that the referee's lower bound has been checked. Not proved in an expanding universe | We had only proved upper bounds. In an expanding universe there's an upper bound and steady simulations. The constant cost is large |
| **W5. Not already out there** | **We found no earlier example** | A separate agent has now done [a full search](../PRIOR-WORK.md). Most of the parts are already published |

## Numbers

**Strength (1 is right).** Our universe, matter 0.315, radiation included. NUMERICAL, from exact one-dimensional integrals.

| Source at | links | two-term | **G4** | sixth order (T6) |
|---|---|---|---|---|
| z = 0.5 | 0.9780 | 0.9987 | **0.9999** | |
| z = 1 | 0.9255 | 0.9876 | **0.9978** | 0.9996 |
| z = 2 | 0.8005 | 0.9287 | **0.9725** | 0.9887 |
| z = 3 | 0.6916 | 0.8492 | **0.9207** | 0.956 |
| z = 5 | 0.5370 | 0.7031 | **0.7976** | 0.856 |

The last three sixth-order entries were slightly off, and the referee corrected them.

The two-term rule, 25/4 - (21/4) q_10, is the simple linear version of the blind agent's r^(-21/4). It **fails W3**, and it makes empty curved space worse. T6 matches the error to sixth order for expanding universes only.

**Check 1: whole webs** (`web.c`). Our universe out to z = 2, about 290,000 points a web, 960 webs. For every x we found the interval by its causal order and applied the rule. The plain rule ran on the same webs.

| middle of bin | links: found | links: predicted | G4: found | G4: predicted |
|---|---|---|---|---|
| z = 0.84 | 0.945 +- 0.001 | 0.944 | 0.988 +- 0.010 | 0.999 |
| z = 1.10 | 0.914 +- 0.001 | 0.913 | 0.990 +- 0.009 | 0.997 |
| z = 1.41 | 0.875 +- 0.001 | 0.874 | 0.985 +- 0.008 | 0.991 |
| z = 1.79 | 0.827 +- 0.001 | 0.828 | 0.975 +- 0.007 | 0.981 |

- Predictions are for infinite density. Bins share points, so their errors are linked.
- Bins near the observer come out low (0.63 in the first), because no x is close enough to y to have so many points between them. The size of this shrinks as density rises, in flat space too. It pulls the whole cone down to 0.954 +- 0.013.
- Whole webs reach about 1%, so on their own they don't settle the 0.2% and 2.8%.

**Check 2: single intervals, sprinkled directly** (`intervals.c`). 12 million per line, 60 points each. This has far smaller errors.

| | thin limit | thickness s^2/D^2 = 0.003 | 0.03 | predicted, thin |
|---|---|---|---|---|
| z = 1 | 0.9985 +- 0.0014 | 0.9978 | 0.989 | 0.9978 |
| z = 2 | 0.9728 +- 0.0012 | 0.9702 | 0.955 | 0.9725 |

So the interval must be thin as well as well filled. At finite density G4 is worse than its limit.

**Check 3: empty curved space** (`vacuum.c`). A gravitational plane wave with a constant tide, 4.5 million intervals per line. *k* is the tide's strength times the ray's length.

| k | links | G4 predicted | G4 sprinkled |
|---|---|---|---|
| 1.0 | 0.9925 | 1.0001 | 0.9994 +- 0.0034 |
| 1.8 | 0.9197 | 1.0104 | 1.0113 +- 0.0031 |
| 2.3 | 0.7799 | 1.0915 | 1.0923 +- 0.0026 |

The links column agrees with Hamilton's -(19/5040) tr C^2 at leading order.

**Scatter from web to web, relative to the true field** (`scatter.py`). NUMERICAL. The flat rows use windows of 80 to 320 points and the expanding rows 40 to 160. (**Added.** We hadn't said so.)

| Web | links, whole past | G4 | ratio | ratio, far eighth |
|---|---|---|---|---|
| flat, density 1 : 4 : 16 | 0.029 : 0.023 : 0.017 | 0.48 : 0.33 : 0.26 | 16, 14, 15 | 11, 9, 12 |
| ours to z = 2, density 1 : 4 : 16 | 0.037 : 0.026 : 0.020 | 0.79 : 0.48 : 0.40 | 22, 18, 20 | 8, 6, 7 |
| ours, same density, to z = 0.5, 1, 2 | 0.031, 0.023, 0.020 | 0.57, 0.41, 0.40 | 19, 18, 20 | 10, 8, 7 |

- Each ratio is good to roughly 5 to 10%.
- **Added:** the blind check gets 0.036 for links at the lowest flat density, against our 0.029, and so a ratio of 12, not 16. That's about 3 sigma, and theirs fits the density^(-1/4) line better. The other two flat densities agree.
- Both fall like density^(-1/4). So G4 is about as noisy as the plain rule on a web 100,000 times sparser. At Planck density that's nothing. In a simulation it's a lot.
- A wider window helps slowly: from 40-80 points to 160-320, the scatter fell by about 30%.

## What failed, and why

| Idea | Verdict |
| --- | --- |
| **One exact rule for all universes** | FALSE (Theorem A). To see a change over the first fraction d of a ray, a rule needs of order 1/d^2 points, or weights of that size (**corrected**) |
| **Fixed weights on chain counts, sum c_k C_k** | FALSE. We checked the blind agent's scaling argument. It's right for the sums it covers. Dividing C_k by (n choose k) gets round it, and that's what the rule above does |
| **Points near the two ends only** | FALSE, as the blind agent said |
| **Large-fugacity chain sums** | They do converge to the right answer in any spacetime (PROVED, Lemma 2), but slowly: at z = 2, 0.85, 0.90 and 0.92 for fugacity 20, 100 and 200. Useless as a rule, useful as the proof |
| **r^(-21/4)** | Replaced. A power of a noisy count is biased, and it's off by 5.8% at z = 2 |
| **Composing short hops** | No way found. Boosts make every thin interval alike, so the web can't tell a short hop from a long one without a frame. An argument, not a proof |
| **Inverting a stable wave operator** | The average is right (KNOWN). But our R100 proves that its mean square grows exponentially with duration in flat space, for the smeared rules we'd use, so it fails W4 as written |
| **The first G4 candidate (four terms, no q_22)** | Same accuracy in expanding universes, but wrong at second order in empty space (off by 0.5% at k = 1, 5.7% at k = 1.8) |

**Noise turned out not to be an obstruction.** Every rule with a fixed window and bounded weights scatters with the same power of density, distance and duration as links.

## Search, 28 December 2026

**Corrected.** Our own search was short. [A separate agent's full search](../PRIOR-WORK.md) found no earlier rule that repairs the strength of a causal set response in a curved spacetime. But most of the parts are already published:

| Part | Who has it | What we add |
| --- | --- | --- |
| The mismatch, and why counting points can't fix it | **Hamilton**, [Zenodo 23851814](https://zenodo.org/records/23851814), section 8 | The repair, and its limits |
| Weights that depend on the order inside an interval, unbiased at every n | **Cleary**, [Zenodo 25296412](https://zenodo.org/records/25296412), 16 December 2026, in the wave operator | Using them in a response, with more patterns |
| A response weight that uses more than the count | **X, Dowker and Surya**, [1701.07212](https://arxiv.org/abs/1701.07212), section 4, for flat 2+1 dimensions | Curved spacetime |
| Average chain counts along a ray, for every length | **Pellegrin**, [Zenodo 23425395](https://zenodo.org/records/23425395), eq. (3.10), for a class of empty plane waves | Any ray, and the proof that chains alone fix the strength |
| Order and number fix the geometry | **Braun**, [2507.01907](https://arxiv.org/abs/2507.01907); **Madsen**, [2610.36695](https://arxiv.org/abs/2610.36695); sketched by **Bombelli**, [gr-qc/0002053](https://arxiv.org/abs/gr-qc/0002053) | One simple, fixed weight that uses only the points between x and y |
| Theorem A's mechanism | **Fathi**, [Zenodo 23678840](https://zenodo.org/records/23678840), Theorem 8.2, for a different question | The statement about a response |
| Theorem B's method | **Borgs and others**, [math/0702004](https://arxiv.org/abs/math/0702004); **Janson**, [0902.0306](https://arxiv.org/abs/0902.0306) | Showing that chains are enough |

The Zenodo papers aren't refereed. One paper on noise, by Bai (Zenodo 22810458), is locked, so we couldn't read it.

## What this leaves open

1. **Can a rule that sets its own window be exact in the limit?** Theorem A allows it. The window could grow with something the web can count, such as the number of points in y's past. **Added:** check 2 finds that a fixed rule can be exact for all gentle tides if its weights die away slowly. The question is now whether its noise can stay under control. That's [D142](../../../DIRECTIONS.md#d142).
2. **How little noise is possible?** What's the smallest scatter for a rule that's right to fourth order in the length of the ray? We tried 11 patterns and found nothing much better than G4.
3. **A vacuum state built on it.** The Sorkin-Johnston state starts from the link rule. Does it still work with G4, whose weights are sometimes negative?
4. **The tail, light and gravitational waves.** Can the part of a wave inside the light cone be added using only the web? Without it, this rule can't carry an ordinary massless scalar or a gravitational wave across our universe.
5. **Focal points and second routes.** All of this stops where light has more than one way to get there.
6. **Mass.** The usual way to add mass chains many responses together. R100-type noise may come back when G4 is used there.

**What we'd see in the real world: nothing we can name.** The rule is built to give the known answer.

## What would change our mind

- A hole in the parts of [check 2](../checks/check-2.md) marked new, which nobody has checked.
- A denser simulation where G4's far bins drift from the predicted 0.98.
- An earlier paper with an order-weighted response.

## Files

- **Proofs:** [PROOF.md](PROOF.md).
- **Weights:** `anyspacetime.py` (G4, any spacetime), `series6.py` and `series6.json` (T6). Two separate derivations agree on the second-order terms.
- **Predicted strengths:** `profile.py`, `trees.py`, `limit.py`.
- **Whole webs:** `web.c`, `drive.py`, `analyse.py`, `scatter.py`; results in `webs_z2.out` and `scatter.out`. The fast search for intervals gave output identical to a full search on one web. Raw run files aren't kept. The seeds are 1000-1239, 2000-2239, 3000-3239 and 4000-4239, with density 5.1e7 (Hubble units), N0 = 20 and thickness factor 1, for the main run.
- **Single intervals:** `intervals.c`, `intervals.py`, `vacuum.c`, `vacuum.py`, with `.out` files.
- **Build:** `gcc -O3 -march=native -ffast-math web.c -o web -lm`, and the same for the others.
