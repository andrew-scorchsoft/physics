# A rule that carries waves across an expanding universe, using only the web

*One AI agent, 28 December 2026. No second agent and no specialist has checked this. Proofs are in [PROOF.md](PROOF.md).*

## Answer

**Not killed. There is such a rule, and also a limit on how good any one rule can be.**

- **No fixed rule is exact everywhere. PROVED**, for rules that use only the points between x and y (and whose weights don't grow too fast). For any such rule there's an expanding universe where it's wrong, and in any big-bang universe it fails completely for sources close enough to the bang.
- **A fixed rule can be as accurate as you like over any chosen range. PROVED**, in any smooth curved spacetime without focal points, not just expanding ones. It's exact in flat and de Sitter space.
- **A simple example works in simulation. NUMERICAL.** We call it G4. At redshift 1 it's 0.2% off (links: 7%). At redshift 2 it's 2.8% off (links: 20%). It's also right to second order in curvature in **any** smooth spacetime, including empty ones (PROVED by exact algebra).
- **It's noisier.** Its scatter is 14 to 22 times the plain rule's, but that ratio doesn't grow with density, distance or duration (PROVED in flat space as density grows, with the ratio measured).

**Does it meet the bar? No.** It's a useful repair within causal set theory: it removes an objection to waves on a random web. It isn't dynamics, a quantum theory or light, and it predicts nothing we can measure.

## The rule

Take x before y, with n web points between them. For each point z between them, let d- be how many of those points lie below z, and d+ how many lie above.

- q_jk = the average over z of (d- choose j)(d+ choose k), and the same with d- and d+ swapped, divided by its flat-space value. In flat space it averages exactly 1 at every n.
- **G4 weight:** if n is in a fixed window, n0 <= n < n1,

      F = N * [ 9251/192 - (2217/16) q_10 + (3795/28) q_20 - (19305/448) q_30 - (715/672) q_22 ],

  and F = 0 otherwise. The field is (1/rho)(sqrt(rho)/(2 pi sqrt 6)) times the sum over x of F times the source.
- N is fixed by the window: N * sum over n of Gamma(n+1/2)/(n! sqrt pi) = 1.

**Why it works.** Links know only the volume between x and y. The true strength also depends on how focusing is spread along the ray. The order of the points inside the interval records that. Each q_jk is an unbiased reading of it, so there's no bias from noisy counts. The five fractions aren't fitted to our universe: for this choice of patterns they're the only ones that cancel the error to second order in curvature.

## Kill tests

| Test | Result | Why |
| --- | --- | --- |
| **W1. Uses only the web** | **Pass, on our reading** | Two free numbers, n0 and n1. The five fractions follow from the algebra, as in the standard causal set wave operator, but we chose which patterns to use, partly for low noise. A strict reader who counts them as five more numbers would fail it |
| **W2. Right in flat and de Sitter space** | **Pass** | Exact on the light cone at high density, for any window: PROVED. The width in s^2 shrinks like rho^(-1/2), so nothing is left inside the cone. Simulated flat intervals: 0.9966 +- 0.0015 (2.2 sigma low, which we put down to chance) |
| **W3. Right when space expands** | **Pass. The margin at redshift 2 is thin** | Off by 0.22% at z = 1 (limit 1%) and 2.75% at z = 2 (limit 3%). A sixth-order version is 1.1% off at z = 2, at four times G4's noise |
| **W4. Noise under control** | **Pass as written** | Same power of density, distance and duration as links. PROVED upper bound and limit in flat space; measured ratio is steady. The constant cost is large |
| **W5. Not already out there** | **We found no earlier example** | Search below. The closest pieces are credited |

## Numbers

**Strength (1 is right).** Our universe, matter 0.315, radiation included. NUMERICAL, from exact one-dimensional integrals.

| Source at | links | two-term | **G4** | sixth order (T6) |
|---|---|---|---|---|
| z = 0.5 | 0.9780 | 0.9987 | **0.9999** | |
| z = 1 | 0.9255 | 0.9876 | **0.9978** | 0.9996 |
| z = 2 | 0.8005 | 0.9287 | **0.9725** | 0.9890 |
| z = 3 | 0.6916 | 0.8492 | **0.9207** | 0.957 |
| z = 5 | 0.5370 | 0.7031 | **0.7976** | 0.859 |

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

**Scatter from web to web, relative to the true field** (`scatter.py`). NUMERICAL.

| Web | links, whole past | G4 | ratio | ratio, far eighth |
|---|---|---|---|---|
| flat, density 1 : 4 : 16 | 0.029 : 0.023 : 0.017 | 0.48 : 0.33 : 0.26 | 16, 14, 15 | 11, 9, 12 |
| ours to z = 2, density 1 : 4 : 16 | 0.037 : 0.026 : 0.020 | 0.79 : 0.48 : 0.40 | 22, 18, 20 | 8, 6, 7 |
| ours, same density, to z = 0.5, 1, 2 | 0.031, 0.023, 0.020 | 0.57, 0.41, 0.40 | 19, 18, 20 | 10, 8, 7 |

- Each ratio is good to roughly 5 to 10%.
- Both fall like density^(-1/4). So G4 is about as noisy as the plain rule on a web 100,000 times sparser. At Planck density that's nothing. In a simulation it's a lot.
- A wider window helps slowly: from 40-80 points to 160-320, the scatter fell by about 30%.

## What failed, and why

| Idea | Verdict |
| --- | --- |
| **One exact rule for all universes** | FALSE (Theorem A). To see a change over the first fraction d of a ray, a rule needs of order 1/d^2 points |
| **Fixed weights on chain counts, sum c_k C_k** | FALSE. We checked the blind agent's scaling argument. It's right for the sums it covers. Dividing C_k by (n choose k) gets round it, and that's what the rule above does |
| **Points near the two ends only** | FALSE, as the blind agent said |
| **Large-fugacity chain sums** | They do converge to the right answer in any spacetime (PROVED, Lemma 2), but slowly: at z = 2, 0.85, 0.90 and 0.92 for fugacity 20, 100 and 200. Useless as a rule, useful as the proof |
| **r^(-21/4)** | Replaced. A power of a noisy count is biased, and it's off by 5.8% at z = 2 |
| **Composing short hops** | No way found. Boosts make every thin interval alike, so the web can't tell a short hop from a long one without a frame. An argument, not a proof |
| **Inverting a stable wave operator** | The average is right (KNOWN). But our R100 proves that its mean square grows exponentially with duration in flat space, for the smeared rules we'd use, so it fails W4 as written |
| **The first G4 candidate (four terms, no q_22)** | Same accuracy in expanding universes, but wrong at second order in empty space (off by 0.5% at k = 1, 5.7% at k = 1.8) |

**Noise turned out not to be an obstruction.** Every rule with a fixed window and bounded weights scatters with the same power of density, distance and duration as links.

## Search, 28 December 2026

arXiv (5 queries), Zenodo (about 10), INSPIRE (1), GitHub (1, nothing relevant) and the web (3), on top of [the fourth search](../../no-shared-vacuum/PRIOR-WORK-4.md). **We found no earlier rule that repairs the strength of a causal set response in a curved spacetime.** This search was short. A separate agent should do a full one before anyone calls it a find.

| Closest work | What it has | What we add |
| --- | --- | --- |
| **Hamilton**, [Zenodo 23851814](https://zenodo.org/records/23851814), section 8. Read | The mismatch for any small curved region. No weighting by counts can fix it. Says curvature information would have to come "from the order, for instance from chains or ladders", for a different purpose, "and is not attempted here" | The repair, and what limits it |
| **Cleary**, [Zenodo 25296412](https://zenodo.org/records/25296412), 16 December 2026. Abstract read, rest searched | **The same kind of ingredient:** weights that depend on the fraction of related pairs in an interval, added to the causal set wave operator to change its curvature coupling. On de Sitter space | He shows the coupling isn't fixed. No response function, no strength, no expanding universe |
| **Pellegrin**, [Zenodo 23425395](https://zenodo.org/records/23425395), eq. (3.10), and [22051160](https://zenodo.org/records/22051160). Read in part, and abstract | A formula for average chain counts in vacuum plane waves, the unbiased estimates 10 C_2/(N choose 2) and 350 C_3/(N choose 3), and what they remember of the wave | No propagation. We use the same integrals for any ray, and prove that all chain counts together fix the van Vleck factor |
| **Bombelli**, [gr-qc/0002053](https://arxiv.org/abs/gr-qc/0002053), part read | A sketch that the chances of all finite orders fix the geometry | A direct proof for the one number we need |

None of the three Zenodo papers is refereed.

## What this leaves open

1. **Can a rule that sets its own window be exact in the limit?** Theorem A allows it. The window could grow with something the web can count, such as the number of points in y's past.
2. **How little noise is possible?** What's the smallest scatter for a rule that's right to second order? We tried 11 patterns and found nothing much better than G4.
3. **A vacuum state built on it.** The Sorkin-Johnston state starts from the link rule. Does it still work with G4, whose weights are sometimes negative?
4. **Light and gravitational waves.** This is a scalar field. There's still no such rule for either.
5. **Focal points.** All of this stops where light rays cross.
6. **Mass.** The usual way to add mass chains many responses together. R100-type noise may come back when G4 is used there.

**What we'd see in the real world: nothing we can name.** The rule is built to give the known answer.

## What would change our mind

- A referee finding a gap in Lemma 2, Theorem B or step 3 of Theorem C. Those carry the most weight.
- A denser simulation where G4's far bins drift from the predicted 0.98.
- An earlier paper with an order-weighted response.

## Files

- **Proofs:** [PROOF.md](PROOF.md).
- **Weights:** `anyspacetime.py` (G4, any spacetime), `series6.py` and `series6.json` (T6). Two separate derivations agree on the second-order terms.
- **Predicted strengths:** `profile.py`, `trees.py`, `limit.py`.
- **Whole webs:** `web.c`, `drive.py`, `analyse.py`, `scatter.py`; results in `webs_z2.out` and `scatter.out`. The fast search for intervals gave output identical to a full search on one web. Raw run files aren't kept. The seeds are 1000-1239, 2000-2239, 3000-3239 and 4000-4239, with density 5.1e7 (Hubble units), N0 = 20 and thickness factor 1, for the main run.
- **Single intervals:** `intervals.c`, `intervals.py`, `vacuum.c`, `vacuum.py`, with `.out` files.
- **Build:** `gcc -O3 -march=native -ffast-math web.c -o web -lm`, and the same for the others.
