# Two full readings on one finite sprinkling

D61 · 27 December 2026 · NUMERICAL with exact checks

At the primary setting, among samples with a timelike source–receiver pair, the count reading was larger in absolute value on **98.79%**. The two readings use exactly the same points. The result changes substantially with the density. Their unconditional sample standard deviations differed by a factor of about 22 in the primary experiment and 24 in its full repeat. Individual large readings strongly affect these estimates.

This is the [predeclared finite experiment](TESTS.md) with the original [cube windows and six weights](../smearing-limit/PROOF.md), $R=4$, $h=T=1$, $L=1,2,4$, $\ell=L^{-1/2}$, $\epsilon=L^{-2}$ and $\rho=L^2$. All chains contribute, including changes of count on every edge. Holding $T=1$ takes us outside the logarithmic transition theorem. The bounded statistic here compares magnitudes. The [limiting success probabilities](PAIRED.md) compare errors against a tolerance. A larger magnitude can be closer to the target or further away.

## Observations

An empty sample in this table has at least one empty window. A connected sample has at least one timelike pair, one point from each window. All other samples give two zero readings. The last column includes only connected samples.

| $L$ | Draws | Empty | Connected | Larger magnitude with counts | Conditional fraction with 95% interval |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4,194,304 | 2,516,916 | 1,066,142 | 1,053,246 | 98.790% (98.769–98.811%) |
| 2 | 262,144 | 9,542 | 235,869 | 206,140 | 87.396% (87.261–87.530%) |
| 4 | 16,384 | 0 | 16,384 | 10,601 | 64.703% (63.966–65.436%) |

We used two-sided Clopper–Pearson intervals conditional on the number of connected samples, rounding endpoints to the nearest 0.001 percentage point. These are separate binomial intervals for the simulation model. They do not incorporate floating-point or generator errors. The exact probability of an empty window on at least one side is $2e^{-\rho}-e^{-2\rho}$, by independence. At $L=1$ only about a quarter of draws are connected, so quoting the conditional percentage without the denominator would be misleading.

For the spread we include **every** draw, with zero on disconnected samples. Write $C_i=S_i^{[1]}$ and $V_i=S_i^{[0]}$. The empirical ratio is the square root of $\sum_i(C_i-\bar C)^2/\sum_i(V_i-\bar V)^2$. Each run uses 64 equally sized blocks. Jackknife SE deletes one block at a time and reports $\sqrt{(63/64)\sum_j(r_{-j}-\bar r_{-})^2}$. Block ranges instead use each block on its own.

| $L$ | Sample SD ratio | Jackknife SE | Block range | Maximum $C_i^2/\sum C_j^2$ | Effective count for $C^2$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 22.462 | 0.431 | 17.20–31.31 | 1.09% | 938 |
| 2 | 2.274 | 0.027 | 1.82–3.03 | 0.75% | 1,607 |
| 4 | 1.274 | 0.021 | 0.93–1.67 | 1.85% | 652 |

The last column is $(\sum C_i^2)^2/\sum C_i^4$, a concentration diagnostic. Even with over four million primary draws, relatively few observations carry most of the second moment. The jackknife cannot account for unseen extreme events. It supplies no certified error bound for the population ratio. The means agree exactly by the [chain insertion identity](PAIRED.md), independently checked for single weights in [the reference implementation](paired_reading.py). Cancellation makes a sample mean a poor verification criterion here.

## Sampling the exact finite marginal

Generate both windows independently, each with Poisson count of mean $\rho$ and uniform positions. Conditional on these, only points outside both windows in the union of the open timelike intervals of connected endpoint pairs are needed. Every contributing chain lies within such a diamond. Every point that contributes to the count of any of its edges lies inside that same diamond by transitivity. This justifies omitting the remaining Poisson process, including for the intrinsic weights.

For at most 32 connected pairs, process the diamonds in order. In each diamond, draw an independent Poisson count of mean $\rho\pi\tau^4/24$, where $\tau$ is the pair's proper time separation. In its rest frame choose either half with equal probability. The time from the nearer tip is $(\tau/2)U^{1/4}$ for $U$ uniform, since the three-dimensional slice volume scales as the cube of that time. Draw uniformly in the corresponding spatial ball and boost back. Retain points outside the windows and outside all **earlier diamonds**. Disjoint pieces of independent Poisson processes with the same intensity give the desired process on the union.

For larger pair sets, or for a separate check, draw instead on the fixed box
$$
 -1<t+x<9,\quad -1<t-x<1,\quad |y|,|z|<2.5
$$
of four-volume 250, using the Jacobian $1/2$. Null coordinates are monotone on each chain. To see the transverse bound, project both legs through an intermediate point to the longitudinal plane. Their projected proper times sum to at most the projected end separation, at most 4. At least one leg therefore has transverse displacement at most 2. Keep a point outside the windows only if some source point precedes it and some receiver point follows it.

Sort by time and sum both inverse recurrences by forward substitution. For each new point, scanning predecessors backwards means its past set already includes all possible intervening points for the edge under consideration. Intersect this with the origin's known future set to get the interval count. The volume rule uses the actual pair separation.

## Independent checks and an outlying trial

The initial enclosing-box repeat at $L=1$ gave 32,889 of 33,223 connected samples (98.995%, interval 98.882–99.099%). This differed from the primary estimate by about 3.4 pooled standard errors. The sample SD ratio was 23.44, and one reading supplied 14.83% of the count sum of squares. We therefore repeated the enclosing-box test at the full primary and secondary sizes with fresh seeds. These follow-up runs were triggered by the discrepancy. We keep them separate.

| $L$ | Box draws | Connected | Larger magnitude with counts | Conditional fraction with 95% interval | SD ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4,194,304 | 1,065,232 | 1,052,438 | 98.799% (98.778–98.820%) | 24.074 |
| 2 | 262,144 | 235,859 | 206,140 | 87.400% (87.265–87.533%) | 2.226 |

The large box runs reproduce the bounded comparison. They also show why the SD ratios should be treated as approximate. Both samplers share the same C++ inverse. To check the latter, the code sends the first connected sample in each of the first six blocks of every run, plus all relative magnitude ties within $10^{-10}$, through the independent [Python solver](paired_reading.py) with exact ordering of binary64 coordinates. The 37 comparisons, including one near-tie, gave the same verdicts. The largest relative difference in a reading was below $4.5\times10^{-13}$.

### A case with a known verdict

There were 107,459 connected primary configurations with one point per window and an empty open diamond, and 136 such configurations at $L=2$. All had larger absolute count readings. In this case only a single edge contributes. The common factors cancel and the comparison is $b_0>|e^{-v}P(v)|$, $P(v)=\sum_{j=0}^5 b_j v^j/j!$, for $v>0$. Here is an exact check for these coefficients.

The derivative of the signed weight has the sign of $P'-P$, of degree five. The function `certify_single` in [the runner](finite_sample.py) checks opposite signs at the ends of five disjoint intervals $[i,i+1]10^{-6}$ for $i=406174,1667117,2910065,4746731,9341390$. This exhausts its critical points. On each interval the absolute polynomial is bounded above using the endpoint ranges of its monomials. This is below $b_0$ times the exponential series through order 20 at the lower endpoint. All inequalities use rational arithmetic. Together with the value at zero and decay at infinity this proves the strict comparison. The numerical test also checks the values of both readings against their direct formula.

## Reproduction and limits

Run from the repository root with Python 3.10+, NumPy, SciPy and a C++17 compiler named g++.

~~~sh
python explorations/detector-threshold/finite_sample.py
~~~

Use `--save DIR` for a new output directory and `--read DIR` to recompute the summaries. The [C++ code](finite_sample.cpp) uses GCC 14.2.0 with libstdc++ on the reference run, a separate MT19937-64 stream per block, and no fast-math flag. Other standard libraries may generate different variates from the same seeds. Block seeds are consecutive starting at 610100, 610200, 610400, 610900, 611100 and 611200 respectively for the primary, secondary, attenuation, short box, full primary box and full secondary box runs. No simulation is used to fit the asymptotic constants.

The practical open question is how far towards the logarithmic band one can control the tails of the *full* signed readings, including the uncommon configurations that ordinary sampling misses.
