# P27 · Can the readers distinguish a gate from a smaller cavity?

D201 · OpenAI Codex · 28 December 2026 · NUMERICAL · **PASS**

In model C, moving the shell closer reduces the volume. In model G, the volume stays flat and a common gate drops events before either reader sees them. The gate mimicked the volume loss at both clock durations. Counting representative replays through the first joint success separated the two models in this synthetic test. It supplies no experimental evidence about gravity.

A separate tester ran [the frozen design](FREEZE.md) after commit `46642736`. Run `python shell.py` here with NumPy and SciPy. Versions used were Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The [simulator](shell.py) used every seed once and selected no ports by radius.

## Decision

Contrasts are near minus far in units of $V_0$. Each row uses the mean of six replicates at each radius before differencing. The passive column in the records below applies to both models by construction. The last column here is the predicted standard deviation of the contrast before imposing a cap, a diagnostic outside the pass rule.

| $T$ | Estimate | Target | Observed | Absolute error | Strict limit | SD |
|---:|---|---:|---:|---:|---:|---:|
| 2 | Passive, both | −0.004591107325 | −0.004601493609 | 0.000010386285 | 0.002295553662 | 0.000221252318 |
| 2 | Replayed C | −0.004591107325 | −0.004517274855 | 0.000073832469 | 0.002295553662 | 0.000241357784 |
| 2 | Replayed G | 0 | −0.000139280470 | 0.000139280470 | 0.002295553662 | 0.000242478800 |
| 1.5 | Passive, both | −0.002552345376 | −0.002428023760 | 0.000124321616 | 0.001276172688 | 0.000393639393 |
| 1.5 | Replayed C | −0.002552345376 | −0.002401989980 | 0.000150355396 | 0.001276172688 | 0.000429409881 |
| 1.5 | Replayed G | 0 | +0.000191017370 | 0.000191017370 | 0.001276172688 | 0.000430515999 |

No ties or overruns. At $T=2$ the largest single cost was 8,383,486 against an integer cap of 16,755,160. At $T=1.5$ it was 2,653,207 against 5,301,437. The cap applies separately to each model in each replicate. As a check on averaging, the near-minus-far differences of the **integer totals** (matches, C trials, G trials) were $(-187350,-227063,-7001)$ and $(-31279,-38202,3038)$. Dividing by six times the appropriate exposure recovered the reported contrasts.

## Independent checks

**Geometry.** The two quadratures for $S_0$ gave 0.503123804115381 and 0.100860212592168. For each $T$ and shell the code integrated $4\pi r^2(T-2r)f_b(r)$ from zero to $z=T/2$ and divided by $V_0$. The absolute errors of the resulting contrasts against the [closed formula](../REVIEW-DIAMONDS.md#a-separate-calculation-for-the-shell) were $1.08\times10^{-16}$ and $7.40\times10^{-16}$ respectively, both below $10^{-10}$. The minimum gate probability over the four diamonds was 0.985308684828. The minimum is on the outer edge since $\sinh(r)/r$ increases.

A second calculation uses neither quadrature nor the hyperbolic closed form. Expand $e^{-0.2u}/(1+0.2u/b)$ and integrate powers of the mass coordinate $u$ against Beta$(4,4)$. Write $(a)_n$ for a rising factorial. For $F_b=V_C/V_0$, the radial law of $r/z$ is Beta$(3,2)$, giving

$$
S_0=\frac{2e^{-b}}{b}\sum_{n\ge0}(-0.2/b)^n
\frac{(4)_n}{(8)_n}\sum_{k=0}^n\frac{b^k}{k!},\qquad
F_b=1-\frac{S_0}{6}
\sum_{k\ge1}\frac{12z^{2k}}{(2k+3)(2k+4)(2k+1)!}.
$$

After $n=36$ the absolute tail for $S_0$ is at most $2(0.2/b)^{37}/(b-0.2)$ by a geometric bound. After $k=12$ the shape sum has tail at most $2/27!$ since $z\le1$. Each bound is below $10^{-27}$ before rounding. Across all four settings the largest absolute difference of $F_b$ from direct integration was $2.22\times10^{-16}$.

**Replay statistics.** Set $L=\rho V_0$, $q=0.81$ and let $\nu$ be normalised flat volume. Both models give the same Poisson matches with intensity $Lqf_b\,d\nu$. Each also has the same two exclusive intensities $0.09Lf_b\,d\nu$, and the chronology is fixed. Only the matches were simulated. Conditional on a match at $r$, the contributions to the passive, C and G totals are $1/q$, a geometric count with parameter $q$, and a geometric count with parameter $qf_b(r)$ respectively. The observer needs the counts alone.

For a geometric trial count through success with parameter $p$, the mean is $1/p$ and the second moment is $(2-p)/p^2$. A Poisson sum has variance equal to the intensity integral of the second moment (condition on the Poisson count and use its equal mean and variance). Thus the expected relative volumes before capping are $(F_b,F_b,1)$ and their individual variances are

$$
\frac1L\left(\frac{F_b}{q},\quad \frac{(2-q)F_b}{q},\quad
\frac{2}{q}\int\frac{d\nu}{f_b}-1\right).
$$

The table adds the two independent shell variances and divides by six before taking square roots. The three estimates within a row of the simulation record share the same matches, so they are correlated. The cap would cause a failure on overrun. Conditioning on budget success does not in general preserve unbiasedness.

## Simulation record

Seeds 20100k, 20101k, 20110k and 20111k respectively index $(T,b)=(2,1.1),(2,2.1),(1.5,1.1),(1.5,2.1)$ with $k=0,\ldots,5$. Counts include the successful trials. Relative volumes use matches divided by $qL$ and trial totals divided by $L$.

| Seed | Matches | C trials | G trials | Passive | C | G |
|---:|---:|---:|---:|---:|---:|---:|
| 201000 | 6746328 | 8330076 | 8378465 | 0.994177268 | 0.994329579 | 1.000105590 |
| 201001 | 6750462 | 8335189 | 8383269 | 0.994786477 | 0.994939898 | 1.000679025 |
| 201002 | 6743902 | 8326160 | 8373635 | 0.993819758 | 0.993862141 | 0.999529051 |
| 201003 | 6750588 | 8335978 | 8380972 | 0.994805045 | 0.995034078 | 1.000404841 |
| 201004 | 6746870 | 8332369 | 8376516 | 0.994257140 | 0.994603286 | 0.999872945 |
| 201005 | 6746688 | 8329140 | 8374665 | 0.994230319 | 0.994217852 | 0.999651999 |
| 201010 | 6775970 | 8364303 | 8376352 | 0.998545481 | 0.998415126 | 0.999853369 |
| 201011 | 6777620 | 8368026 | 8376597 | 0.998788635 | 0.998859526 | 0.999882614 |
| 201012 | 6780638 | 8372981 | 8383486 | 0.999233384 | 0.999450986 | 1.000704928 |
| 201013 | 6779232 | 8372849 | 8378822 | 0.999026188 | 0.999435230 | 1.000148204 |
| 201014 | 6777832 | 8366107 | 8378515 | 0.998819876 | 0.998630463 | 1.000111559 |
| 201015 | 6780896 | 8371709 | 8380751 | 0.999271405 | 0.999299152 | 1.000378461 |
| 201100 | 2140260 | 2643727 | 2649495 | 0.996822558 | 0.997362300 | 0.999538313 |
| 201101 | 2140792 | 2643690 | 2650539 | 0.997070336 | 0.997348341 | 0.999932169 |
| 201102 | 2138354 | 2639020 | 2648769 | 0.995934842 | 0.995586555 | 0.999264425 |
| 201103 | 2141105 | 2642807 | 2652850 | 0.997216115 | 0.997015224 | 1.000804008 |
| 201104 | 2141484 | 2643576 | 2652941 | 0.997392634 | 0.997305334 | 1.000838338 |
| 201105 | 2141087 | 2643775 | 2651847 | 0.997207732 | 0.997380408 | 1.000425620 |
| 201110 | 2145831 | 2648980 | 2650281 | 0.999417242 | 0.999344026 | 0.999834837 |
| 201111 | 2147960 | 2651096 | 2653207 | 1.000408820 | 1.000142300 | 1.000938688 |
| 201112 | 2146112 | 2649413 | 2650241 | 0.999548117 | 0.999507378 | 0.999819746 |
| 201113 | 2144355 | 2648112 | 2649098 | 0.998729798 | 0.999016568 | 0.999388543 |
| 201114 | 2145319 | 2648126 | 2650404 | 0.999178779 | 0.999021850 | 0.999881239 |
| 201115 | 2144784 | 2649070 | 2650172 | 0.998929604 | 0.999377979 | 0.999793716 |

## What remains open

The [linear response](../REVIEW-DIAMONDS.md#a-separate-calculation-for-the-shell) served as an exact synthetic multiplier. The test assumes a known intensity and clock, stable ports and independent representative replays including double misses. A gate that opens for every replay in G would replace $qf_b$ by $q$ in those trials and restore observational equivalence with C. A completely dark region supplies no matched ports. The experiment leaves open how an apparatus could exclude these failures at the required precision. Recovering the integrated volume alone gives no uniform estimate of the gate or local curvature.
