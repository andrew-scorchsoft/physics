# What the mirrored receiver sees at finite density

D87 · 27 December 2026 · NUMERICAL · [Plan committed before sampling](https://github.com/andrew-scorchsoft/physics/blob/28e1134bef7a39aa3cef5ce99bd25a4860396d2d/explorations/detector-threshold/TESTS.md#d87-finite-mirrored-readouts) · [Search and interval method](PRIOR87.md) · [Ideal design](READOUT.md)

**The predeclared five percentage point advantage fails at all tested settings.** The primary noiseless statistic beats chance by only $0.0969\pm0.0159$ percentage points. When the two endpoint windows have identical laws under both signs, none of the 20 comparisons separates from chance. We cannot attribute the full-model advantage to propagation alone. The [smooth interior result](BULK.md) addresses this distinction in the limit.

All displayed means and half-widths here are rounded summaries. Apply the confidence guarantee to the unrounded expressions below. For instance, the broad outside-only cell without added error at the primary setting has outward limits of 49.9755% and 50.0636%. [The v7 audit](REVIEW7.md) identified the difference. Version 8 of the paper widens the displayed half-widths by 0.0001 percentage points to allow for both roundings.

## Why use a different contrast?

Use the original cubes at $R=4$, $Q=4(z^2-y^2)$ in lab window coordinates. The largest $|Q|$ on their closed causal hull is **25**. Indeed any path visiting $|z|>1/2$ between the cubes has total variation in $z$ at least $2(|z|-1/2)$, longitudinal displacement at least three and available time at most five. The triangle inequality applied to $(\Delta x,|\Delta z|)$ along the two legs gives
$$
 5^2\ge 3^2+4(|z|-1/2)^2.
$$
This bounds both transverse coordinates in absolute value by $5/2$. Equality for $Q$ occurs on the two null legs joining $(-1/2,1/2,0,1/2)$ and $(4+1/2,4-1/2,0,1/2)$ via $(2,2,0,5/2)$. Interior values approach it. Exchange the axes for the other sign.

Thus $1\pm bQ/X$ requires $X\ge25|b|$. With $L\ge1$, $\rho=L^2T^4=L^6 X^4$ gives $\rho\ge390625$ for $|b|=1$, even before asking how accurate the limit is. We used $s=|b|/X=0.04$ on the entire hull at **both** signs, with $T=\rho^{1/4}/\sqrt L$. In particular the primary $|b|=0.04\sqrt2$. These tests cannot confirm or contradict the 95.3% guarantee for a different limiting sequence. The [positive noise design](NOISE87.md) likewise uses $|b|=1$ in the limit.

## An exact obstruction for the discs

The transverse area of the union of the 32 disjoint discs is $A=32\pi(0.02)^2$. Its volume within the receiver is also $A$. The total $Q$ over that support vanishes by exchange, and the same holds in the source window. Both the source count and the receiver support count therefore have sign-independent means $\rho,\rho A$ and are independent. On the event that at least one is zero, all wave outputs vanish. Adding independent output noise still gives the same conditional law. With equal priors, **any** decision restricted to these sums has success at most
$$
 \tfrac12+\tfrac12(1-e^{-\rho})(1-e^{-\rho A}).
$$
This gives 51.25%, 57.30% and 73.73% (rounded upwards) at the three densities. It does not account for disconnected points or cancellation. At density four, 14.844% of the paired receiver samples had a nonzero disc gain in binary64, compared with a geometric probability of 14.858%. A nonzero gain need not produce a nonzero reading.

## Can the windows themselves supply five percentage points?

Even giving the observer every coordinate in **both windows** falls short at these three densities, if that is all they see. For one unit window $\int Q^2=8/45$ by elementary integration, with $|Q|\le1$. Put
$$
 d=\int(1-\sqrt{1-s^2Q^2})\le \frac{8 s^2}{45(1+\sqrt{1-s^2})}.
$$
For $j$ windows the Hellinger affinity is $A_j=\exp(-j\rho d)$. This follows by integrating the geometric mean of the two Poisson densities and summing over counts, as in [the point-process comparison](PRIOR87.md). Factoring the density difference into the sum and difference of square roots and applying Cauchy–Schwarz gives total variation at most $\sqrt{1-A_j^2}$. Equal-prior success is thus bounded by $(1+\sqrt{1-A_j^2})/2$. For $s=0.04$, $j=2$, the upper bounds rounded upwards are **51.193%, 52.385% and 54.761%** respectively. Exceeding them would require information beyond those coordinates. These bounds do not constrain a wave that has also sampled the interior.

## The data and the decision

For each draw sample both signs on a shared proposal. **Full** uses $1\pm0.04Q$ everywhere. **Outside** uses the same intensity away from the two windows and multiplier one throughout each window. The latter is a discontinuous control. The smooth normalised bump of BULK is a separate experiment. **Points** uses only all receiver coordinates from the full model, comparing $\sum\log[(1+0.04Q)/(1-0.04Q)]$ to zero. Its intensity integral cancels exactly by symmetry.

Use the same source and nominal evolution as in G21. For Figure 4 compare the energies of eight mirrored pairs with their original relative gains, rescaled together to peak one. For the broad pair use $2z\exp[0.05(1-1/Q)]$ on $Q>0$, zero otherwise, and its mirror. Compare squared magnitudes. For the noisy conditions add independent centred normal errors of standard deviation $10^{-10}$ to each physical sum, sharing the vector across signs and controls. This scale illustrates precision sensitivity. It is unrelated to any instrument. For sign decisions $d_\pm\in\{-1,0,1\}$ the equal-prior success estimate averages $1/2+(d_+-d_-)/4$. Ties get half credit, including all empty draws.

### Primary density and smearing, 524,288 draws at $\rho=4$, $L=1$

| Readout | Noise SD | Full, % | Outside, % | Full minus outside, percentage points | Full ties, % |
| --- | ---: | ---: | ---: | ---: | ---: |
| Figure 4 | 0 | 50.0969 ± 0.0159 | 50.0007 ± 0.0073 | 0.0962 ± 0.0200 | 88.95 |
| Figure 4 | $10^{-10}$ | 50.0131 ± 0.0153 | 50.0026 ± 0.0137 | 0.0105 ± 0.0148 | 0 |
| Broad | 0 | 50.5375 ± 0.0568 | 50.0196 ± 0.0440 | 0.5180 ± 0.0448 | 10.01 |
| Broad | $10^{-10}$ | 50.1482 ± 0.0589 | 50.0093 ± 0.0532 | 0.1390 ± 0.0354 | 0 |

The receiver coordinates alone score $51.3051\pm0.0537$%. This is a different observation from the sums. The paired difference measures a change of experiment, not an additive decomposition. Ties and hit rates are descriptive.

### Other settings and uncertainty

| $\rho$ | $L$ | Draws shared at this density | Full discs, % | Full broad, % | Points, % |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1,048,576 | 50.0115 ± 0.0052 | 50.1601 ± 0.0157 | 50.5156 ± 0.0217 |
| 4 | 2 | 524,288 | 50.0957 ± 0.0158 | 50.5079 ± 0.0539 | 51.3051 ± 0.0537 |
| 16 | 1 | 16,384 | 50.4120 ± 0.3016 | 50.4425 ± 0.7570 | 52.6917 ± 0.5418 |
| 16 | 2 | same | 50.4272 ± 0.3009 | 50.3357 ± 0.6698 | same |

This table uses zero added noise. Run [check_sign.py](check_sign.py) for all 63 intervals, including secondary noise conditions. There are five settings, two designs, two noise conditions and three comparisons plus three points controls. We used [Maurer and Pontil, Theorem 4](https://arxiv.org/pdf/0907.3740) in both directions and a union bound for 64 intervals. With sample variance $v$, independent paired draw count $n$, range width $B=1$ for accuracies or $2$ for paired differences, and $c=\log(25600)$, the simultaneous 99% half-width before rounding in probability units is
$$
 \sqrt{2vc/n}+7Bc/[3(n-1)].
$$
These intervals assume independent draws and the stated simulation law. Sharing random numbers within a draw or across comparisons does not require independence between tests. They cover sampling error only. The largest full upper endpoint is below 51.28%. A broader receiver wins at the primary setting but still misses 55%. The outside results are compatible with small effects of either sign.

## How to reproduce and challenge the calculation

Run from this directory with Python, NumPy, SciPy, mpmath and a C++17 GNU compiler. Use a fresh path for the replay.

~~~sh
python check_sign.py
python check_sign.py --run /tmp/g21-sign --jobs 6
python check_sign_trace.py /tmp/g21-sign/*.jsonl
~~~

* [finite_sign.cpp](finite_sign.cpp) samples the two windows at proposal density $1.04\rho$. Conditional on the endpoint proposals retained by at least one mask, it draws the rest of the union of relevant diamonds at $2\rho$, excluding both windows. Either split the union by earliest covering diamond or thin a box of four-volume 250 in $(t+x,t-x,y,z)$ coordinates including Jacobian $1/2$. Their ranges are $[-1,9],[-1,1],[-2.5,2.5]^2$. Every needed intermediate vertex and count is in this union by transitivity. Extra points outside a particular mask's causal paths cannot affect its reading. Independent thinning marks realise all four marginal laws. The solver intersects predecessor and successor bit sets and uses the [existing count tables](finite_sample.cpp). The physical multiplier on each sum is $\kappa L/\rho^{3/2}$.
* [sign_blocks.txt](sign_blocks.txt) gives one line per seed. Each starts with density, seed and draw count, then sum and sum of squares for the points advantage, mean disc hit indicator over the signs, and any proposal link. The remaining groups contain the two advantages, their paired difference and full non-tie fraction, in nested order $L=1,2$, discs then broad, zero then positive noise. The unused $L=2$ group at density one is zero. Standard-library random distributions can vary by platform.
* [check_sign_trace.py](check_sign_trace.py) uses exact causal comparisons on stored dyadic coordinates, a separate 60-digit solve and independently integrated gain normalisations. All 320 energy decisions matched across 160 sample and $L$ records (96 geometries, 2,880 components). The largest relative discrepancy was below $1.46\times10^{-11}$ with denominator floor $10^{-290}$. Traces select the first two manageable positive-model non-ties per seed, at most 220 points. This audit cannot check all ties. Separate tests cover a single intermediate vertex, inversion and exchange.
* **Post-test sensitivity.** Squaring very small numbers in binary64 can turn non-ties into ties. [sign_stable.txt](sign_stable.txt) replays all blocks with signed log-domain sums for the receiver, gains and noiseless energy comparison. It retains the original propagated field. Primary full accuracy becomes 50.0971%. The largest absolute change of any full or outside accuracy is below 0.00024 percentage points. No noisy statistic changed. This does not certify exact arithmetic.

The predeclared test concerns a simulated rule. It makes no prediction for an observed gravitational wave. A useful next test would hold **both** windows exactly homogeneous, constrain the peak density contrast and find a finite regime where a smooth interior change alone gives a resolvable signal.
