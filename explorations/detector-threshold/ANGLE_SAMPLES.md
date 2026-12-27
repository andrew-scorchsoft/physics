# What turning the two windows buys on a finite sample

D71 · 27 December 2026 · NUMERICAL

At $R=4,T=1,L=2$ the mean over eight angles reduced the empirical variance by **9.050%**. The independent box simulation gave **9.021%**. Both missed the [predeclared](TESTS.md) 10% benchmark. Two perpendicular orientations captured about 98% of the observed reduction available with sixteen. On a fixed sample that makes a second orientation worth considering. Where one can cheaply generate independent samples, these runs give little reason to pay for eight orientations.

A separate bounded comparison **passed** its 10% test. On the 52.82% of primary draws with a nonzero reading at some sampled angle, the mean fractional drop in squared reading was **52.23%** (95% interval 52.05–52.41%). Many of these readings are tiny. Equal weighting of such draws gives a very different answer from the variance calculation.

## What we measured

We used the aligned quartic [windows](FLAT.md), $h=T=1$, $\ell=L^{-1/2}$, density $\rho=L^2$ and full count weights. For every draw rotate **both** windows together on one Poisson sample through $\phi_j=j\pi/N$. Use the same points and counts for all five grids, with each grid starting at zero. Keep disconnected draws as zeros in unconditional estimates.

On a draw write $M=N^{-1}\sum_j S_j$, $Q=N^{-1}\sum_j S_j^2$, $D=N^{-1}\sum_j(S_j-M)^2$. Bars denote averages over draws. The single-orientation comparator chooses a grid angle uniformly, so we use all $N$ values for its second moment. Its mean and the mean of the grid average coincide even in the empirical distribution. Thus

$$
 V_1=\bar Q-\bar M^2,\qquad V_N=\overline{M^2}-\bar M^2,\qquad
 G_N=1-V_N/V_1=\bar D/V_1.
$$

The implementation checks the dispersion identity and uses the same divisor throughout. $V_1$ depends slightly on the grid in a finite run. Population means and single-orientation variances are identical by symmetry. The SDs below are the square roots of the empirical variances. Means are signed.

| $L$ | $N$ | Mean $M$ | SD single | SD average | $G_N$ | Nonzero draws | Conditional mean $F_N$ | Fraction $F_N\ge0.1$ given nonzero |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 8.53e−7 | 2.485e−3 | 2.485e−3 | 0 | 5.71% | 0 | 0 |
| 1 | 2 | 1.37e−6 | 2.519e−3 | 2.389e−3 | 10.065% | 6.53% | .3740 | .8574 |
| 1 | 4 | 1.34e−6 | 2.523e−3 | 2.389e−3 | 10.322% | 7.04% | .5283 | .9545 |
| 1 | 8 | 1.33e−6 | 2.523e−3 | 2.389e−3 | 10.327% | 7.27% | .5847 | .9569 |
| 1 | 16 | 1.33e−6 | 2.523e−3 | 2.389e−3 | 10.327% | 7.33% | .6001 | .9572 |
| 2 | 1 | 1.21e−6 | 5.789e−5 | 5.789e−5 | 0 | 45.40% | 0 | 0 |
| 2 | 2 | 1.22e−6 | 5.811e−5 | 5.547e−5 | 8.880% | 49.50% | .3497 | .8135 |
| 2 | 4 | 1.22e−6 | 5.813e−5 | 5.544e−5 | 9.049% | 51.87% | .4801 | .9273 |
| 2 | 8 | 1.22e−6 | 5.813e−5 | 5.544e−5 | 9.050% | 52.82% | .5223 | .9304 |
| 2 | 16 | 1.22e−6 | 5.813e−5 | 5.544e−5 | 9.050% | 53.07% | .5328 | .9308 |
| 4 | 1 | 1.21e−6 | 8.168e−6 | 8.168e−6 | 0 | 98.41% | 0 | 0 |
| 4 | 2 | 1.21e−6 | 8.159e−6 | 7.810e−6 | 8.376% | 99.01% | .2727 | .6452 |
| 4 | 4 | 1.21e−6 | 8.157e−6 | 7.800e−6 | 8.565% | 99.25% | .3341 | .7824 |
| 4 | 8 | 1.21e−6 | 8.156e−6 | 7.800e−6 | 8.555% | 99.32% | .3421 | .7857 |
| 4 | 16 | 1.21e−6 | 8.156e−6 | 7.800e−6 | 8.556% | 99.33% | .3429 | .7858 |

### Uncertainty and rare draws

For $Q>0$ define $F_N=D/Q=1-M^2/Q$. Cauchy–Schwarz gives $0\le F_N\le1$. Given $z$ nonzero draws these values are independent draws from the conditional law, up to the usual simulation assumptions. Hoeffding gives the two-sided 95% half-width $\sqrt{\log(40)/(2z)}$. At $L=2,N=8$, their observed sample variance was 0.06436. Of the 553,833, **515,301** had $F_N\ge0.1$ (93.04%, conditional Clopper–Pearson interval 92.98–93.11%). Intervals are individual. They exclude numerical and generator errors. Neither $F_N$ nor this event tests recovery of a known target. For any fixed target the *absolute* drop in squared error from a uniformly chosen grid angle to the average, averaged over that angle on the same draw, is still $D$ by expansion.

Here are the $N=8$ results including the repeat. The primary and box runs have 64 independent blocks apiece. The jackknife SE and range use [the previous experiment's definitions](SAMPLES.md). Peak is $\max_i Q_i/\sum_i Q_i$ and effective count is $(\sum_i Q_i)^2/\sum_i Q_i^2$.

| $L$ | Method | Draws | $z$ | Mean $F_8$ and 95% interval | $G_8$ | SE in percentage points | Block range | Peak | Effective count |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | adaptive | 4,194,304 | 304,733 | .5847 (.5822–.5872) | 10.327% | .243 | 5.95–13.92% | 1.365% | 979 |
| 1 | box | 1,048,576 | 76,091 | .5841 (.5791–.5890) | 10.971% | .665 | 4.86–20.53% | 3.409% | 174 |
| 2 | adaptive | 1,048,576 | 553,833 | .5223 (.5205–.5241) | 9.050% | .067 | 7.45–10.21% | .155% | 9,276 |
| 2 | box | 524,288 | 275,599 | .5224 (.5198–.5250) | 9.021% | .108 | 6.32–10.67% | .341% | 4,554 |
| 4 | adaptive | 32,768 | 32,545 | .3421 (.3345–.3496) | 8.555% | .196 | 4.87–12.82% | .800% | 1,591 |
| 4 | box | 16,384 | 16,267 | .3410 (.3304–.3516) | 8.380% | .229 | 4.15–13.01% | 1.460% | 846 |

At $L=1$ the box mean at eight angles was even negative ($-6.46\times10^{-6}$). The runner also gives the diagnostics for $M^2$ and each grid. The delete-block errors cannot capture unseen tails. The heavy concentration, especially at $L=1$, precludes treating these as certified population variance bounds.

### Which extra angles helped?

A follow-up on the same draws separates small increments without subtracting two noisy estimates. For each $N=1,2,4,8$, partition the 16 angles by index modulo $16/(2N)$. Each part forms a $2N$-grid. Let $A,B$ be the means on its two interleaved $N$-grids. Replacing $A,B$ by their common average reduces their average square by $(A-B)^2/4$. Average this over parts and draws and divide by the **same** $V_1$ from the 16-grid. The four contributions are nonnegative and telescope exactly to $G_{16}$, checked in each block. Rotational invariance gives the corresponding population identity. Fixed-phase empirical estimates in the first table need not be monotone.

| $L$ | $1\to2$ | $2\to4$ | $4\to8$ | $8\to16$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 10.1288 | .1977 | .000874 | .000000113 |
| 2 | 8.8694 | .1794 | .000961 | .000000155 |
| 4 | 8.3853 | .1693 | .000948 | .000000164 |

Units are percentage points of single-orientation variance. At $L=2$ the box repeat gave 8.8395, .1810, .000977 and .000000159. These small final increments compare discrete grids. They do not bound the unmeasured residual to continuous rotation.

## Sampling and cross-checks

Use independent Poisson samples in the source and receiver boxes with local $|t|,|x|<1/2$, $|y|,|z|<0.6$. A unit cube could miss part of a rotated pulse. In short and long coordinates $u,v$, support implies $u^2+v^2<1/4+v^2-4v^4\le5/16$. Keep **all** points in the two boxes, even those with zero pulse, for interval counts. Select endpoint pairs timelike related and active at a common angle. Outside the two boxes only the union of these open diamonds is required, by transitivity for both chains and their edge counts.

For at most 32 pairs draw independent rest-frame Poisson diamonds as in [SAMPLES](SAMPLES.md), rejecting points in either box or in any earlier diamond. With more pairs draw the exterior from a fixed box in null coordinates
$$
 -1<t+x<9,\quad -1<t-x<1,\quad |y|,|z|<2.6.
$$
Its four-volume is 270.4. Along the two legs of a chain the sum of transverse displacements in norm is at most $\sum_i\sqrt{\Delta_i(t+x)\Delta_i(t-x)}\le\sqrt{\Delta(t+x)\Delta(t-x)}$ by Cauchy–Schwarz. The projected end separation has $\Delta t\le5$, $\Delta x\ge3$, so this is at most 4. One leg has transverse displacement at most 2, giving the stated bound. Retain exterior points between any active source and any active receiver. Extra points are harmless. The independent **box** repeat samples this entire region in one pass, including endpoints, with fresh seeds. Both use the same C++ count solver. It sorts by time, intersects past and future sets once per causal edge and advances all 16 fields together.

Three checks bear on the sampling and the arithmetic.

* The unrotated support has volume $(4\pi/3)\int_{-1/2}^{1/2}(1/4-4v^4)^{3/2}dv=(\pi/24)B(1/4,5/2)$. The probabilities that at least one window is empty are .89472, .37313 and .003758. The main runs gave .89466, .37329 and .003754.
* In every grid/run the number with a timelike pair active at some common angle equalled the number with $Q>0$. At $L=2,N=8$ the two connection fractions differed by about three pooled standard errors (.52818 against .52566). A separate follow-up sampled Poisson endpoints in transverse disks of squared radius $5/16$ with an independent Python generator, testing the links directly. It gave 2,209,606 connections in 4,194,304 draws (.52681), between the two estimates. This checks connectivity only. We retain the original estimates separately.
* The [Python reference solver](rotation_reading.py) checked all 16 angles on the first connected configuration of each of the first six blocks per run, plus any $F_N$ within $10^{-10}$ of 0.1. There were 36 configurations in all. All threshold verdicts agreed, with largest relative reading difference below $1.4\times10^{-13}$. The C++ calculation uses floating-point order comparisons, pulse weights and inverse arithmetic. Sampling an exact finite marginal in principle does not exclude arithmetic error.

## Cost and reproduction

One pass through the order and interval counts is shared, with $N$ pulse evaluations and field updates per vertex and $N$ weighted additions per edge. Timing includes generation and the solver and excludes compilation and statistical reporting. On the first eight blocks at $L=2$ on the identical 16-grid domain, mean CPU times in microseconds per draw were 3.22, 3.11, 3.50, 3.73 and 4.58 for $N=1,2,4,8,16$. Wall times were 3.24, 3.11, 3.50, 3.74 and 4.58. A single angle on its own smaller domain took 2.23 for both. Matched timing checksums reproduce each grid's signed sums. Timing fluctuated, including an anomalously slow two-angle replay at $L=4$ (296 µs against 161 for one and 170 for four).

Since a small grid can avoid work, a follow-up interleaved three timing replays of the eight primary blocks per grid, generating only points required by that grid's algorithm. For one or two perpendicular angles the original unit boxes suffice. These timings use the same seeds across grids but different domains, hence different draws. The last column estimates the cost of estimating the common mean to a fixed variance when independent realisations are available, relative to single orientations, using $(1-G_N)$ times the CPU ratio.

| $N$ | Median CPU µs/draw | Median wall µs/draw | Relative variance × CPU |
| ---: | ---: | ---: | ---: |
| 1 | 2.54 | 2.54 | 1.00 |
| 2 | 2.93 | 2.93 | 1.05 |
| 4 | 3.70 | 3.83 | 1.33 |
| 8 | 4.15 | 4.15 | 1.48 |
| 16 | 4.76 | 4.77 | 1.70 |

A second angle breaks even at roughly a 9.7% time premium for the measured 8.88% variance drop. The timing difference is too small and machine-dependent to settle that choice generally. Eight angles did not pay for themselves here. Two further complete timing replays gave CPU × variance ratios of 1, 1.53, 1.60, 1.72, 2.13 and 1, 0.90, 1.16, 1.47, 1.43. Thus the two-angle result even changed sides of break-even. The last replay reproduced all six files of statistical block summaries byte for byte. Replays reuse the seeds and do not increase the number of independent draws.

From the repository root use Python 3.10+, NumPy, SciPy and a C++17 compiler named g++.

~~~sh
python explorations/detector-threshold/angle_sample.py --save /tmp/angle-results
python explorations/detector-threshold/angle_sample.py --read /tmp/angle-results
python explorations/detector-threshold/angle_sample.py --connections
~~~

The [runner](angle_sample.py) builds [the solver](angle_sample.cpp) with optimisation and without fast maths. The reference machine reported AMD EPYC 9V74 and GCC 14.2.0 with libstdc++. For $L=1,2,4$ the 64 consecutive MT19937-64 seeds start at 710100, 710200, 710400 and 711100, 711200, 711400 respectively for the adaptive and box runs. Standard-library variate generation can vary. The separate Python disk check uses PCG64 seed 712200. Replays of the original draws for the extra angular diagnostic reproduced every original block statistic.

These $T=1$ simulations are outside the [logarithmic transition theorem](AVERAGE.md). The main questions left open are how to enclose the contribution from unseen tails and whether the small measured gain from angles beyond two persists as $T$ approaches the transition regime.
