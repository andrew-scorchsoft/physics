# Independent simulation of the pixel receiver

D102 · 27 December 2026 · NUMERICAL · [Plan](PLAN102.md) · [Previous independent solver](REPLICATE90.md) · [Prior work and limits](PRIOR102.md)

## What the replication tests

Each decision uses **one** noisy digitised image. We generated 8,192 fresh pairs at density 64, with seeds 1021000–1021063 and all six contrast and sign combinations in each draw. Within a pair we shared the proposals, endpoints and read noise. The receiver sees only the labelled pixel codes from its own sign. We kept empty and tied readings. The 81 comparisons use the original settings and the same frozen scale $S=6.1601583228529615\times10^{-6}$. The [check](replicate102.py) recomputes this rounded median from the [1,024 calibration norms](calibration102.txt). The calibration was supplied before replication and was not fitted again.

## Results

The primary decision scored **55.28% [53.97%, 56.60%]**. It detected the denser axis above chance but its interval includes 55%. Only three secondary rules cleared 55% in this replication. All used 90% contrast and a noise multiplier of 0.01. The octave score cleared the target at four and eight pixels per side, and energy cleared it at four. All 81 lower limits exceeded 50%, including the simpler count rules at 50% contrast. These correlated comparisons share the same test draws. Their ranking does not establish that any one decoder is best.

For the primary grid, noise and contrast, the octave score tied on 3.47% of individual decisions. The corresponding count rule tied on 16.01%. Each tie earns half credit.

Accuracies in percent with simultaneous 99% intervals across the 81 decisions in this run. Bold entries have lower endpoints above 55%. Each grid is square. The primary setting uses eight pixels per side, noise multiplier 0.01, contrast 75% and the octave rule.

| Side | Noise multiplier | Contrast | Octave | Count | Energy |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.0001 | 50% | 53.59 [52.38, 54.80] | 52.15 [51.16, 53.15] | 54.37 [52.88, 55.86] |
| 4 | 0.0001 | 75% | 54.55 [53.31, 55.78] | 52.47 [51.47, 53.46] | 54.91 [53.44, 56.38] |
| 4 | 0.0001 | 90% | 54.94 [53.71, 56.17] | 52.75 [51.76, 53.75] | 56.01 [54.53, 57.50] |
| 4 | 0.01 | 50% | 54.61 [53.23, 56.00] | 53.41 [52.18, 54.63] | 54.59 [53.03, 56.14] |
| 4 | 0.01 | 75% | 55.77 [54.40, 57.14] | 54.28 [53.08, 55.49] | 55.72 [54.16, 57.28] |
| 4 | 0.01 | 90% | **56.48 [55.10, 57.87]** | 54.90 [53.68, 56.13] | **56.73 [55.17, 58.30]** |
| 4 | 1 | 50% | 51.61 [50.68, 52.54] | 51.58 [50.67, 52.50] | 52.12 [50.70, 53.55] |
| 4 | 1 | 75% | 52.13 [51.11, 53.15] | 52.08 [51.08, 53.09] | 52.92 [51.43, 54.41] |
| 4 | 1 | 90% | 52.76 [51.69, 53.82] | 52.60 [51.56, 53.63] | 53.62 [52.12, 55.12] |
| 8 | 0.0001 | 50% | 53.94 [52.80, 55.08] | 53.10 [52.02, 54.18] | 54.02 [52.61, 55.42] |
| 8 | 0.0001 | 75% | 55.23 [54.05, 56.42] | 54.11 [53.01, 55.21] | 54.96 [53.54, 56.39] |
| 8 | 0.0001 | 90% | 55.70 [54.50, 56.91] | 54.31 [53.21, 55.41] | 55.82 [54.40, 57.25] |
| 8 | 0.01 | 50% | 54.60 [53.31, 55.88] | 53.57 [52.34, 54.80] | 53.96 [52.39, 55.52] |
| 8 | 0.01 | 75% | 55.28 [53.97, 56.60] | 54.62 [53.37, 55.87] | 54.05 [52.50, 55.60] |
| 8 | 0.01 | 90% | **56.65 [55.33, 57.97]** | 55.40 [54.17, 56.62] | 55.02 [53.45, 56.60] |
| 8 | 1 | 50% | 53.11 [51.81, 54.41] | 52.92 [51.68, 54.16] | 53.14 [51.58, 54.71] |
| 8 | 1 | 75% | 53.02 [51.69, 54.34] | 53.15 [51.86, 54.44] | 53.02 [51.45, 54.60] |
| 8 | 1 | 90% | 54.01 [52.64, 55.38] | 53.80 [52.48, 55.12] | 54.11 [52.52, 55.70] |
| 16 | 0.0001 | 50% | 53.52 [52.43, 54.61] | 52.88 [51.83, 53.94] | 54.08 [52.72, 55.45] |
| 16 | 0.0001 | 75% | 54.77 [53.63, 55.90] | 53.94 [52.87, 55.01] | 54.72 [53.38, 56.07] |
| 16 | 0.0001 | 90% | 55.30 [54.17, 56.43] | 54.03 [52.96, 55.09] | 55.54 [54.19, 56.89] |
| 16 | 0.01 | 50% | 54.10 [52.85, 55.34] | 53.60 [52.40, 54.80] | 53.52 [51.95, 55.08] |
| 16 | 0.01 | 75% | 54.90 [53.65, 56.14] | 54.48 [53.28, 55.69] | 53.79 [52.23, 55.35] |
| 16 | 0.01 | 90% | 55.74 [54.48, 57.01] | 55.19 [53.98, 56.40] | 54.83 [53.26, 56.40] |
| 16 | 1 | 50% | 53.15 [51.77, 54.53] | 52.92 [51.62, 54.23] | 52.85 [51.29, 54.42] |
| 16 | 1 | 75% | 53.23 [51.83, 54.63] | 53.46 [52.14, 54.79] | 53.11 [51.53, 54.69] |
| 16 | 1 | 90% | 54.17 [52.74, 55.60] | 54.11 [52.76, 55.45] | 53.88 [52.29, 55.47] |

## Implementation

The [replica](replicate102.cpp) extends the [earlier independent solver](replicate90.cpp). It draws independent Poisson source and receiver cubes. Given the endpoints, the proposal coordinates are $(t,t-x,y,z)$ with Jacobian one. The ranges in $t$ and $t-x$ run from the least source value to the greatest receiver value for each coordinate. Each transverse range is $[-2.5,2.5]$. The largest elapsed time is 5 and the least axial displacement is 3, so the total transverse path length is at most $\sqrt{25-9}=4$. An excursion farther than 2 outside the transverse square would require more than this length to return. We reject proposals inside either cube. A cheap rejection test compares the squared distance from the transverse square with an upper bound on the product of null-coordinate increments to each end. The exact causal test requires an ancestor in the source and a descendant in the receiver. Transitivity ensures this retains every intervening point relevant to a chain between the windows.

Proposals have intensity $1.9\rho$. One uniform mark implements the six thinnings in [the plan](PLAN102.md). The code orders the retained points by $t+x$ and pushes each completed field forward to strict successors. Intersecting causal bit sets with each thinning mask gives all relevant open-interval counts. Counts above five contribute zero. Coordinates are generated in double precision. The pulse, forward solve and accumulated signed sums use long double. The solver retains the same count weights as the original design. This checks implementation and Monte Carlo uncertainty under a shared mathematical model.

The $16\times16$ raw grid also supplies the two coarser grids by summing neighbouring blocks **before** adding noise. A separate array of independent standard normal errors is drawn at each resolution. The same array is scaled for the three noise settings on that grid. The code rounds absolute noisy values in noise units, caps them at 2047 and uses integer scores. The octave score counts how many times a code at least four can be halved, stopping once it falls below four. The sign of the difference of the absolute integer pixel-centre coordinates supplies the orientation. Diagonal pixels carry zero weight.

## What precision does a decision actually use?

The calculation forms all eleven bits for the energy comparison. The other two rules can be evaluated exactly with fewer output levels. For an absolute noisy pixel value $v$, the count decision uses just the indicator of $v\ge 3.5\tau$. The octave decision uses the number of the nine thresholds $(2^j-1/2)\tau$ crossed, $j=2,\dots,10$, counting equality. Its ten possible outputs fit in **four bits per pixel**. These are equivalent descriptions of the recorded scores with the same analogue input and scale. The [checker](replicate102.py) verifies the equivalence at every half-integer boundary and integer midpoint through saturation. A uniform four-bit converter would generally give different decisions. Actual precision, cost and noise of a physical circuit remain open.

For context, on a pixel with exactly zero signal the probability of crossing the first threshold is $2\Phi(-3.5)\simeq 0.000465$. With every signal zero and independent noise, the probability that at least one of the $N(N-2)$ off-diagonal pixels crosses this threshold is about 0.37%, 2.21% and 9.90% for the three grids. This event is not a decision error rate. Opposing contributions can still cancel.

## Checks and replay

The [archive](replica102.txt) has a row per seed, with seed, draw count and frozen scale followed by 81 triples. The outer index is grid size (4, 8, 16), followed by noise multiplier (0.0001, 0.01, 1), contrast percentage (50, 75, 90) and rule (octave, count, energy) in that order. Each triple stores the sum and sum of squares of $d=d_+-d_-$, then the total number of individual ties. Each $d_\pm$ takes values $-1,0,1$. A pair contributes $1/2+d/4$ to accuracy. The checker verifies the complete seed set, sample counts, calibration and whether the integer moments and ties are jointly attainable. In particular, $|d|=1$ requires exactly one tie and $|d|=2$ permits none. It evaluates [the empirical Bernstein intervals](PRIOR102.md#how-to-interpret-a-ceiling-or-a-successful-test) with $\log(4\times81/0.01)$ and rounds limits outwards.

From this directory the first command prints all intervals and tie rates. The second also recompiles and repeats the full replication, comparing every recorded number. The original build used GCC 14.2.0 on x86-64 with the GNU standard library. Standard-library samplers and floating-point details can vary by platform.

~~~sh
python replicate102.py
python replicate102.py --replay --jobs 3
~~~

## Limits

Coverage is simultaneous at 99% for the 81 replication settings conditional on the calibration. The initial run is a separate family. The [protocol](PLAN102.md) repeats decisions only. This replication does not independently estimate the original 30 ceilings, a minimum detectable contrast, an optimal decoder or sensitivity under a different noise model.
