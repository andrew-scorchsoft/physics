# An interior signal on a finite sprinkling

D90 · 27 December 2026 · NUMERICAL · [Initial protocol](https://github.com/andrew-scorchsoft/physics/blob/be959ce61faa3f2ad310031da1b11e8e5c213bb5/explorations/detector-threshold/PLAN90.md) · [Higher-density follow-up](https://github.com/andrew-scorchsoft/physics/blob/6b68286559a4009bab7b05f94df1cede87c4258c/explorations/detector-threshold/HIGH90.md) · [Prior work and information bounds](PRIOR90.md)

A receiver can distinguish two smooth changes in the gap at finite density in this model. A large overall change is easier than a directional one. The initial directional test was just above chance and missed 55%. A predeclared secondary design at higher density exceeded 55% even after accounting for the other designs tested.

## A test without endpoint information

Keep the G21 count inverse, $R=4,L=1$ and original pulses. In lab window units use the [smooth ramps of the plan](PLAN90.md), zero outside $0.55<t<3.45$ and one for $0.75\le t\le3.25$. Both signs give intensity $\rho$ in both windows. Given only all the source and receiver coordinates the best equal-prior accuracy is exactly 50%. For the directional comparison take
$$
 m_\pm=1\pm0.9\,w(t)\tanh(12Q),\qquad Q=4(z^2-y^2).
$$
For reversal multiply the term after the sign by $\tanh(4(t-2))$. For the two uniform transverse controls replace $0.9\tanh(12Q)$ in the first experiment by $0.9$ or $0.25$. The physical outputs receive independent centred Gaussian errors of SD $\tau$. These are fixed, sometimes large, artificial contrasts and prescribed output precision. They use $T=\rho^{1/4}$, $X=T$, with $L$ fixed. They cannot calibrate the $b/X$ limit or any astronomical prediction.

Use one draw, no raw coordinates and no knowledge of the other member of the simulated pair per decision. Swapping axes changes the directional sign and preserves the standard pulse and order. A directional test therefore requires channel labels in a specified frame. The eight positive channels use disjoint bands in $0<Q<1$, weighted by the sign of $z$, plus mirrors exchanging $y,z$. Ramps over the outer 5% on each side of each band taper the gain to zero. The test assumes these fixed smooth weights can be implemented. There is no pixel or calibration model.

## First experiment

Percent correct with simultaneous 99% bounds at $\tau=10^{-10}$. Include all ties and empty samples. The count compares numbers of absolute outputs above a trained threshold. The energy compares sums of squares. The scalar rule chooses the denser gap above a trained magnitude threshold.

| Single-sample decision | $\rho=12$ | $\rho=24$ |
| --- | ---: | ---: |
| Primary directional count, wider bands | 51.028 [50.589, 51.468] | 52.124 [51.010, 53.238] |
| Direction, broad pair energy | 51.410 [50.742, 52.078] | 53.223 [51.604, 54.841] |
| Direction, v7 band energy | 51.567 [51.026, 52.108] | 52.954 [51.599, 54.309] |
| Early/late reversal, v7 band energy | 50.957 [50.423, 51.491] | 52.063 [50.697, 53.429] |
| Overall change of 90%, scalar | 73.033 [72.300, 73.767] | 85.321 [83.831, 86.811] |
| Overall change of 25%, scalar | 55.643 [55.010, 56.275] | 59.741 [58.112, 61.370] |

The primary test was at density 12. None of the directional or reversal intervals clears 55% here. The weak scalar lower endpoint at density 12 clears it by only 0.010 percentage points. The reversal's segment average is zero. The finite test does not measure the subleading covariance of [ODD91](ODD91.md) or validate its coefficient.

The [analysis](check_interior.py) uses 8,192 and 2,048 training pairs, then 32,768 and 8,192 fresh test pairs respectively. Thresholds maximise training accuracy on the stipulated grid, smallest breaking ties. Scalar thresholds were $10^{-8}$ and $10^{-7}$ respectively at both noise levels. The program reports 80 quantities within the allowance of 128, including the noise sensitivity and ceilings.

## A second test, at density 64

Motivated by the initial results, the [next plan](HIGH90.md) used new seeds and no training. It restricted the comparison to direction with no time reversal and specified the broad energy test as primary. It also specified equal bands of width $1/8$ in $Q$ and a sum of $\log(1+|\text{noisy output}|/\tau)$ on each side. Large amplitudes can dominate energy, while logarithms allow more channels to contribute. The two scores agree for a single pair. There were 16,384 draws and nine simultaneous quantities including the noise ceiling.

| Gains | Energy, % | Sum of logarithms, % |
| --- | ---: | ---: |
| Broad pair | 55.081 [54.029, 56.133] | same |
| v7 bands | 56.104 [55.227, 56.980] | 53.973 [53.311, 54.635] |
| Wider partition | 53.802 [52.859, 54.746] | 54.248 [53.536, 54.961] |
| Equal bands | 53.732 [52.761, 54.704] | 57.483 [56.692, 58.273] |

Two secondary comparisons clear 55%. The primary interval includes 55%. This shows feasibility at density 64 for the stated contrast, frame and output noise. It identifies neither the lowest viable density nor an optimal design.

## How much precision matters

Write $\Delta_j$ for the difference in the two coupled contributions to the ordinary physical reading from receiver point $j$, and $f$ for the vector of receiver gains. For disjoint gains of peak at most one, $\|\sum_j f_j\Delta_j\|_2\le\sum_j|\Delta_j|$ where $f_j=f(\zeta_j)$. Conditional on each complete coupled geometry the two means have this distance bound. Adding independent errors of SD $\tau$ to the coordinates, then averaging the optimal Gaussian success bound over geometries, gives the [all-decision ceiling](PRIOR90.md)
$$
 \mathbb E\,\Phi\left(\frac{\sum_j|\Delta_j|}{2\tau}\right).
$$
At SD $.0096$ its upper confidence limits were at most 50.078% across the four profiles at density 12, 50.316% at 24 and 50.280% for the direction experiment at 64. This excludes 55% for **all** such disjoint designs there under the simulation assumptions. The same ceiling is loose at $10^{-10}$. The SD $.0096$ came from a different limiting exercise in [NOISE87](NOISE87.md).

## Sampling, uncertainty and reproduction

[interior.cpp](interior.cpp) draws both endpoint processes once. For $u=t+x,v=t-x$ take the rectangle between source minima and receiver maxima in each coordinate. If its sides are $a,b>0$, use transverse half-width $1/2+\sqrt{ab}/2$. Any connecting path via a point outside the window range in $y$ must cover at least $2(|y|-1/2)$ there. Its transverse travel is at most $\sqrt{ab}$ by Cauchy–Schwarz on the two null displacements. The same holds for $z$. Draw Poisson proposals at $2\rho$ with Jacobian $1/2$, excluding both windows and rejecting points outside all connecting diamonds. Transitivity retains every intermediate count on every contributing path. Thin by shared marks. Intersect strict predecessors and successors with each mask for the open interval counts. At $L=1$ counts of six or more have weight zero. The first draw of each block is checked against D61. [higher.cpp](higher.cpp) retains the two relevant masks at 64.

For decisions $d_\pm\in\{-1,0,1\}$ use $1/2+(d_+-d_-)/4$, giving half credit for ties. For $n$ independent pairs and sample variance $v$ of the paired score use the [empirical Bernstein bound](PRIOR87.md) with half-width
$$
 \sqrt{2vc/n}+7c/[3(n-1)],\qquad c=\log(4M/.01).
$$
Use the same width-one bound for the ceilings. Each experiment separately has 99% simultaneous coverage under its sampling assumptions, $M=128$ and $M=9$ respectively. Confidence limits are rounded outwards. They cover sampling uncertainty assuming independent draws, not arithmetic or implementation errors.

~~~sh
python check_interior.py
python check_higher.py
# Full replay, each in a fresh directory
python check_interior.py --run /tmp/interior-replay --jobs 4
python check_higher.py --run /tmp/higher-replay --jobs 4
~~~

Run from this directory with NumPy, Python and GNU C++17. Standard-library random sequences can vary by platform. [Initial blocks](interior_blocks.txt) give density, seed and pair count followed by sums and sums of squares. The first 12 rows per block index direction versus reversal, SD and gain (broad, v7, wider). Each has 24 magnitude thresholds then energy. The next four rows are the stronger then weaker scalar control at the same SDs, with an unused final column pair. Four rows give the ceilings for the three SDs. [Follow-up blocks](higher_blocks.txt) give seed, then moment pairs in table order, then the noise ceiling.

[Independent replication](REPLICATE90.md) used new seeds, a different sampler and long-double accumulation. At density 64 the equal-band log comparison cleared 55% again, at 57.03% on 8,192 pairs. The v7 band energy interval included 55% in replication. The strong scalar result replicated at both low densities and the weaker one cleared 55% again at 24 alone.

A practical question remains. How does the minimum viable contrast change when the smooth gates must be implemented with a finite pixel grid and a calibrated error model?
