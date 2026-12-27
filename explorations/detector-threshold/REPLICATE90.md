# Independent simulation of the interior test

D90 · 27 December 2026 · NUMERICAL · [First plan](PLAN90.md) · [Higher density plan](HIGH90.md) · [Information checks](PRIOR90.md)

We kept the original training thresholds, changed the seeds, sampler and forward solve, and included all draws. The following percentages use an independent Gaussian error of standard deviation $10^{-10}$ on each physical output, with simultaneous 99% empirical Bernstein intervals within the replication of the first plan. Limits are rounded outwards.

| Profile and rule | Density 12, 32,768 pairs | Density 24, 8,192 pairs |
| --- | ---: | ---: |
| Scalar 0.90, magnitude | 72.89 [72.16, 73.63] | 85.13 [83.64, 86.63] |
| Scalar 0.25, magnitude | 55.44 [54.80, 56.07] | 59.59 [57.97, 61.21] |
| Direction, wider channel count | 51.07 [50.62, 51.52] | 51.78 [50.66, 52.90] |
| Direction, broad energy | 51.61 [50.94, 52.28] | 52.73 [51.09, 54.37] |
| Direction, v7 band energy | 51.39 [50.84, 51.93] | 53.33 [51.95, 54.70] |
| Reversal, v7 band energy | 51.05 [50.51, 51.60] | 51.82 [50.45, 53.20] |
| Reversal, wider channel count | 50.55 [50.10, 50.99] | 51.32 [50.14, 52.49] |

The strong scalar clears 55% at both densities. **For the weaker scalar at density 12 the replication interval crosses 55%** even though its estimate is close to the original. At density 24 the weak scalar clears the target. The primary directional comparison separates from chance at both densities and falls short of 55%. The reversal can also be detected in this finite experiment. These results cannot establish a finite-density threshold or a rate in the segment law.

## Direction at density 64

We then repeated the [higher-density plan](HIGH90.md) with **8,192 independent pairs** and no training. This table gives percentages and simultaneous 99% intervals for that replication at noise SD $10^{-10}$. We repeated all eight decisions. The bounds on arbitrary decisions were checked analytically in [PRIOR90](PRIOR90.md), without repeating their numerical evaluation.

| Design | Energy | Log score |
| --- | ---: | ---: |
| Broad pair | 54.77 [53.22, 56.33] | 54.77 [53.22, 56.33] |
| v7 bands | 55.88 [54.55, 57.20] | 54.30 [53.27, 55.34] |
| Wider bands | 53.61 [52.19, 55.02] | 53.97 [52.91, 55.03] |
| Equal-width bands | 53.93 [52.48, 55.38] | 57.03 [55.85, 58.21] |

**The equal-width log score clears 55% again.** The primary broad energy rule remains inconclusive at 55%. The v7 band energy estimate lies close to the original, but this replication alone misses the required lower bound. Keeping both decisions on the same draw lets us check that the two broad comparisons always agree in their recorded block moments, as required for one pair.

## Independent implementation

[replicate90.cpp](replicate90.cpp) generates independent Poisson counts and uniform coordinates in both cubes. Conditional on these endpoints, it samples a rectangular box in $(t,t-x,y,z)$ at rate $1.9\rho$. The time range runs from the earliest source to the latest receiver, the $t-x$ range from the least source value to the greatest receiver value and both transverse ranges are $[-2.5,2.5]$. The Jacobian is one. Both null coordinates increase along any causal path and [the triangle bound](FINITE87.md#why-use-a-different-contrast) gives the transverse limits. The code rejects both cubes, keeps points with a source in their past and receiver in their future, then applies common uniform marks for thinning. Empty and disconnected samples remain in the denominator.

The code uses the 32-bit Mersenne Twister, orders points by $t+x$ and checks both null increments and the squared transverse displacement. It builds the whole order before pushing each completed field to its successors. Open interval counts are the population counts of the intersection of the two causal bit sets and the current thinning mask. Only counts zero through five contribute at $L=1$. The implementation uses long double for pulses, field propagation and accumulation. Both programs use C++ library distributions and count intersections, so this checks different sampling and numerical implementations of the same model. It does not check the physical assumptions.

The low-density thresholds came from the original training sample. They appear in the threshold function of the independent program. We kept errors common across signs and profiles within each draw. Each gain in a family has an independent error. For the wider profile at density 24 the threshold changes from $10^{-9}$ to $10^{-10}$ at the lower noise level.

## How to check the table

The [archived blocks](replicate90.txt) contain density, seed, draws, profile, noise exponent, gain, cut, sum and sum of squares. Profiles 0–3 are the strong and weak scalar, direction and reversal, respectively. Gains 0–4 are scalar, wider, original bands, broad and equal-width bands. A positive cut denotes an absolute threshold. Zero denotes energy and $-1$ the log score. For $d_\pm\in\{-1,0,1\}$ the last two columns store moments of $d_+-d_-$, four times the advantage over chance. [replicate90.py](replicate90.py) uses group sizes 128 and 9 in the two simultaneous bounds, as in the respective plans. These conservative intervals cover sampling uncertainty only. The two plans and their independent replications each have their own coverage.

Run from this directory. To replay all samples use a fresh temporary directory. Standard-library random distributions may differ across platforms.

~~~sh
python replicate90.py
d=$(mktemp -d)
c++ -O3 -std=c++17 -march=native replicate90.cpp -o "$d/check"
"$d/check" 12 1290100 32 1024 > "$d/data"
"$d/check" 24 2490100 16 512 >> "$d/data"
"$d/check" 64 6490100 32 256 >> "$d/data"
cmp "$d/data" replicate90.txt
python replicate90.py "$d/data"
~~~
