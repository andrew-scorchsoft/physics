# Reading the axis with square pixels

D102 · 27 December 2026 · NUMERICAL · [Frozen protocol](https://github.com/andrew-scorchsoft/physics/blob/d090ced800a3dcce9f80ff83888502865b3bb7f4/explorations/detector-threshold/PLAN102.md) · [Prior work](PRIOR102.md) · [Independent replication](REPLICA102.md)

A finite grid preserves a detectable signal. At 90% contrast a 4 by 4 array gives an accuracy above 55% in both experiments. The primary test on an 8 by 8 grid at 75% contrast separates from chance but does not establish 55%. None of our lower contrasts cleared 55% with the required interval. This supplies no lower bound on the contrast needed by another rule.

## What the receiver sees

Keep the [finite cube experiment](FINITE90.md) with $R=4,L=1,\rho=64$. In the gap the two equally likely intensities are $\rho(1\pm c w(t)\tanh(12 Q))$ with $Q=4(z^2-y^2)$. The same endpoints, proposals and noise serve both signs. Each decision sees only the noisy digitised image of one evolution. Coordinates, counts and point contributions stay hidden. The ordinary scalar has the same distribution for the two signs by exchange symmetry.

The median raw eight-by-eight Euclidean norm of 1,024 homogeneous waves was $S=6.1601583228529615\times10^{-6}$. We retained this value throughout. The expected sum of squared Gaussian errors across the full array before digitisation is $(\alpha S)^2$ for each side length $N$, with independent noise SD $\tau=\alpha S/N$. At $\alpha=0.01$, this is approximately $1.54\times10^{-8}$ per pixel for $N=4$, and $7.70\times10^{-9}$ for $N=8$. Both the contrast and noise budget are artificial. A physical detector would need its own calibration and response model.

Assign each pixel a sign according to the larger absolute transverse coordinate of its centre. The main rule rounds the absolute noisy sum in noise units, saturates at 2047, then awards one point for reaching four and one more per doubling. The receiver chooses the larger of the two group totals. Both diagonals contribute zero. Only **eight** of the sixteen pixels enter the small-grid decision. Nine thresholds give ten possible scores, so four bits after a nonuniform conversion suffice per contributing pixel. This assumes the same analogue input. A uniform four-bit converter could change the decision. Even one threshold at $3.5\tau$ suffices for a detectable effect. The [replica note](REPLICA102.md) checks these identities.

## Held-out results

Percentages at $\alpha=0.01$. Intervals are simultaneous at 99% within each column separately, conditional on the calibration. The solvers use different proposal boxes, random streams, orders and accumulation precision. They share the mathematical model. Ties score half.

| Grid | Contrast | Rule | 16,384 pairs | Replication, 8,192 pairs |
|---|---:|---|---:|---:|
| 8 by 8 | 75% | Doubling, primary | 55.524 [54.649, 56.399] | 55.283 [53.97, 56.60] |
| 8 by 8 | 50% | Doubling | 54.086 [53.217, 54.956] | 54.596 [53.31, 55.88] |
| 8 by 8 | 90% | Doubling | 55.907 [55.030, 56.784] | 56.650 [55.33, 57.97] |
| 4 by 4 | 90% | Doubling | 56.084 [55.162, 57.005] | 56.485 [55.10, 57.87] |
| 4 by 4 | 50% | One threshold | 53.253 [52.444, 54.062] | 53.409 [52.18, 54.63] |

The two doubling comparisons at 90% above were the **only** cases whose lower limits exceeded 55% in both experiments. The eight-by-eight doubling test at 90% and $\alpha=0.0001$ cleared the target only in the original sample. Four-by-four energy at 90% and $\alpha=0.01$ cleared it only on replication. Every one of the 81 planned rules and settings cleared 50% in each family. These comparisons reuse draws. They are neither 81 independent replications nor evidence of an optimal grid. Changing $\alpha$ also changes the conversion and saturation thresholds.

## What larger errors rule out

For any receiver with disjoint gains bounded by one and fixed **per-channel** SD 0.0096 the [coupling bound](FINITE90.md#how-much-precision-matters) gives simultaneous upper confidence limits 50.254%, 50.290% and 50.320% for 50%, 75% and 90% contrast respectively. This much larger absolute SD is a separate stress test. In the calibrated cells the raw pixel distance bounds were loose. None ruled out 55%. The 30 bounds were evaluated only in the first experiment.

## Reproduction

Run in this directory with NumPy, Python and GNU C++17. Random sequences can differ across platforms.

~~~sh
python check_pixels102.py
python replicate102.py
# Optional full replay
python check_pixels102.py --run /tmp/g21-new-pixel-run --jobs 4
python replicate102.py --replay --jobs 3
~~~

The [main solver](pixels102.cpp) uses the D90 null-coordinate box and mask intersections. Each block checks its first draw against separate per-mask solves. The [calibration rows](calibration102.txt) contain a seed and 128 norms. The [test rows](pixel_blocks102.txt) contain the seed and pairs of sums and squared sums, with outer indices contrast, width, noise in increasing order, then doubling, count, energy and pixel ceiling. The three disjoint bounds come last. The [main analysis](check_pixels102.py) and [replica analysis](replicate102.py) print all comparisons from the unrounded summaries. The empirical Bernstein families have sizes 111 and 81. The intervals account for sampling uncertainty conditional on the frozen scale. They do not cover software errors or the variability of repeating calibration.

## What remains open

How much of the gain survives a fixed physical saturation voltage when the noise changes? A comparison should also fix the readout cost before testing and distinguish results for particular decision rules from an upper bound on all possible decisions.
