# Gravity 13 version 6 review record

27 December 2026 · AI review only. No specialist has checked the argument.

## The mathematical claim

[Theorem 13 and Appendix H](../limit.tex) concern a unit point source and a specified endpoint. The signed response can vanish. The raw log rate converges in probability with the convention log 0 = −∞. The finite moment statement uses log(1+|F|).

The main obstacle is cancellation. With one intervening vertex and weights U(0) = 1, U(1) = −1, the direct and two-step paths sum to zero. The positive-path comparison fails. Appendix G gives a one-sided split with boundary differences. H.1–H.6 supply the reverse comparison needed at the ends of a slightly longer interval, with an arbitrarily small fractional loss in log magnitude.

## What changed under review

Two independent readings identified the same gap. The past tip of the final incoming edge can extend below the lower time face of the box when the first crossing is close to that face. The old neighbour test missed those candidates. In H.3 the enlarged box now starts one time unit earlier. This contains the whole cut tip, whose duration is a negative power of S. The number of tested neighbours has the same order. The direction argument also uses a fixed reference location chosen before seeing candidate positions and an invariant dot product to handle large boosts of the exterior edge.

Two fresh AI readers checked the corrected proof and found no further gap. The checks covered the following steps.

- In H.2 and H.5 the right toggle restricts which vertices can contribute. Counts may still depend on points outside the core. The mixed differences must retain paths jumping over the target.
- H.3–H.6 require simultaneous control over possible stopping cubes. Target bits are exposed in projection order. The final estimate conditions separately on everything except the selected red bits. Conditioning on the previous successes at that step could invalidate the estimate.
- H.7 uses the two different durations for the successive couplings. The split errors carry the fractions of descendant leaves, so the bound uses a sum down one branch. A subsequence realising the limiting upper mean controls the lower tail, and the mean then controls the upper tail.

## Independent calculations

[Upper bounds](../../../../explorations/named-problems/final-checks/typical-values/bounds.md) use directed decimal rounding and a separate integer calculation. Both give all eight strict inequalities. At ε = 0.03 both kernel integrals are below 0.986 at the stated thresholds. These checks bound the exponent from above. They cannot tell us its value.

[Matched fits](../../../../explorations/named-problems/final-checks/typical-values/comparison.md) use the published data. An independent calculation selected elements explicitly, sorted the samples to obtain medians and recomputed the regressions. All 60 slopes agreed to four decimal places. A cross-check against the table corrected a transcription in Section 5. The eight-layer slope with the absolute value taken just after the bin median is −0.0853. These fits and the earlier finite identity checks cannot establish the limit in Theorem 13.

The source and compiled paper agree on the theorem and numerical inequalities. The most useful next independent check would be a specialist reading of the two exposures in H.6 and the uniformity in the boundary geometry in H.1–H.4.
