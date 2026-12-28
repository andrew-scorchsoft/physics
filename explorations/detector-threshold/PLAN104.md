# Testing joint readings and a duration estimate

D104 and D105 · 27 December 2026 · Follow-up to [the separate-view ambiguity](ALLVIEWS103.md) and [two-separation inversion](TWO103.md).

## D104

A common sprinkling is essential. Compare centred mixed covariances, each divided by the product of the **ordinary homogeneous** standard deviations at those poses. Test a fixed nonzero difference in directions before moving to angles shrinking with $X$. Rule out a useful signal at this order if the whole normalised overlap is $o(1/X)$ or if the difference between the two histories is that small even with appreciable overlap. Equality of the two marginal variances alone says nothing about this test.

Reject any comparison that clips the temporal support, uses a spatial cutoff in the measured region, or only polarises two receiver gains on one unchanged source. Check that the use of two tilted frames preserves mark ordering. Keep the end count terms. An approximation only good to $o(1)$ in relative covariance cannot answer the question.

## D105

Use the ordinary variance and the centred $q=z^2$ channel of [the turned pair](TURN103.md) as benchmarks. Compare the estimation of $A_2$ for unknown nuisance moments under a common peak constraint and equal per-channel additive noise in homogeneous units. Count independent signal and reference draws separately. Keep the correlation between gains and any use of the same data for normalisation. State any known input scale, noise law and design assumptions.

The weak limit alone is insufficient. A rare, very large reading can carry enough variance to corrupt the $1/X$ comparison. Reject a sampling guarantee that silently assumes bounded fourth moments of the entire inverse, a perfectly known reference, or a known asymptotic onset. The bias from using the limiting response and the sampling error of a finite covariance are distinct. Any calculation for an ideal apparatus must be labelled separately from a test of the sampled inverse. No experimental data or physical sensitivity forecast is involved.
