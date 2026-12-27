# Gravity 13 version 7 review record

27 December 2026 · AI review and computer-assisted inequalities. No external specialist review.

[Appendix I](../signed.tex) and the [calculation record](../../../../explorations/named-problems/final-checks/typical-values/d48.md) give the same argument. The numerical inputs are the prescribed decimals, with the harmonic normalisation. The certificate addresses a point response at one fixed smearing.

## What could have invalidated the result

- Ordinary and inserted vertices have different density factors. Two independent readers rederived the last-edge recursion and its factors. A visited mark contributes one extra square root of the smearing parameter. Marks skipped in an edge need only be ordered in coordinate time. Requiring them to form a causal chain could lose terms.
- The translation of the final marks must preserve their order up to reversal. The prefix is extended by zero and the restriction on the output time is dropped only for the norm upper bound. The cost of a shared interval includes the factorial for the ordered marks.
- The two interval lengths are equal only after taking the norm inside the proper-time integral. The readers independently checked the transverse-disc calculation, midpoint integration and factors of the hyperboloid measure. They found no gap.
- A spacetime integral alone could miss rare time slices. Two readers derived fixed-time bounds by comparing Poisson masses. The ray argument uses arrivals from the future of the source only. The revised argument for the supremum and this restriction were checked separately.

## Numerical cross-checks

The absolute-weight roots were checked with an independent Poisson summation and Bessel quadrature. The signed transform audit covered the complex logarithm, the integrated series remainder, the interpolation error and the high-frequency bound. Direct quadrature at selected frequencies agreed within the precision needed here.

An independent implementation in rapidity using Gaussian quadrature and derivatives by the product rule gave 0.977473 and 0.980953 for the two sufficient-test sums at the upper trial values. The outward upper sums in the proof are 0.986067 and 0.988060. Readers checked both rounding directions and the omitted tails. Only the integer bounds enter the proof. There is no formal verification of the mathematical reduction.

The lower sums apply to a sufficient test. They cannot be turned into lower bounds on the field's growth rate. A quantitative lower bound on the typical rate remains the main missing piece.
