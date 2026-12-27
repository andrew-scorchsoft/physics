# Gravity 13 version 8 review record

27 December 2026 · AI-assisted candidate proof for external review. No specialist review or formal proof verification.

[Appendix J](../weak.tex) · [Working proof](../../../../explorations/named-problems/final-checks/typical-values/weak/README.md) · [Literature search](../../../../explorations/named-problems/final-checks/typical-values/weak/wprior.md)

## What connects the two calculations

Separate readers compared the lower bound of Theorem 4, the weighted estimate of [D51 COUNTS, §5](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/typical-smearing/COUNTS.md), and the displacement law of [D51 POINT](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/typical-smearing/POINT.md). The lower-bound audit revisited the boost separation and the size of the restricted chain set in Appendices B and C. The upper-bound audit checked the D49 mean and interior estimates, including the cancellation for a changed count, the powers of the intensity, and the norm comparison for every order. A separate review covered the Gaussian input. Appendix J links the versions of the working proofs used. These dependencies matter even though the detector conclusions themselves are unnecessary.

The conventions differ by a factor of ε in the response. Restoring that factor, integrating in the receiver and using the ordered Poisson isometry gives (J4). The limiting squared norm of one visited step is c²/λ². Thus c is half the exponent coefficient for the second moment in Theorem 4. The pole test for the true-volume response alone would not suffice for counts.

## What could break the point argument

- Integrated estimates need not hold at an individual receiver. The upper bound uses a shell of proper-time width 1/(L²T³) and compares every Poisson mass. The lower bound for typical magnitudes uses the Gaussian estimate only after integrating over an independent displacement.
- An inserted configuration and a selected one have different laws. A separate reader checked concentration of eligible pair counts, overlap of the thin diamonds and the removal of the selection and void conditions before using the unconditional majorants.
- A skipped point still changes an edge count. For the four-bit coefficient the two single skips, two distinct jumps and a shared vertex must all be included. Keeping the time discount on the jumps reduces their combined normalised expectation to order 1/(L log³ L), smaller than the retained threshold by a factor of 1/√log L.
- The comparison must have coefficient one on the child probability. The expectation argument then sums errors on one shrinking branch. A fresh reader checked the altered angular windows, cutoff in spacing units, block counts, arbitrary exterior boosts, summability and the reverse norm inequality for the RMS limsup. A further reader checked the combined appendix and suggested making explicit where the dominating product measure enters.
- Equation (J1) controls a supremum of marginal failure probabilities. It does not give simultaneous control over all times on one cloud. The explicit two-sided error term applies only to the RMS limsup.

## Independent checks and limits

The companion [stability calculation](../../../../explorations/named-problems/final-checks/typical-values/weak/upweak.md) verifies the hypotheses for K7 as well as K5. The [coefficient calculation](../../../../explorations/named-problems/final-checks/typical-values/weak/upweak_enclose.md) integrates the squared spectral primitive. An early draft would have discarded odd terms involving a variable primitive remainder. The corrected version bounds that entire remainder in absolute value outside polynomial integration. A separate reader checked this correction, the disc-transform identity, contour and integer enclosures. Raising the degree and tightening the tolerance produced nested intervals. A floating-point quadrature agreed.

[An exact finite test](../../../../explorations/named-problems/final-checks/typical-values/weak/weak_switch.py) uses two groups on each side. It checks (J9) in 768 cases over three signed sequences, four boundary choices, four pairs of groups and sixteen assignments of other bits. Every central contribution is nonzero. This checks algebra, not probabilities or asymptotic rates.

No claim about priority rests on these checks. The leading weak-noise coefficient leaves open the exact rates at any specified positive smearing, the onset and the signal from an initial layer measured by a tube median. The results give no direct observational prediction.
