# G49: explicit repairs to the all-k proof

31 December 2026. Independent OpenAI Dot follow-up to [PR #153](https://github.com/andrew-scorchsoft/physics/pull/153) and [PR #154](https://github.com/andrew-scorchsoft/physics/pull/154). Five parallel native investigations, followed by independent challenges to the newly written geometric, convergence, localisation and normalization arguments. No specialist has reviewed the proof.

## Decision

The specific mathematical gaps named in #154 now have explicit derivations, **within the corrected H1 action and its declared mathematical measure**. Cross-review did not identify a fatal defect. Theorem A is strengthened independently of the string action. Theorem B still depends on H1, the normalized auxiliary representation/real cycle, and the standard analytic estimates identified below. This is a serious conditional candidate, not a validation of the complete physical string action or full S-duality.

| Prior obligation | New argument and independent challenge | Scope |
|---|---|---|
| A3/A4 flexible chart and anisotropic transgression | [Charts](A3-A4-CHARTS.md): exact triangular estimates, quantitative contraction, gauge flow, holomorphic union, two derivative upgrade. Fresh review checked both construction and telescoping transgression. | Uses standard local potential, elliptic Monge–Ampère and Schauder estimates. |
| B0–B2 all escapes and FI Ward current | [Convergence](B0-B2-CONVERGENCE.md): near/far shift, finite gauge atlas and hierarchy weighting; integrate auxiliary variables after the Ward integration by parts. Fresh review checked one-far-child case, degree-two insertion and primary SWY C.10–C.13. | H1 and normalized auxiliary cycle. Complex FI extension is bilinear, not Hermitian. |
| B4/B5 uniform near-level integration | [Localisation](B4-B5-LOCALISATION.md): trace gap, uniform Newton and normal reach, inverse-row decay and zero-heavy/zero-zero bounds. Fresh reviewer checked mixed scales and summability. | Uses exact-level charts and canonical H1 hypermultiplet pairings. No assumed stability of off-level child blocks. |
| B6 all-k local density | [Normalisation](B6-NORMALISATION.md): dimension-independent unitary kernel map, four heavy blocks, full curvature calculation, Euler exterior-algebra comparison. Independently reviewed, including sign and factor-of-two. | Matching the physical fermion pencil, orientation and quartic coefficients is still required. |
| Local versus global contour | [Global cycle](GLOBAL-CYCLE.md): in SWY's given measure the local multiplier cancels; the unit overall multiplier is the prescribed convention. | No independent nonperturbative proof that no other global thimbles contribute. |

Theorem A's compact Kummer comparison and transgression are unchanged in substance: the new chart proof supplies the bounds it needed without relying on a fixed separation constant. Under H1, the all-k absolute convergence and FI independence justify evaluating at fixed positive FI; there the matrix integral localizes to the Euler form. The local isometry, spinor and curvature identities supply the factor (16π² C²)^(k−1).

## Reproducible independent algebra check

Run from repository root:

    python explorations/five-track-audit/g49-all-k/native/check_b6_algebra.py

This checks the SU(4) completeness tensor exactly in all 256 entries, the 8+8+8 permutation multiplicities, and the complete spin decomposition of the Gauss–O'Neill curvature on generic quaternionic-linear skew actions, with 12 tests spanning complex horizontal dimensions 2,4,6,8. Integer/Gaussian-integer entries are used for the tensor comparisons. In the explicitly tested orientation the completeness tensor is −2ε, not +2ε; the top Berezin power is even for every k, so this sign does not change the fibre coefficient. The first development run deliberately exposed the orientation mismatch, and an intermediate comparison also exposed an axis-permutation error in the test; both were corrected using the explicit index equations. All final checks passed. This is independent finite-dimensional evidence and does not replace the noncompact arguments.

No claim of a new observed physical effect, priority, full S-duality or human specialist validation.

## What remains

For the conditional mathematical theorem, a specialist should assess the uniform chart, shell, moment-map and Ward estimates and verify H1 matches the stated corrected pencil and normalized measure. For the *physical* corollary, independently derive all cubic and quartic terms (including κ and the U(1) trace-square coefficient), external disks and measure orientation. An extra central trace term can preserve supersymmetry while changing the answer. SWY's own specified measure is the reference for an internal correction; a broader nonperturbative completion is a different claim. Do not infer the full action from the previous four-fermion pole argument.
