# Additional forward test of the volume mechanism

29 December 2026, after the count freeze. The first three of eighteen **count** runs at .03 have been scored separately. The present holdout is the six .05 runs at 6000, seeds 1329300–1329305 from FREEZE.md, not generated yet. No changes to P52. The numbers below come from deterministic radial integration. Use **unrounded analytic volumes** and prescribed layer, never count or table fields. No parameter estimated from the new simulations.

Compute the square root of the sum of squared fields across the six clouds in each exact tube window, divided inside the square root by six times the expected Poisson occupancy of that window. This gives a square with the intended Palm expectation without assuming field/count independence. Keep empty samples as zero. All windows are as in FREEZE.md.

1. Predict all sixteen nonterminal amplitudes (both lists, windows 1–8) within 20% relative to the 60-grid predictions in theory.csv. A single miss fails the joint forecast. Check W9 separately with the same tolerance.
2. Predict the minimum in W2 or W3 for six layers and W2–4 for eight, with W8/W3 exceeding 2.0 and 1.6 respectively. Score jointly, fail if either misses. A tie spanning the stated range boundary fails. No inference that any field follows its mean.
3. Report direct comparison with zero-noise RMS of the deterministic mean as a non-fitted control. Report the same checks at .03 (descriptive due to related count data). Full precision, no reselection. Missing, nonfinite or invalid data or a broken quadrature check (40 vs 60 relative RMS change above .01) makes that test inconclusive.

The 20% criterion is a predictive tolerance, not a confidence bound. The layer norm estimates bound a theoretical approximation, not the realised Monte Carlo variation. The incorrect cone sampler of an older forecast and the initial failed spectral cut at 16 are documented separately.
