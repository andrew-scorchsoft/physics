# Observer tests · 27 December 2026

Starting point ad1eeb1, after PR 58. Branch research/horizon-observers. Claim 90c28ce. The active pixel and geometry experiments D102–103 belong to a different branch. The following are analytical tests and synthetic checks. There is no observational dataset or empirical prediction here.

## Failure tests before calculation

* D96. The old interior-data impulse proof does not prepare a detector from the exterior. Check if a freely falling clock with a bounded entry velocity even fits in the controlled domain. Separate a fixed-duration response from any shrinking sample. Track both radial and angular tides. A large Ricci scalar alone settles neither.
* D97. Check the missed direction against the source, then test the chain subcount. If the weight is a total derivative again, try a different order relation. Check whether calibrating the slice gives away the answer. A calculation in expectation has to survive fluctuations on one sample.
* D95. The bounded-lag proof cannot simply be iterated. Test the energy that can scatter back from the distant outgoing pulse. If only a weaker tail estimate is available, separate the time ranges explicitly. An infinite-duration infimum is different from comparing every individual waveform as in D92.
* D98. Allow arbitrary slopes and positive focusing between readings, including arbitrarily narrow concentrations. Test exact samples and boxes. Require the signed inequality for all compactly supported tests on the specified interval. Do not substitute a bound on the negative part or claim any particular quantum state.

Literature screens and independent calculations are being performed in parallel across the four questions.

## Checkpoint 2 · What failed

* **D95.** The straightforward time bound on the outgoing packet stops at sublinear delays. Even its better transport bound has the same order in time norm as the desired absorption amplitude. The time variation is much smaller. Subtracting that contribution inside the energy identity closes the estimate uniformly. An unscaled derivative bound allows a terminal layer. Treating it as a forced zero trace would incorrectly predict the Dirichlet value at zero lag.
* **D96.** G30 alone supports no fixed detector segment after the crossing. We needed a quiet extension of fixed width. Reusing the old launch time fails at equal amplitudes. In the retimed experiment the invariant can stay bounded while the measured component becomes large. Integrating the signed radial term alone misses the transverse kick.
* **D97.** FALSE at first order for the originally proposed both-far pair, and for merely changing the labels without using order. Both alternatives cancel. The final search found the mixed observable itself implemented in 2024. The surviving result is its curvature sensitivity. A varying spacetime density permits an exact conformal ambiguity.
* **D98.** Dropping the positive part of the curvature changes the question. For the full signed bound a dual test optimised across all cuts blocks arbitrarily narrow compensation. The zero infimum does not imply a smooth solution at zero. Two readings 1 and 2 with unit spacing and collars already separate them.

## Checkpoint 3 · Handover, 27 December 2026

Start at [the result index](README.md). The previous PRs 51 and 58 were merged before the four-direction continuation. Keep [review history](../independent-review/REPAIRS.md) and original manuscripts intact. We have not touched the parallel charge, Bell or pixel experiments. No observational dataset, prediction, external communication or specialist evaluation. Check active branches and any new comments again before continuing.

* 315b965 and ec98310 record the independent order calculations and signed test. 87c4f1d adds the nonlinear tail, detector and checks. cb007c7 includes the endpoint law and corrected credit. 74f4f0c adds the drafts. a5c1f83 registers R259–263, N144–148, G31 and D107–109. The closing update incorporates the unknown-density proof and software into the G31 package.
* R259 is a written extension of G29. A separate calculation covers the derivative and shorter windows. The full tail was read adversarially. R260's endpoint penalty was also obtained independently. R261 depends on the existing G30 preparation, with separate reviews of the extension and the Jacobi calculation. R262 has two exact moment calculations and separate sampling checks. R263 has a direct check of the ground-state identity, the strict endpoints and the zero test. Conservative register labels cover the whole claim. Re-run the scripts listed in the index.
* **Next high-value test.** D108 should start with the covariance and realistic sample requirements. Use the supplied estimator with complete past-of-slice caps. Aim for a sign test on the matched G26 pair with the ordinary means deliberately balanced. Do not infer performance from the exponent alone. If impractical, prioritise D92's per-waveform counterexample search or D107's packet limit. D109 is a separate question about physical smearing. No need to add another paper for the unconstrained signed optimisation yet.
