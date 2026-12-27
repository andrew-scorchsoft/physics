# K06: referee check of the smoothed cusp

27 December 2026. One AI agent, told to work blind. I wrote my code (`referee-code/cusp_check.py`) from the TeX of [2612.03968](https://arxiv.org/abs/2612.03968) and [2507.15522](https://arxiv.org/abs/2507.15522), and had my main numbers before opening anything in this folder. The mode-noise check and the test of the step came after. No specialist has checked this. I didn't check the black hole abundance or search the literature.

**Verdict: the claim holds. By the source's test this potential is far from eternal between the pivot and the end of inflation. The report's rates use a slow-roll height, so they are off by 6% in the main case and by 23% and 12% in the others.**

## What I found (NUMERICAL)

Background and linear modes are solved exactly, with A_s = 2.1e-9 at the pivot, 60 e-folds before the end. "Theirs" is the paper's appendix table.

| Threshold | a | n_s, theirs | r, theirs | Peak power, theirs | Slowest slope, in σ | λ₁ | λ₁ in REPORT.md |
|---|---|---|---|---|---|---|---|
| 0.45 | 2.23e-4 | 1.094, 1.090 | 0.065, 0.065 | 3.86e-3, 3.9e-3 | 16.6 | 138.5 | 170 |
| 0.55 | 1.285e-4 | 0.976, 0.976 | 0.031, 0.031 | 5.46e-3, 5.5e-3 | 13.8 | 95.5 | 89 |
| 0.60 | 1.12e-4 | 0.906, 0.907 | 0.033, 0.033 | 7.81e-3, 7.8e-3 | 11.5 | 66.5 | 58 |

- **Always downhill: yes.** dy/dx is at least a, which is positive, and the step term also slopes the same way. So V′ > 0 at every field value from the end of inflation up. The smallest slope is at the cusp, φ = 1.23.
- **λ₁** agrees between a graded matrix and a node-counting bracket of relative width 1e-5. It sits 0.12 to 0.16 above a lower bound from the matching quantum problem.
- **Momentum changes nothing visible.** A population simulation gives 95.49 with and without it (main case). The lower bound in field and momentum together is 95.36, ignoring the tiny effect of momentum on H.
- **Height.** λ₁ goes almost exactly as 1/height, so 3% more height gives 92.7 and twice the height gives 47.8. Reaching λ₁ = 3 needs 33 times the height in the main case (49 and 23 in the others), or a cut to 2.3e-5 at fixed height.
- **Noise from the modes along the background path.** The lowest local rate, slope²/(2 × noise²), is 79, 103 and 111 in the main case at cut-offs 0.5, 0.1 and 0.01 of the horizon. This is a local estimate, not an eigenvalue. Paths that linger should feel something closer to H/2π.
- **The range matters.** Far above the pivot the potential flattens, and the local rate drops below 3 at φ of about 17. So this says nothing about the full potential, only about pivot to end.

## Section B, "One we didn't design"

`cusp.py` runs in about a second and reproduces the table in the report. Putting its slow-roll height into my code gives its rates: 170.06, 89.47 and 58.60.

| Statement | Verdict |
|---|---|
| Always slopes downhill; n_s and r by the authors' numbers | **Holds** |
| "About 32% of the dark matter" | **Holds** as the authors' number (0.31 inside their mass window plus 0.008 outside). Not checked by me |
| They don't mention eternal inflation | **Holds**: the word "eternal" isn't in the TeX |
| Rates 170, 89, 58 | **Hold with fix**: right for the slow-roll height. With the exact height they are 138, 95 and 67 |
| "Agree to 0.2 or better" | **Holds**, but it is only the solver's error. The height error is up to 32 |
| Slow roll gets n_s wrong because of the step | **Holds, mostly**: the error is 0.052 with the step and 0.014 without it |
| "Changes the overall height a little" | **Holds with fix**: 7% in the main case, but 19% and 13% in the others |
| "Only the main case fits the CMB" | **Holds** for n_s. The 0.45 case also makes far too many black holes outside the window (log₁₀F_out = 3.8) |

## Suggested changes

1. Quote the exact-height values: slopes 16.6, 13.8, 11.5 and rates 138, 95, 67. In "Answer", change "about 89" to "about 95".
2. In "Answer", "these fall by 2 to 3 times" with mode noise is about the report's own example. Say so, because the cusp falls by 18% at most in the main case.
3. Keep "from the CMB scale to the end" wherever the cusp's rate is quoted.
4. "Nobody has checked `cusp.py`" can now point here.
