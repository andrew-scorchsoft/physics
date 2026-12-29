# Blind test: the peak critical charge at Delta = 16

29 December 2026. Everything here is NUMERICAL. One tester ran it, using a copy of the repository's own code. No specialist has checked it.

The tester had not opened the prediction, its report, its code or the why-close folder when this was written, and did not see a predicted value by accident. The tester did read the earlier repeat's report, so knew the Delta = 7 answer and that the peaks at Delta = 8 and 10 lie between 1 and 1.005.

## Result

**At Delta = 16, n = 8, the peak of q_c/q_W is 1.00309, at a = 7.117.**

- In full: 1.003094, with an error of 0.000015. Changing the grid and the box moves it by less than 0.000001. A second coordinate system, still converging, gives 0.000013 less at its finest, and that sets the error.
- Position: 7.1168, error 0.0005.

## Every Delta reached

| Delta | onset a at q_W | fold at q_W: a | peak q_c/q_W | at a | checked how |
|---|---|---|---|---|---|
| 7 | 6.9113 | 7.3148 | 1.002184 | 7.375 | control, one grid. R272 has 1.002184 at 7.375 |
| 10 | 6.9524 | 7.1712 | 1.003806 | 7.2267 | two grids, agree to 0.0000001 |
| 12 | 6.9644 | 7.1290 | 1.003683, error about 0.00001 | 7.176 | one amplitude scan, grid rebuilt at each point. No convergence check |
| 16 | 6.9762 | 7.0839 | 1.003094, error 0.000015 | 7.1168 | four fine grids, three boxes, second coordinates |

- The fold at q_W for Delta = 8 is at a = 7.247, as in the repository. Its peak was not mapped, because time ran out. Delta = 14 was not run.
- **The peak does not keep rising with Delta.** It is higher at 10 and 12 than at 16. The largest value is somewhere near 10 or 11.
- The positions for 7, 10 and 12 use the standard box. At Delta = 16 that box puts the peak 0.002 too high in a, so expect a shift of that kind there too. It did not change the height at Delta = 16.

## Delta = 16 in detail

q_c/q_W by amplitude. "Box" is the range of ln r.

| a | 43 x 137, box -4 to 7 | 56 x 179, box -4 to 7 | 49 x 164, box -5 to 9 | 55 x 185, box -5 to 9 | 49 x 169, box -6 to 11 |
|---|---|---|---|---|---|
| 7.1100 | 1.0028869 | | | | |
| 7.1125 | 1.0029843 | 1.0029949 | 1.0030395 | | 1.0030426 |
| 7.1150 | 1.0030522 | 1.0030588 | 1.0030835 | 1.0030837 | 1.0030847 |
| 7.1175 | 1.0030886 | 1.0030909 | 1.0030927 | 1.0030925 | 1.0030921 |
| 7.1200 | 1.0030896 | 1.0030867 | 1.0030614 | 1.0030607 | 1.0030585 |
| 7.1225 | 1.0030480 | 1.0030388 | 1.0029785 | | |
| **peak** | **1.0030939** | **1.0030939** | **1.0030938** | **1.0030942** | **1.0030942** |
| at a | 7.1188 | 7.1185 | 7.1169 | 7.1168 | 7.1167 |

- The first three peaks come from a quartic through five points. The last two come from a parabola through three, which reads about 0.0000003 high.
- The box changes the position but not the height. A smaller box acts like a small error in a.
- A coarse grid, 34 x 110, gives 1.003090 at 7.112. That was the edge of its scan, so it is only a rough check.
- The rest of the rising side, from a = 7.0839 (0.9999985) to 7.11 (1.0028868), was followed in steps of 0.005 on rebuilt grids. It is smooth with no second maximum.

**Second coordinates.** The repository's disc coordinates, centred on the star, solve the same equations again. At a = 7.1175:

| disc grid | radial step | q_c/q_W |
|---|---|---|
| 92 x 44 | 0.055 | 1.0030568 |
| 97 x 56 | 0.055 | 1.0030679 |
| 109 x 52 | 0.047 | 1.0030690 |
| 124 x 60 | 0.042 | 1.0030774 |
| 140 x 72 | 0.037 | 1.0030790 |

It climbs towards 1.003092 as the grid is refined and is 0.000013 short at the finest. It has not fully converged. Its squared gauge vector is 0.02, against 1e-9 to 2e-8 in the main coordinates.

## Is it the right branch?

- Yes, as far as checked. At q_W the branch was followed from the onset at a = 6.9762 up to the fold at 7.0839, and past the turn at K = 21,000. The fold line was then followed in a from that fold.
- At 1.0035 q_W, just above the peak, the branch goes straight past. It climbs at every step from a = 7.049 to 7.254, where the run stopped. Curvature peaks near 50,000 at a = 7.14 and then falls. So no turn-back was met at that charge up to a = 7.254.
- Beyond the peak the fold line comes back down. By the pattern the repository found at Delta = 8, that side belongs to the separate family at larger a. It was not followed below 1.0029 on that side.
- The scalar has one sign at the folds on all but the coarse 34 x 110 grid.
- Not looked at: larger a, where heavy particles are known to need more charge again. "Peak" here means the first one.

## Method

- Copies of fc.py, g1.py and run.py, with the polar-coordinate point code from the folds folder. Each run starts at the onset, follows the branch to its fold in a at q_W, then solves for the fold in q at fixed a and steps in a.
- **One change to the solver.** At large Delta the stored scalar is about 10 million, and it swamped the stopping test inside the linear solver. Newton's method then stalled near a = 7.065. Weighting that test the way the step-size test is already weighted fixed it. The equations were not touched. The failed runs are kept (F16.log, G16.log).
- Each fold was solved until the charge part of the unit tangent was below 0.006, usually below 0.003. That moves q_c/q_W by about 0.0000001 or less.

## Problems

- The disc check is short of convergence, as above. The error allows for it.
- The first disc run at 124 x 60 failed to converge from interpolated data (O16b.log). Starting from the coarser disc solution worked.
- Twice, for a few minutes, two of the tester's jobs overlapped. One early timing problem came from two-thread runs on a crowded machine.
- Same equations and mostly the same code as the original, so a mistake in the equations themselves would not show up here.

Scripts are in code/ and logs in logs/.

---

# Score against the prediction

Added 29 December 2026, after the result above was saved and pushed (commit b8556d21). Nothing above this line has been changed.

| | predicted | measured | verdict |
|---|---|---|---|
| peak q_c/q_W at Delta = 16 | 1.0032, give or take 0.0003 | 1.00309, error 0.000015 | **hit**, 0.0001 low, well inside the error |
| refuted if | below 1.0029 or above 1.0035 | 1.00309 | not refuted |
| strength at the peak | about 7.16, give or take 0.04 | 7.117, error 0.0005 | **just missed**, 0.003 outside the range |
| peak at Delta = 10 | 1.0038 | 1.003806 | agrees |
| peak at Delta = 12 | 1.0038 | 1.00368 | 0.0001 low (no error was given) |
| peak turns over near Delta = 11, at about 1.0039 | | 1.0038 at 10, 1.0037 at 12, 1.0031 at 16 | the turnover is there. Its exact place was not mapped |

- **The rival values listed in the prediction all fail at Delta = 16:** 1.0013 (old product rule), 1.0043 (straight-line trend), 1.0026 (heavy limit of zero) and 1.0040 (heavy limit of 0.11). Each is at least 0.0004 from the measured peak, about 30 times the numerical error.
- **What this does not show.** The prediction's own error is 0.0003, partly from terms read off the data, so this does not measure the heavy limit of 0.0513 closely. It supports a value near it over 0 or 0.11, given the same kind of fit.
- The tester used a different route from the one suggested: up from the onset at each Delta, not up in Delta at 1.01 q_W. The code was the same family, and the second code named in the prediction was not run.
