# Where static scalar solutions exist at charges just below the weak gravity bound (Delta = 2, n = 8)

Everything is NUMERICAL unless a line says otherwise. It comes from one code. No specialist and no second agent has checked it. Whoever set the question has a prediction on file. I was not told it and did not see it.

## Short answer

- The edge of the region with static solutions is a **hump**, not a curve that climbs towards q_W. The critical charge rises with a, peaks at **q/q_W = 0.9822 near a = 9.78**, then falls: 0.960 at a = 12 and 0.929 at a = 14.
- For q/q_W above 0.9822 the branch from the onset has no end as far as I followed it: 1.00 to a = 23.1 and 0.99 to a = 21.8.
- Below 0.9822 the onset branch ends in a **fold** at finite curvature. There is then a gap in a where I found nothing, and **a second set of static solutions at larger a, not joined to the onset at that charge**.
- So there is no single a_max, and lowering the charge a little below q_W does not rule out static solutions at large a.
- This **disagrees with one published number**. arXiv:1709.07880 puts the critical charge at a = 10 at half a per cent below q_W and says the gap keeps shrinking with a. I get 1.8 per cent below at a = 10, and the gap grows again after a = 9.8. See "Comparison with the paper".

## The edge

At fixed charge. Every fold in this table was passed on three grids (88x36, 100x36, 120x44). The 1.00 and 0.99 rows were followed on one grid family each. K is the largest Kretschmann scalar at the fold (24 in pure AdS), good to about 10 per cent.

| q/q_W | onset a | onset branch folds at a | K there | second region starts at a | K there |
|---|---|---|---|---|---|
| 1.00 | 6.263 | no fold, followed to 23.1 | peak 2.7e3 near a = 10.6 | joined | |
| 0.99 | 6.320 | no fold, followed to 21.8 | peak 5.1e3 near a = 10.1 | joined | |
| 0.98 | 6.378 | 9.32 (9.315 to 9.325) | 1.7e4 | 10.344 (10.343 to 10.345) | 4.0e4 |
| 0.97 | 6.435 | 8.826 | 9.0e3 | 11.30 (11.292 to 11.300) | 7e4 |
| 0.95 | 6.553 | 8.42 (8.417 to 8.423) | 5.7e3 | 12.658 | 1.0e5 |
| 0.90 | 6.769 | 8.045 | 3.5e3 | fold not reached; below 16.4 | above 3.2e4 |

At fixed amplitude, lowering q from q_W:

| a | critical q/q_W (fold) | K at the fold | grids |
|---|---|---|---|
| 8.5 | 0.9552 | 5.8e3 | one |
| 9.0 | 0.9747 | 1.1e4 | one |
| 9.5 | 0.9814 | 2e4 | one, coarse past the fold |
| 10.0 | 0.98182 | 3.1e4 | four, agree to 1e-5 |
| 10.5 | 0.9787 | 4.5e4 | one |
| 11.0 | 0.9736 | 6e4 | one |
| 12.0 | 0.96007 | 9e4 | three, agree to 1e-5 |
| 14.0 | 0.9287 | 1.4e5 | one; two coarser runs agree on the way down but did not reach the fold |
| 17.0 | below 0.905 | above 1.3e4 | edge not reached |
| 20.0 | below 0.907 | above 3.4e3 | edge not reached |

- The two tables are independent runs (steps in a, and steps in q). They lie on one smooth curve to about 3e-5 in q/q_W. Polynomial fits of several orders through 5 to 9 points put the top at a = 9.78 to 9.79, q/q_W = 0.9822.
- The rows marked "one" grid do not meet the three-grid rule on their own. They are listed because they fall on the curve fixed by the three-grid rows. Treat 14.0 as the least certain.
- Direct check of the top: at 0.983 the branch runs straight from a = 8.9 to 12.0 with no fold and K peaking at 1.4e4 near a = 9.9 (one grid). At 0.98 it folds.
- K at the edge rises steadily with a, from 3.5e3 at a = 8.0 to 1.4e5 at a = 14. The peak curvature **at fixed charge** above 0.9822 rises, peaks near a = 10 and then falls.

## How the branches end

- Every ending claimed here is a fold that I went round: a (or q) stops, turns back, and K, the scalar and the redshift keep growing smoothly. K is finite at the fold. Followed further, K keeps rising: past 5e5 at a = 14, but the DeTurck norm is poor there.
- I expect the far side to spiral towards a singular core. That is CONJECTURE. I did not follow it.

## The 0.90 region at large a

- Solutions exist at 0.90 from a = 20 down to a = 16.4, with K rising from 4e3 to 3.2e4. At a = 17.98 three grids (96x42, 106x46, 120x50) give the same scalar maximum, 1.48128, 1.48124, 1.48124.
- One further point at a = 16.10 (K 5.7e4) has a DeTurck norm of 2e-3 and I would not lean on it. The solver then stalled. That is not an ending.
- The trend of the edge from a = 12 to 14 would put the fold near a = 16. That is an extrapolation, not a result.

## Checks

- Onset at q_W: a = 6.263 (asked for 6.263, published 6.27).
- Condensate at r = 0 at q_W: 10.06 at a = 8.05 and 18.4 at a = 9.77. The published figure reads about 10 and 18.
- The curvature formula was checked against an independent symbolic Riemann tensor: 33.95207123518493 both ways.
- DeTurck norm squared: 1e-10 to 1e-7 up to the fold for most of the edge up to a = 12, and about 1e-4 at the a = 14 fold. The code records two values, the overall maximum and the maximum away from the few nodes nearest the axis, where rounding error dominates. The limits here are the second.
- The answers do not depend on the gauge. Re-solving one hard point (a = 17, q/q_W = 0.9467) after a large change of coordinates gave the scalar maximum as 1.32550, 1.32551, 1.32551 and 1.32550.

## Comparison with the paper

Published edge read off Figure 8 of arXiv:1709.07880 (reading error about 0.001):

| a | published | here |
|---|---|---|
| 8.4 | 0.947 | 0.949 |
| 8.5 | 0.954 | 0.955 |
| 9.0 | 0.977 | 0.975 |
| 9.5 | 0.991 | 0.981 |
| 10.0 | 0.995 | 0.982 |

- The two agree up to a = 9 and separate after that.
- I could not reproduce "half a per cent below q_W" at a = 10. At a = 10 I have solutions at 0.9928, 0.9847 and 0.9822 with DeTurck norms squared of 1e-7 or better, and the branch turns only at 0.98182 on four grids.
- Their method (Section IV) extrapolates 1/max K to zero. The edge here is a fold at finite K, about 3e4 at a = 10. The extrapolation itself does not explain the difference (tested in the last section). Resolution at high curvature is my best guess: their Figure 7 stops at K of about 2500. That is CONJECTURE, and I have not seen their data.
- Their Figure 7 also shows max K at a = 8.5 about 1.8 times smaller than mine at the same charge (410 against 760 at q_W). I do not know why. The edge at 8.5 agrees all the same.
- What would change my mind: an independent code finding no smooth solution at a = 10 and q/q_W = 0.985.

## Limits

- I found two connected regions at each charge below 0.9822. I did not search for others, so more could exist, including inside the gap.
- No stability test and no time evolution. A static solution at larger a does not show that a slow ramp in a could reach it: at fixed charge below 0.9822 the gap is in the way.
- Trust is good to a = 12, fair to a = 14, and at a = 17 to 20 only as far down in charge as the tables say.
- The code is a modified copy of the earlier solver, so it shares its equations.
- No literature search was done, so I say nothing about who has seen this before.

## Method

Two-dimensional Einstein-DeTurck solver copied from the earlier heavy-scalar work. Changes: continuation in q as well as a; arclength measured by the scalar; step sizes and Newton damping measured relative to local field size (the old measure was stalling on the shear component); a grid that follows the curvature peak; and a coordinate change that removes part of the shear when it grows, after which the equations are solved again. Fold positions come from cubic fits along arclength using the slopes at both ends of the step that passes the fold.

Files: `light.py` (solver and stepping), `remap.py` (coordinate change), `qdown.py` (lower q at fixed a), `afix.py` (step a at fixed q), `resume.py`, `foldh.py` (fold positions), `kcheck.py` (curvature check), `*.jl` (every accepted step), `sol/` (solutions).

Runs: `w100` (q_W), `F99`, `S983`, `L98 R98 L97 R97 L95 R95 L90` with `g...f` (fine) and `g...c` (coarse), `R90b R90c`, `q_a*`, `p10`, `p12b p12c`, `p14c`, `p17b p17d`.

# Other edge fields (Delta = 2, T = 0)

Same equations and code, with mu = a (1+r^2)^(-n/2). Everything is NUMERICAL and from one code. No specialist and no second agent has checked it. Whoever set the question has a written expectation. I was not told it and did not see it.

## Short answer

- **n = 4 and n = 2 give the same hump.** The critical charge rises steeply just past the bare a_max, turns over below q_W, and falls again. It never reaches or crosses 1.
- **The height hardly moves.** It is between 0.982 and 0.986 for every n tried, while the place moves from a = 3.5 to a = 12.

| n | top of the curve, q/q_W | at a | K at the top | grids at the top | published bare a_max (Table I) | onset at q_W |
|---|---|---|---|---|---|---|
| 2 | **0.9855** | 3.55 | 2.5e4 | 94x38, 110x42, 128x48 all 0.98550 | 2.64 | 2.301 |
| 4 | **0.9841** (0.98405) | 6.30 | 2.5e4 | 88x36, 104x42, 120x48 all 0.98405 | 4.88 | 4.046 |
| 8 | **0.9822** | 9.78 | 3e4 | three, first part of this report | 7.97 | 6.263 |
| 12 | **0.9816** (0.98156 at a = 12.4) | 12.34, good to 0.03 | 2.7e4 | 88x36, 104x42, 120x48 all 0.98156 | not given | not computed |

- The height falls slowly with n (0.9855, 0.9841, 0.9822, 0.9816), and more slowly per unit of n as n grows. I have not tested whether it levels off.
- For n = 2, 4 and 8 the top sits at 1.54 to 1.56 times the onset amplitude.

- Place: the three-grid tests are at the single amplitudes 3.55 and 6.30, and the maximum comes from fitting neighbouring amplitudes, which gives 3.546 for n = 2 and 6.30 to 6.31 for n = 4. The n = 2 place is good to about 0.01.
- The brief gave about 5.2 as the published a_max for n = 4. The paper's Table I has 4.88.

## n = 4

| a | critical q/q_W | K there | how sure |
|---|---|---|---|
| 5.25 | 0.9248 | 4.0e3 | fold passed, one grid |
| 5.60 | 0.9672 | 8e3 | fold passed, one grid |
| 5.90 | 0.9797 | 1.3e4 | fold passed, one grid |
| 6.20 | 0.98381 | 2.2e4 | fold passed, one grid |
| 6.30 | 0.98405 | 2.5e4 | fold passed, three grids |
| 6.40 | 0.98387 | 2.9e4 | fold passed, one grid |
| 6.60 | 0.98252 | 3.8e4 | fold passed, one grid |
| 6.80 | 0.9802 | 4.6e4 | fold passed, one grid |
| 7.50 | 0.9672 | 8e4 | fold passed, two grids (0.96721, 0.96722) |
| 9.00 | below 0.936, about 0.932 | above 3.2e4 | fold not passed cleanly: the run that got to 0.9331 had a DeTurck norm squared of 1e-4 and then broke down |
| 11.0 | below 0.921 | above 6e3 | stopped early |

At q_W itself the branch runs from the onset at 4.05 to a = 14.1 with no fold. Its curvature peaks near a = 6.8 (K about 3e3) and then falls to 460.

## n = 2

| a | critical q/q_W | K there | how sure |
|---|---|---|---|
| 2.90 | 0.9096 | 3.6e3 | fold passed, one grid |
| 3.20 | 0.9742 | 1.0e4 | fold passed, one grid |
| 3.50 | 0.98537 | 2.2e4 | fold passed, one grid |
| 3.55 | 0.98550 | 2.5e4 | fold passed, three grids |
| 3.60 | 0.98532 | 2.8e4 | fold passed, one grid (DeTurck norm squared 2e-4 just after it) |
| 3.80 | 0.9822 | 4.1e4 | fold passed, one grid |
| 4.50 | below 0.958 | above 5e4 | solution at 0.95787, still going down when I stopped it |

At q_W the branch runs from the onset at 2.30 to a = 5.5 with no fold. Its curvature peaks near a = 3.8 (K about 3.2e3) and has fallen to 1.0e3 at the end.

**The slow fall-off.** Here mu r goes to zero only as 1/r, so the solution returns to its horizon form slowly, over r of order 100. I put about three times as many extra radial nodes near r = infinity (and the same near r = 0). Tested on the bare solution at a = 2.5 with five grids and three levels of clustering:

- The DeTurck norm squared fell from 1e-5 to between 1e-7 and 5e-7.
- Max K stayed between 89.44 and 89.47, and the smallest redshift-to-potential ratio on the axis between 1.01870 and 1.01872.
- K at r = 100 moved by 2 per cent (25.8 to 26.3, against 24 in AdS), so the far region is less well resolved than the peak.
- The three grids at the top also used three levels of clustering (1.5, 3 and 5), and the answer did not move in the fifth figure.

**A bug found on the way.** The helper that finds the onset (`onset` in `hair.py`, inherited from the earlier solver) ignores the angular stretch stored with the bare solution. For the n = 2 files, saved with a stretch of 4, that gave an onset of 2.067, which is wrong. With the right stretch it gives 2.3015, and the small-scalar end of the branch gives 2.301. The n = 8 onset (6.263) agrees with the published 6.27 and the n = 4 onset (4.046) agrees with its own branch, so those are not affected. Any other use of that helper on the B files would be.

## n = 12, top only

I reached n = 12 by carrying the n = 8 solution at q_W, a = 9.77 across in n in small steps, then lowering q.

| a | critical q/q_W | K there | how sure |
|---|---|---|---|
| 11.9 | 0.98046 | 1.8e4 | fold passed, one grid |
| 12.3 | 0.98159 | 2.5e4 | fold passed, one grid |
| 12.4 | 0.98156 | 2.7e4 | fold passed, three grids |
| 12.8 | 0.98054 | 3.6e4 | fold passed, one grid |

- I did not look at larger or smaller a here, so the full shape at n = 12 is not mapped.

## Could straight-line extrapolation explain the published 0.995? (n = 8, a = 10)

Max K taken on the axis, with a spline through the peak. All points have a DeTurck norm squared of 2e-9 or less.

| q/q_W | max K | 1/K |
|---|---|---|
| 1.05 | 615 | 1.63e-3 |
| 1.04 | 741 | 1.35e-3 |
| 1.03 | 922 | 1.09e-3 |
| 1.02 | 1196 | 8.36e-4 |
| 1.01 | 1655 | 6.04e-4 |
| 1.00 | 2558 | 3.91e-4 |
| 0.995 | 3424 | 2.92e-4 |
| 0.990 | 5044 | 1.98e-4 |
| 0.986 | 7935 | 1.26e-4 |
| 0.984 | 1.12e4 | 8.9e-5 |
| 0.983 | 1.44e4 | 6.9e-5 |
| 0.9825 | 1.72e4 | 5.8e-5 |
| 0.9820 | 2.27e4 | 4.4e-5 |
| 0.9819 | 2.52e4 | 4.0e-5 |
| 0.98182 (fold) | about 3.1e4 | 3.2e-5 |

| points used | K range | line reaches 1/K = 0 at q/q_W |
|---|---|---|
| 1.05, 1.04 | 615 to 741 | 0.9914 |
| 1.05 to 1.03 | 615 to 922 | 0.9900 |
| 1.05 to 1.01 | 615 to 1655 | 0.9870 |
| 1.05 to 1.00 | 615 to 2558 | 0.9853 |
| 1.01, 1.00 | 1655 to 2558 | 0.9817 |
| 1.01 to 0.9925 | 1655 to 4090 | 0.9809 |
| 1.00 to 0.99 | 2558 to 5044 | 0.9798 |
| 0.9925 to 0.985 | 4090 to 9268 | 0.9791 |
| 0.984 to 0.9819 | 1.1e4 to 2.5e4 | 0.9801 |

- **No, not by itself.** 1/K against q is slightly curved, so a line drawn far from the edge lands too high. But it lands at 0.991 at most from this range. Once the points reach q_W it gives 0.985 or less.
- To get 0.995 the last point would have to be above about 1.05, with K below about 600 (ARGUED, from the trend in the table). The paper's own Figure 6 has solutions at q_W up to a of about 9.8, so stopping there seems unlikely.
- A constant factor in K, such as the unexplained 1.8 between their Figure 7 and my values, makes no difference: it cancels in the extrapolation.
- Close to the edge the method errs the other way. It gives 0.979 to 0.980, a little below the true fold at 0.98182, because the branch turns at finite K.
- So the difference at a = 10 is still unexplained. Resolution at high curvature is my best guess (CONJECTURE). I have not seen their data.

## Limits of this section

- Every solution kept has a scalar with one sign, checked at every step. The source is set to zero on the boundary as a boundary condition, so none of them has one.
- I followed only the branches joined to the q_W branch, and did not search for others.
- Away from the top, most entries rest on one grid. At n = 8 and n = 4 the single-grid values that were repeated agreed to 1e-5.
- There is no stability test and no time evolution.
- Two early n = 4 runs (a = 6.1 and 6.4, logs N4q) lost accuracy near the axis before the fold. They are kept but not used. The later runs change coordinates sooner, which cured it.
