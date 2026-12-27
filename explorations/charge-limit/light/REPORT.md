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


# Pushing the top higher, n = 1, and larger Delta

Same status as above: NUMERICAL, one code, nobody else has checked it, and no literature search was done. I was told there are written expectations and did not see them. "The top" is the maximum over a of the fold charge q/q_W. Everything is at T = 0.

## Short answer

- **I did not reach q/q_W = 1 at Delta = 2.** The best edge field I found gives **0.98704** (three grids). A direct climb over a wide class of edge fields, begun from three very different shapes, stalled at 0.9869 to 0.9870 each time.
- That is evidence for a ceiling near 0.987 in the class I searched. It is not a proof, and it does not cover every smooth edge field.
- **The rise at small n does not continue.** Within mu = a (1+r^2)^(-n/2) the best n is between 1.5 and 4. The top falls to 0.980 at n = 1.5 and to **0.8972 at n = 1**.
- **The older n = 1 number was right.** The fold itself gives 0.8972 at a = 0.933, against the older 0.89 near a = 0.9.
- **Delta = 4, n = 8 gives 0.98566 at a = 7.815** (three grids), higher than 0.9822 at Delta = 2.
- **The top rises with Delta at n = 8:** 0.9822, 0.98566, 0.99513 and 0.99990 for Delta = 2, 4, 5 and 6. I added Delta = 6 because Delta = 5 came out so close to 1. At Delta = 6 it stops one part in ten thousand short of the bound.

## All the tops

| Delta | edge field | top, q/q_W | at a | K at the top | grids |
|---|---|---|---|---|---|
| 2 | best found by the climb (below) | **0.98704** | | 2.5e4 | 88x34, 104x42, 124x48: all 0.987036 |
| 2 | n = 2 (earlier section) | 0.98550 | 3.55 | 2.5e4 | three |
| 2 | n = 4 (earlier section) | 0.98405 | 6.30 | 2.5e4 | three |
| 2 | n = 1.5 | 0.98024 | 2.517 | 2.2e4 | 96x40, 104x38, 110x44: 0.980237, 0.980237, 0.980236 |
| 2 | ring, a r^2/(1+r^2)^3 | 0.97845 | 20.9 | 2.6e4 | one, 100x38 |
| 2 | flat top, a/(1+r^8) | 0.97501 | 4.30 | 2.5e4 | one, 100x38 |
| 2 | two bumps, 5.47/(1+r^2)^2 + 0.119/(1+(r/32)^2)^2 | 0.95711 | | 1.8e4 | one, 104x36 |
| 2 | **n = 1** | **0.89722** | 0.933 | 1.2e4 | 104x34, 120x38, 140x42: 0.897219, 0.897222, 0.897223 |
| 4 | **n = 8** | **0.98566** | 7.815 | 1.4e4 | 88x36, 104x42, 120x48: all 0.985655 |
| 5 | **n = 8** | **0.99513** | 7.603 | 1.7e4 | 90x38, 108x44, 124x50: all 0.995126 |
| 6 | n = 8 (extra) | **0.99990** | 7.468 | 2.0e4 | 90x38, 104x42, 122x50: all 0.999900 |

## 1. The climb at Delta = 2

**Method.** At a fold, the change of the fold charge under any small change of the edge field follows from one extra linear solve. So I followed the fold itself while changing the edge field, and moved uphill. The edge field was a sum of up to 18 terms c_k (1+(r/b_k)^2)^(-2), with either sign allowed and widths b_k from 0.18 to 128. That class includes rings, holes, shoulders and separate outer bumps. I did not include fields that vary round the circle.

Checks on the method:

- It gives 0.984050 for n = 4 at a = 6.3, the value from the earlier runs.
- Predicted and actual gains agree for small steps, for example +0.004828 against +0.004798.
- Its derivative in a vanishes at the tops found earlier by scanning.

| started from | start | end of the climb | size of the slope left, start to end |
|---|---|---|---|
| n = 4 top | 0.98405 | **0.98704** | 0.029 to 0.002 |
| ring top | 0.97845 | 0.98688 | 0.060 to 0.002 |
| two-bump top | 0.95711 | 0.98699 | 0.272 to 0.004 |

- I stopped the second and third by hand when gains had fallen to about 1e-5 a step, so they could creep a little higher. I saw no sign of either passing 0.9871 by a useful amount.
- **The three end points are not the same field**, but they share a pattern: a main bump with r mu about 1.95 to 2.1, a dip where the high-curvature core sits (r of about 2.4 to 3), then a second, weaker bump at r of about 20 to 30, with r mu between 0.34 and 0.79 along the climbs. The charge hardly depends on the strength of the second bump, so this is a flat ridge.
- The best field, r mu(r) at a few radii: 0.51 at r = 0.08, 1.23 at 0.22, 1.95 at 0.6, 1.54 at 1, 0.84 at 1.65, 0.22 at 4.5, 0.16 at 7.4, 0.50 at 20, 0.36 at 55, 0.05 at 245. The exact coefficients are in `sol/G2_top.pkl`.
- At the best field the remaining pull is towards a broader main bump. Its size is below 1e-3 in q/q_W per unit of r mu per unit of ln r, everywhere.
- At every Delta = 2 top with a finite-range field, the core looks alike: scalar peak 1.13 to 1.16 and K of 1.8e4 to 2.9e4. My guess is that the core is nearly universal and the edge field only shifts its charge by a per cent or two (CONJECTURE).

**Dropped early:** the ring and the flat top as they stand, since their tops are 0.978 and 0.975. The ring was still used as a start for the climb.

**n = 1.5.** At a = 2.6 the fold is at 0.9795. The top is at a = 2.517. The tail falls as r^(-1/2) in r mu, so I changed the radial map to R proportional to (1-y)^(-2) far out, which makes that tail smooth at the horizon. The same change moved a repeated fold (a field close to n = 4) by 1e-6. One warning: the DeTurck norm squared on the 104x38 grid was 5e-4 at the top, larger than elsewhere. The other two grids give the same charge to 1e-6.

## 2. n = 1 done directly

**The horizon.** Here r mu tends to a constant a, so the solution does not return to pure AdS at the horizon. The older boundary condition in this code (pure AdS there) would be wrong. I replaced it by the field equations themselves at R = infinity, where the radial derivatives drop out. The state at the horizon is then the scale-invariant solution for mu = a/r, scalar included.

Checks before trusting it:

- With no scalar, a separate shooting code reproduces the closed form a^2 = p0^2 (1-p0)(1+3 p0), with p0 the AdS2 radius on the axis, to 1e-7. Its maximum is a = 0.6775. (I derived the closed form here and have not looked up a reference for it.)
- With the scalar, the shooting code and the horizon row of the main code agree: at a = 1 the scalar on the axis is 0.651 in both, and at a = 0.70 it is 0.297 in both.
- At q_W the pure 1/r field has a scalar for a above 0.613. The scalar horizon state exists for every a I tried, from 0.61 to 9.9 at q_W and to 5.6 at 0.9 q_W, with no fold. **So the horizon does not set the limit near the top. A core at finite r does.**
- Corrections to the horizon state die off slowly and oscillate, as R^(-0.50) cos(0.61 ln R) at a = 0.85. My first attempt on the old radial map did not resolve this and gave two different answers on two grids. I threw it away. With R proportional to (1-y)^(-4) the DeTurck norm squared fell from 3e-3 to 1e-9.

**Result.** The top is 0.89722 at a = 0.933, with the fold passed directly and three grids agreeing to 4e-6.

| a | fold charge, q/q_W |
|---|---|
| 0.933 | 0.89722, the top |
| 0.950 | 0.89704 |
| 1.20 | below 0.900, still falling steeply when stopped |

- The core sits very far out, at r of about 1900 at the top. K there is 1.2e4, half the value for the other fields.
- So the older 0.89 near a = 0.9 is confirmed. It does break the trend from n = 12 down to 2, because the trend itself turns over near n = 2.
- At q_W the branch was followed from a = 0.9 to 1.46 with no fold.

## 3. Larger Delta, n = 8

**Fall-off.** The scalar is written as z^(Delta-1) times a smooth function that is set to zero at the boundary. That leaves only the z^Delta fall-off. For Delta = 4 and 5 the other fall-off, z^(3-Delta), grows at the boundary, so it cannot appear in a smooth solution at all. The charge at the bound is q_W = Delta in these units.

**Delta = 4.** Onset at q_W: a = 6.754. At q_W there is no fold up to a = 9.26.

| a | fold charge, q/q_W | K there |
|---|---|---|
| 7.75 | 0.98508 | 9e3 |
| 7.815 | **0.98566** | 1.4e4 |
| 8.00 | 0.98141 | 5.3e4 |

- The hump is much sharper than at Delta = 2, and the scalar at the top is smaller (about 0.75).

**Delta = 5.** The top is **0.99513 at a = 7.603**, on three grids. The fold at a = 7.65 is at 0.99447, and at a = 7.566 it is at 0.99482.

**Delta = 6 (not asked for).** The top is **0.99990 at a = 7.468**, on three grids that agree to 1e-6.

- At q_W the Delta = 6 branch passes just above this hump without folding. Its slope da/ds drops to about 0.007 near a = 7.45, then the run was stopped.
- This fits the earlier heavy-scalar work with the related older solver. There the Delta = 6 branch at q_W also only just got through, with its smallest slope at a = 7.457, and the Delta = 8 branch folded at q_W but not at 1.02 q_W.
- **So at n = 8 the top crosses the bound just above Delta = 6.** Reading that together: below it, static solutions at q_W carry on past the bare a_max; above it, the onset branch ends. The crossing point itself is an estimate (ARGUED from the values at 5 and 6 and the older Delta = 8 fold). I did not compute a top at any Delta above 6.
- I have not tried other edge fields for Delta above 2. Since the edge field moves the top by about half a per cent at Delta = 2, **a better edge field might well push the Delta = 5 or 6 top past 1** (CONJECTURE). That looks like the easiest place to get a crossing.

| Delta (n = 8) | top, q/q_W | at a | scalar peak | K |
|---|---|---|---|---|
| 2 | 0.9822 | 9.78 | about 1.15 | 3e4 |
| 4 | 0.98566 | 7.815 | 0.75 | 1.4e4 |
| 5 | 0.99513 | 7.603 | 0.68 | 1.7e4 |
| 6 | 0.99990 | 7.468 | 0.63 | 2.0e4 |

## What failed

- Nothing reached q/q_W = 1, or 0.988, at Delta = 2.
- The first n = 1 attempt (old radial map) was not resolved, as above.
- The first Delta = 4 climb in a overshot because the hump is so sharp. I restarted it closer in.
- Three Delta = 4 and 5 runs crashed because they started from a poorly resolved point past the fold. I restarted each from a cleaner point before it.
- At Delta = 5, a = 7.85, the last step had a DeTurck norm squared of 0.3, so I do not count that fold (0.9849).
- The onset helper fix from the last round is in place for these runs. Without it the Delta = 4 onset could have been wrong.

## Limits of this section

- The climb finds local maxima. Three starts agreeing makes a much higher peak in this class less likely, but does not exclude one.
- Only fields symmetric about the axis were tried.
- The critical charge here is the fold on the branch joined to the q_W branch. I did not look for separate branches.
- Every solution kept has a scalar of one sign. No stability test and no time evolution.
- For the ring, flat-top and two-bump fields the tops rest on one grid each.

Files: `search.py` (climb), `topa.py` (top in a), `auto.py` and `homo2.py` (move between edge fields), `n1.py`, `n1b.py`, `n1exp.py`, `ir1.py`, `ir2.py` (n = 1), `dhomo.py` (move between Deltas).

---

# Edge-field climbs at larger Delta, and Delta = 7

## Short answer

- **Delta = 6: a better edge field takes the top past the bound.** From the n = 8 top at 0.99990 the climb rises to **1.00178** and stalls there. Three grids agree (NUMERICAL).
- **At q_W itself, the branch from the onset folds for that kind of field.** I followed it directly from the onset to the fold, and checked the fold on three grids.
- **Past that fold I found no way back at the same field.** There is a second family of smooth solutions with a scalar at q_W, but only at slightly larger amplitude. Between the two is a gap, about 1.6 per cent wide in amplitude, where the only static solution I found at q_W is the one with no scalar.
- **Delta = 5: the climb stalls below the bound,** at 0.99795 (three grids).
- **Delta = 7, n = 8: the top is above the bound,** at 1.00218 (three grids), and the q_W branch folds, at a = 7.312.
- **Delta = 4: the climb has nearly stalled at 0.9899** (three grids).
- So with the best fields I found the crossing sits between Delta = 5 and 6, instead of just above 6 with n = 8. The place in between is not computed.

| Delta | field | top, q/q_W | grids |
|---|---|---|---|
| 4 | n = 8 | 0.98566 | three (last section) |
| 4 | climbed | 0.98990 | 90x36, 98x38, 122x50: 0.989896, 0.989895, 0.989897 |
| 5 | n = 8 | 0.99513 | three (last section) |
| 5 | n = 4 | 0.99544 at a = 4.90 | one, 104x42 |
| 5 | climbed | 0.99795 | 90x36, 98x38, 122x50 all 0.997954 |
| 6 | n = 8 | 0.99990 | three (last section) |
| 6 | climbed | **1.00178** | 90x36, 98x38, 122x50: 1.001785, 1.001785, 1.001786 |
| 7 | n = 8 | **1.00218** at a = 7.376 | 90x38, 104x42, 122x50: 1.002178, 1.002179, 1.002178 |

DeTurck norm squared (away from the axis points) is below 1e-6 at all of these tops except the Delta = 4 climbed one, where it is a few 1e-6. The scalar has one sign throughout.

## How the climbs went

- Same method as before: nineteen terms, of which nine combinations are resolved. The change is `climb2.py`. At larger Delta the hump is very sharp in amplitude (curvature -15 at Delta = 4, about -30 at 5 and -35 to -55 at 6, in ln a), so the first version kept falling off the ridge. The new version puts the amplitude back at its own top after every change of shape, and works out in advance how the amplitude has to move.
- **Delta = 6:** 0.99990, 1.00003, 1.00081, 1.00124, 1.00135, 1.00145, 1.00157, 1.00164, 1.00174, 1.00178. The last step gained 4e-5 and the remaining slope was 7e-4 per unit relative change of field, so I expect at most a few 1e-5 more here (ARGUED). I stopped it there, so "stalls" means the gains had become tiny, not that the slope was exactly zero.
- **Delta = 5:** 0.99513, 0.99745, 0.99771, 0.99791, 0.99795, 0.99795. The last step gained 1e-6, with the predicted gain also about zero. This one really has stopped.
- **Delta = 4:** 0.98566, 0.98669, 0.98805, 0.98923, 0.98978, 0.98984, 0.98990. The last step gained 5e-5.
- The climbs are local. They say nothing about a separate, higher peak elsewhere among edge fields.
- **Second start at Delta = 5, from n = 4.** I used Delta = 5 because the open question is whether another shape gets it over the bound. It went 0.99544, 0.99602, 0.99675, 0.99750, 0.99776 and I stopped it there for time, on one grid. The gains and the slope were shrinking in the same way as in the first climb, so it looks set to end near the same height, about 0.998 (ARGUED). It gives no sign of a crossing at Delta = 5, but it had not finished.

**What the better fields look like.** A core much like n = 8 but slightly wider, plus **a weak, wide positive tail**: about 2 per cent of the peak value at five times the core radius. The last few steps at Delta = 5 and 6 also add a slightly negative ring just outside the core.

| Delta | peak value of mu | value at r = 5, over peak | most negative value, over peak |
|---|---|---|---|
| 4, climbed | 7.49 | 0.014 | none |
| 5, climbed | 6.88 | 0.022 | -0.020 at r = 1.5 |
| 6, climbed | 6.60 | 0.024 | -0.024 at r = 1.5 |

- **The negative ring is not needed for the crossing.** At Delta = 6 a field that is positive everywhere already gives 1.00145. (Tiny negative values, below 1e-4 of the peak, appear at r above 100 in some earlier fields.)
- The tail does most of the work: it grows steadily through the early steps, while q rises.

Best Delta = 6 field, as a sum of terms c(1+(r/b)^2)^(-n/2), listed as [c, b, n]:

    [[8.6988, 1, 8], [-0.5188, 0.18, 4], [-0.6807, 0.25, 4], [-0.7099, 0.35, 4], [-0.4449, 0.5, 4], [0.1003, 0.71, 4], [0.5599, 1, 4], [0.4186, 1.41, 4], [-0.4128, 2, 4], [-1.0011, 2.83, 4], [-0.3827, 4, 4], [0.6597, 5.66, 4], [0.3756, 8, 4], [-0.5393, 11.3, 4], [0.0285, 16, 4], [0.5864, 22.6, 4], [-0.5297, 32, 4], [0.2416, 45, 4], [-0.0358, 64, 4]]

The coefficients nearly cancel in places, so use the solution files for exact work: `sol/K6B.pkl`, `sol/K5B.pkl` and `sol/K4B.pkl`.

## Delta = 6 at q_W exactly: what happens past the fold

Here the field shape is fixed at the climb's fifth step (its top is 1.00157, enough to be above the bound), and a is the amplitude relative to that top. The charge is exactly q_W.

| piece | what I followed | result |
|---|---|---|
| 1. From the onset up | scalar peak 0.016 at a = 0.9195, up to 0.571 | **folds at a = 0.99166.** Grids 90x36, 98x38, 104x42: 0.991655, 0.991659, 0.991655 |
| 2. Past that fold | scalar peak 0.57 up to 0.83, K from 1e4 to 1.5e6 | **a falls all the way,** to 0.9356. It is slowing but had not turned |
| 3. From larger amplitude down | from a = 1.05 | a second family, smooth. **It folds at a = 1.0077.** Grids 110x42 and 126x48: 1.00767 and 1.00761. A third, coarser one (98x38) also turned, at about 1.0078, but was poorly resolved, so I count this as two grids |
| 4. Past that fold | two more points on each grid | a starts to rise again |
| 5. Same field, a = 1, past the fold in q | from q/q_W = 1.00178 (best field), K from 2e4 to 2e5 | **q rises all the way,** to 1.0052 and faster at each step |
| 6. No scalar | from the onset up in a | **still there at a = 0.9995,** inside the gap, on three grids (lapse factor Q0 at the axis dip 0.1330, 0.1329 and 0.1329) |

My reading:

- **"This branch folds at q_W" is NUMERICAL.** The branch joined to the onset ends at a = 0.9917 and turns back.
- **"No smooth solution with a scalar at q_W" is not true at every amplitude.** Family 3 gives them for a above 1.0077, and pieces 1 and 2 for a below 0.9917.
- **In the gap, 0.9917 < a < 1.0076, I found none with a scalar.** Pieces 2, 4 and 5 all move away from the gap as K grows. None turned back into it as far as I could resolve. That supports "q_W isn't enough in the gap", but it is only evidence from the branches I could reach (CONJECTURE). A family not joined to these would have been missed.
- **There is still a static solution in the gap: the one with no scalar.** The gap lies above the onset amplitude (0.9194), so that solution should be unstable to the scalar at q_W (ARGUED). It is therefore not a safe resting place, but a static solution does exist there. So the accurate statement is about solutions with a scalar, or about stable ones. I did not test stability beyond the onset itself.
- The same holds for n = 8 at Delta = 7: its top at 7.376 is below the published hairless a_max of 7.97.
- I can only vouch for the hairless solution up to a = 0.9995, which covers about half the gap. Whether it reaches the top of the gap is open: extrapolating the dip suggests its own fold is near a = 1.01.
- **Past the fold is not a proven ending.** Piece 2 stops because the grid stops resolving it (DeTurck norm squared 3e-4 at the last point), not because the solution ends. It could still turn at higher K.
- At Delta = 5 and 4 the climbed tops are below q_W, so the question does not arise there.

## Delta = 7, n = 8

I carried the Delta = 6 solution at q/q_W = 1.01 to Delta = 7 in steps of 0.25, moved to a = 7.37, lowered q through the fold and then found the top in a. The top is 1.00218 at a = 7.376, with K = 2.5e4 and scalar peak 0.59. 

I also checked q_W directly. The branch at q/q_W = 1 was picked up at a = 7.15, where the scalar peak is 0.297, and followed up in amplitude. **It folds at a = 7.312** (slope positive at a scalar peak of 0.502, negative at 0.525). Two finer grids (106x42, 120x48), restarted next to the fold, turn between the same two points. I did not follow it down to the onset at this Delta; at a = 7.15 it is the ordinary low-scalar branch.

The n = 8 tops now read 0.9822, 0.98566, 0.99513, 0.99990, 1.00218 at Delta = 2, 4, 5, 6, 7. The gain per unit of Delta is falling (0.0095, 0.0048, 0.0023).

## What failed

- The first climbs (`search.py`) stopped making progress at 1.00135 and 0.99745. I replaced the stepping method and went on from there.
- One run of the hairless branch by arclength failed, because my arclength only measures the scalar. Plain steps in amplitude worked up to a = 0.9995. Beyond that the constraint error grew fast, so I count nothing past it.
- The hairless solutions have larger constraint error than the rest near the axis points (3e-3 to 2e-2). Away from the axis it is 1.5e-5, 9e-5 and 1.2e-3 on the three grids. I trust that they exist, less so their curvature.
- For the second family at q_W, one regrid gave a poor point (3e-3), so I redid its fold on two finer grids.
- The first try at an n = 4 start for Delta = 5 began at too large an amplitude (5.15) and lost resolution before its fold. I restarted it at 4.88.
- An attempt to clear up my own jobs with a broad process command was blocked by the permission system before it ran. Nothing was stopped by it. Earlier in this round I also paused one of my own queue scripts after finding its number by name. Every job I stopped or paused was my own, and I should have used the logged number that time too.

## Limits of this section

- Nine resolved combinations of edge field, all smooth and symmetric about the axis.
- Stability was not tested, and nothing was evolved in time.
- No specialist has checked any of this.

Files: `climb2.py` (climb with the amplitude kept at its top), `qw.py` (at q_W from the onset or from above), `fq.py` (past the fold in q), `wfold.py`, `wfold2.py`, `wturn.py`, `wturn7.py` (folds at q_W on several grids), `bare7.py`, `bare8.py` (no scalar), `dh2.py`, `qtop.py` (Delta = 7).
