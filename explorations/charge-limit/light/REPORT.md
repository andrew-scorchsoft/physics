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
- Their method (Section IV) extrapolates 1/max K to zero. The edge here is a fold at finite K, about 3e4 at a = 10. A likely reason for the difference is resolution at high curvature: their Figure 7 stops at K of about 2500. That is ARGUED, and I have not seen their data.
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
