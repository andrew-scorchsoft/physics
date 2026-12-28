# Where 407, 618, 870 and 1547 come from (arXiv:1709.07880, K figure)

**Corrected after refereeing.** Read "solved" as "very likely", and "73 points" as "81". That a setting was left over is our inference: we haven't seen the authors' code. [The referee's report](referee/REPORT.md).

## Verdict

**Solved (NUMERICAL). Our K is right. The published K figure comes from a K formula still set up for Delta = 4 while the solutions were Delta = 2.**
With that one leftover, and no free constants, we reproduce the four numbers and all 73 plotted points from q/q_W = 1 to 0.96.

| q/q_W | 1 | 0.98 | 0.97 | 0.96 |
|---|---|---|---|---|
| published (read from the vector figure) | 406.98 | 617.73 | 870.41 | 1546.8 |
| leftover formula, continuous maximum | 407.00 | 618.61 | 870.87 | 1548.6 |
| ratio | 1.0000 | 1.0014 | 1.0005 | 1.0011 |
| true K | 765.3 | 1169.4 | 1589.0 | 2628.8 |

- All 73 points: the continuous maximum is 0 to 0.39% above the published value, never below.
- Take the maximum over a 151-point Chebyshev grid in y (N = 150) and the rms difference is 0.015%, the worst 0.11%. The small bumps in the published curve are then reproduced too. Of N = 20 to 319, N = 150 is clearly best (next best rms 0.048%). v1's K figure independently picks N = 150.
- A second, finer solution grid (52 x 150 v 36 x 90) gives 463.0, 542.9, 617.7, 721.1, 870.4, 1105.3, 1424.0 at 0.9925, 0.985, 0.98, 0.975, 0.97, 0.965, 0.961. Published: 463.0, 542.9, 617.7, 721.0, 870.4, 1105.3, 1423.6.
- Below 0.9595 the match is worse: 0.6% at 0.958 and about 10% at 0.956 (that point is clipped by the plot edge). We don't explain those last few points.

We infer the slip from the numbers. We haven't seen the authors' code, and nobody has refereed this.

## What the formula is

On the axis, K = 4(tz^2 + 2 tr^2 + rf^2 + 2 rz^2) in the sectional curvatures. The figure takes tz (from the second y-derivative of g_tt) from the metric and gets the other three from the Einstein equation, Ricci = stress tensor. That is a sound route: with the right stress tensor it returns our K exactly.
In the figure that stress tensor has v2's coefficients, but
- m^2 = 4, not -2, and
- Phi = (1-x^2)^4 y^4 (2-y^2)^2 Q7, not (1-x^2)^2 y^2 (2-y^2) Q7.
Both are v1's Delta = 4 values, so it is one setting not changed. Neither half alone works at q_W (388 with only the ansatz left over, 562 with only the mass).

How we know the route: v1's own K figure (Delta = 4) fixes it. The same route with v1's stress tensor matches 12 sampled v1 points from q/q_W = 1 to 0.84 to 0.02% on the N = 150 grid.

## Why it was missed for so long

- The leftover factor y^2(2-y^2) depends on the coordinate y. Our saved q < q_W solutions use a different DeTurck reference, so their y isn't the paper's. **That was my slip**: the right formula matched at q_W to 4e-5 and seemed to fail elsewhere. Re-solving in the paper's gauge fixed it.
- I tried several hundred thousand formulas before this, so chance needs ruling out. The four numbers alone wouldn't do it. 73 points, the grid bumps, a second solution grid and no adjustable constant do.

## Version history (lead 1)

- The K figure file in v3 is byte-identical to v2 (made 30 Nov 2017). It wasn't remade when v3 corrected the critical-charge figure. That footnote is about the other figure.
- v1 used Delta = 4 throughout its nonlinear section. v2 changed to Delta = 2 and put factors of 4 in the action.
- v1's equations as printed are inconsistent: the scalar stress is half what the Maxwell current needs. v1's hairy solutions solve those printed equations: <O4>(r=0) is 108.51, 126.83, 156.09 at a = 8, 8.2, 8.5, against 108.51, 126.84, 156.11 in the figure. v2 fixes this.

## Our K, checked other ways (lead 3)

- New brute-force code: 4D metric, finite differences, full Riemann tensor, no shared curvature code. It gets RN-AdS (k = 1, 0, -1; L = 1) right to about 1e-9.
- On our a = 8.5, q_W solution it gives 714.93 against our 714.91 at (x,y) = (0.02, 0.722). Six other points agree to 0.03%.
- K from the metric equals K from the stress tensor.
- 407 can't be the true maximum for this solution: K >= 2 Ric^2 - R^2/3 for any static metric, and that part alone reaches 753 using only the fields and first derivatives.

## Other published curvature curves (lead 2)

| Curve | Result |
|---|---|
| 1412.1830, scalar-free, 1/(1+r^2)^(3/2) | agrees to reading accuracy, a = 2.5 to 4.0 (a = 4: ours 361.8, figure about 360). Same definition of K as ours |
| 1709.07880 v1, Delta = 4 | reproduced, but it isn't the metric's K (103.9 v 119.9 at q_W) |
| 1709.07880 v2/v3, Delta = 2 | reproduced, as above |
| 2401.07866, scalar-free, n = 8 | disagrees, not explained. a = 5.1: 30.5 v 32.4; 5.5: 37.3 v 37.2; 6.5: 84 v 68; 7.2: 212 v 144; 7.7: 557 v 334 |
| 1901.11096 (dilaton), 2008.02513 (self-interaction) | different theories, not compared |

For 2401.07866: with no scalar the slip above can't act, so it's a separate matter. Its a = 8 map has a colour bar starting at 15.0. With no scalar K = 24 + Weyl^2 + 8 E^4 (E^2 = |dA|^2/|g_tt|), so it can't go below 24. If that map is also scalar-free, it isn't R_abcd R^abcd; I didn't confirm that it is.

## Scalar-free maximum strength (lead 5)

- The papers claim a singularity: 1709.07880 says "a naked curvature singularity appears" at a_max. The evidence they cite is weaker. 1412.1830 says "we are unable to find background solutions with an amplitude above some (profile dependent) value a_max. In the irrelevant case, these solutions appear to be becoming singular". So it's where their solver stopped, with K rising (to about 500 in their figure).
- Ours at n = 2, a = 2.829 has K = 577, so K hasn't diverged at 2.64. The peak has moved to z of about 110 there, where a grid can miss it. That's a possible cause, not a shown one.
- n = 8 (7.97, 8.0, 8.07 in different places) is neither confirmed nor contradicted. This second mismatch stays open, and has nothing to do with the K slip.

## Does this put our main result in doubt?

**No.** Our result (critical charge peaks at 0.982 q_W near a = 9.8, then falls) uses folds in smooth solutions, not K.
- The slip hardly moves a critical charge read from K. Extrapolating 1/K to zero at a = 8.5 gives 0.9485 with the wrong K and 0.947 with the right one, over the same points. Published points: 0.949.
- So the slip does **not** explain why the published curve reaches 0.995 at a = 10. Don't claim it does.
- At a = 10, in the paper's gauge, we have smooth solutions down to 0.9943 (K = 3588, squared DeTurck vector 8e-7), just below their 0.995. Extrapolating 1/K from q/q_W = 1 to 0.9943 gives 0.980, or 0.981 with the wrong K, close to our 0.982.
- Linear extrapolation of 1/K is rough: it gives 0.942 to 0.949 at a = 8.5, where the critical value is 0.955.

What would cast doubt: solutions near 0.99 q_W at a = 10 whose squared DeTurck vector stops shrinking as the grid grows, or a converged solution from someone else showing K diverging at 0.995.

## Is it fair to the paper?

The slip is in one diagnostic plot. K still grows without sign of stopping as q falls, so the paper's point from that figure stands. The solutions agree with ours (scalar response at a = 8.5, q_W to 4e-5).

## If we ask the authors (a one-minute question)

> In the figure of the maximum Kretschmann scalar in arXiv:1709.07880v3 (a = 8.5, n = 8, Delta = 2), we read about 407 at q = q_W and 1547 at 0.96 q_W. We find 765 and 2629, for solutions that match your scalar response. We recover your curve to about 0.02% if the stress tensor used for K still has the Delta = 4 values, m^2 = 4 and Phi = (1-x^2)^4 y^4 (2-y^2)^2 Q_7. Could that setting have been left over from v1?

## Not done

- A fresh agent should try to break this before anyone is told.
- I compared arXiv versions only, not the journal version, and didn't search for a published correction.
- We only know the formula on the axis, where the maximum sits.

## Files (./)

- `w/code/all2.py`, `all2.out`, `an2.py`: all points, and the grid test. `w/code/hi.py`: second grid and a = 9 to 10.
- `w/code/fd4.py`: brute-force Riemann. `w/code/chi.py`, `lt3.py`: v1 route. `w/code/k14.py`, `em25.py`: 1412.1830 and 2401.07866.
- `w/state/kp2.dat`, `kretpub1.dat`: digitised v2/v3 and v1 curves. `NOTES-raw.md`: running notes with every failed attempt.
