# Does the same setting explain the published critical-charge curve?

28 December 2026. Same agent as the referee report beside this. Nobody has refereed this part, and no specialist has checked it.

**Verdict: neither the leftover setting nor the extrapolation explains the published critical-charge curve at strong fields. Grid resolution is the likely cause from about a = 9.5 up, but I couldn't reproduce their exact numbers. Our peak at 0.982 isn't in doubt.**

## 1. Is our peak safe? Yes, as far as I can test it
- I put the stored near-turning solutions through my own curvature code. It uses the plain field equations with no DeTurck term, at 6,000 random points between grid points.
- **At a = 10** there are good solutions at q/q_W = 0.995, 0.99, 0.985 and 0.98196. K there is 3,424, 5,043, 9,262 and 23,450. The worst relative error is 1.6e-4, and the boundary data are exact.
- **Near the turning point** at a = 8.5, 9, 9.5, 9.7, 9.8 and 9.9 (0.95525, 0.97475, 0.98150, 0.98213, 0.98220, 0.98208), the worst error is 7e-5.
- **In the paper's own gauge**, I get resolved solutions at a = 10 down to 0.9935 (K = 3,797). That is already below their 0.9950. The scalar response at 0.995 is the same in both gauges (19.25671).
- **Limits:**
  - I confirmed that these solutions exist. I didn't re-derive the turning points themselves.
  - The fall from a = 9.8 to 10 is only 0.0004. The bigger falls at a = 11 and 12 carry the case, and those stored solutions have worst-point errors of about 2% (typical error about 1e-5).
  - Don't quote the stored files `d10_min`, `f10_last` or `fo12.0_min`: they're poorly resolved.

## 2. Leftover setting and extrapolation: no
These are zeros of a straight line through 1/K, from resolved paper-gauge solutions. The ranges cover K limits of 2,000 to 4,000 and fits to the last 2, 3, 5 or all points.

| a | True K | Leftover K | Published v2 | Published v3 | Our turning point |
|---|---|---|---|---|---|
| 8.5 | 0.942–0.948 | 0.945–0.949 | 0.9500 | 0.9550 | 0.9552 |
| 9 | 0.9675–0.970 | 0.969–0.971 | 0.9800 | 0.9777 | 0.9747 |
| 9.5 | 0.977–0.978 | 0.978–0.980 | 0.9925 | 0.9910 | 0.9814 |
| 10 | 0.980–0.981 | 0.981–0.982 | 0.9950 | 0.9950 | 0.9818 |

- The leftover setting moves the answer by only 0.001 to 0.003. At a = 9.5 and 10 both versions miss by more than 0.01.
- The fitting range matters little, except for true K at 8.5. The a = 10 leftover range uses K below 2,000; beyond that, noise on my grid spoils the fit.
- The inferred 151-point grid and a fine grid give the same zeros to about 0.001 where the solution is resolved.
- v2's 0.9500 at a = 8.5 does fit the leftover extrapolation (0.949, or 0.950 from their own last dots). That is the only match.

## 3. Grid: the likely cause, not proven
- **Their grid.** A plain Chebyshev grid with N = 150 in y (40 to 60 in x) also reproduces the last K-figure dots at a = 8.5, which I had called unexplained:

| q/q_W | Mine on that grid | Published |
|---|---|---|
| 0.9595 | 1612.66 | 1612.70 |
| 0.957 | 2177.0 to 2177.3 | 2177.57 |
| 0.9565 | 2349.6 to 2350.2 | 2350.78 |

  - The very last dot is still 0.7% off. So N = 150 looks like the grid they solved on, not just a plotting grid.
- **What it does at stronger fields.** At q = q_W on 40x150, the leftover K is 1,159 at a = 9.5, 5,177 at 9.7 and 27,254 at 9.9. Resolved, it is about 1,121 at 9.5 and 1,488 at 10. The squared DeTurck vector climbs from 0.08 to 180.
- This false growth looks like a singularity near q_W. Yet the scalar response still matches their figure to about 1e-5, so nothing would look wrong there.
- **Where solving stops at a = 10** (N = grid size in y, with 40 in x). It isn't at 0.995, and it slides down as the grid grows:

| N | 100 | 150 | 200 | 300 |
|---|---|---|---|---|
| Last converged q/q_W | 1.0075 | 1.0050 | 1.0013 | 0.9988 |

- At a = 9.5 it stops at 0.9950 for N = 150 and 0.9913 for N = 300. At a = 9 it stops at 0.9797 for N = 150.
- Those endpoints straddle the published values, but no single grid gives all of them. I could tune grid, step and fitting window to hit 0.995, and that would prove nothing.

## 4. The published curve rests on very few computed points
- **v2:** the 21 plotted points are samples of a smooth interpolating curve. Their second differences are constant to about 1e-8. Above a = 8.5 it is fixed by 0.9500, 0.9800, 0.9925 and 0.9950 at a = 8.5, 9, 9.5 and 10, all multiples of 0.0025.
- **v3:** from about a = 8.8 to 10, one parabola fits every plotted point to about 6e-6. So that whole stretch holds only about three independent numbers. The parabola itself peaks at a = 9.96.
- So "still rising and levelling off at 10" is partly the interpolation. The 0.9945 at 9.8 probably isn't a computed value. Our real disagreement is with two or three numbers, mainly those at 9.5 and 10.

## 5. What changed from v2 to v3
- v3 adds a second, turning branch near a = 8 and moves a_max to about 8.07.
- It shifts 8.5, 9 and 9.5 (0.9500 to 0.9550, 0.9800 to 0.9777, 0.9925 to 0.9910) and keeps 0.9950 at a = 10.
- At 8.5 and 9, v3 moved towards our values.
- Neither K formula reproduces v2 beyond a = 8.5. I didn't test the region near a = 8.

## Predictions and freedom used
- `PREDICTION.md` was written first, though I had already seen the earlier report's a = 10 estimate.
- **Right:** the leftover makes under 0.003 difference; neither K gives 0.991 or 0.995; the peak survives.
- **Wrong:** I gave 45% odds that some coarse plain grid would stop within 0.002 of 0.995 at a = 10. None of those I tried did.
- **Choices I had:** two K formulas, about 15 fitting windows and seven plain grids that solved. I'm not claiming any match picked out from those.

## What you can say
- **Fair:** "We find smooth solutions at a = 10 below 0.995, checked by independent code. In the paper's coordinates, a grid like the one its K figure points to is under-resolved there, and that makes K appear to diverge near q_W."
- **Not fair:** "The leftover setting explains the curve", or "we know why they got 0.995".

**Best next test:** re-solve at a = 9.5 and 10 on a grid clustered near y = 0.83, in their gauge, down to the turning point. If the authors are ever asked, the useful question is what grid they used for a >= 9.5.

**Has this met the project's bar?** No. It strengthens our existing result.
