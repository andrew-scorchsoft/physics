# Two-dimensional check of the 1/r claim

Date: 27 December 2026. Everything here is NUMERICAL unless marked otherwise. No specialist has checked it, and no second agent has refereed it.

## Verdict: the claim holds in part

- **Holds:** for the smooth profile a/sqrt(1+r^2) with Delta = 2, q_W is not the critical charge. The singular line peaks at about 0.89 q_W.
- **Holds:** for Delta = 6, a scalar at q_W does not destabilise the scalar-free solution before a = 0.678.
- **Not supported:** that 0.65 to 0.8 q_W is enough. I found no such solution for the smooth profile. Raising the amplitude from zero below about 0.89 q_W meets a curvature blow-up near a = 1 that the scale-invariant equations cannot see.
- **Wrong word:** "smooth". With the scalar present, a 1/r tail gives a horizon with diverging tidal forces at every charge tested. Curvature scalars stay finite there.

## Sources

- 1709.07880 section III: "q >= q_W = Delta/L", from superradiance of an arbitrarily small extremal black hole.
- Action, equations, boundary conditions and the profile a/(1+r^2)^(n/2) are from 1709.07880, section IV. The paper uses n = 2 to 10 there. n = 1 is the 1/r case, which 1702.05490 quotes with maximum 0.678.

## Method

- Coordinates: z = rho w, r = rho sqrt(1-w^2), s = log(rho). The equations then depend on s only through the boundary data.
- Einstein-DeTurck, Maxwell and scalar equations, Newton's method, exact Jacobian by automatic differentiation. Chebyshev in w (20 to 44 points, clustered at the axis), eighth-order finite differences in s (60 to 131 points).
- Reference metric: pure AdS, except the a = 2 runs below 0.9 q_W, which use the previous solution as reference.
- xi^2 is the squared DeTurck vector, which must vanish. K is the Kretschmann scalar with L = 1 (24 for pure AdS).

## Validation

| Check | Mine | Published or exact |
|---|---|---|
| Maximum for exact 1/r | 0.67748 (stepping past the fold) | 0.67750 (exact, max of r0^2(1+2r0-3r0^2)), 0.678 published |
| n = 8, Delta = 2 onset charge / q_W at a = 6, 6.27, 7 | 1.049, 0.999, 0.878 | about 1.05, 1.00, 0.88 (read off figure) |
| n = 8 maximum | solver fails between 7.90 and 7.97 | 7.97 (table), about 8.07 (figure) |
| n = 2 maximum | still good at 2.76 (K = 359, xi^2 = 3e-5) | 2.64 |
| Scale-invariant scalar solution, a = 1, q = q_W | axis data agree to 7 digits | my own separate shooting code |

- Convergence: n = 2, a = 2.6 gives K = 135.5 on three grids, with xi^2 falling from 2e-4 to 2e-7. n = 1, a = 1, q = 0.91 q_W gives K = 4426 to 4490 on four grids.
- **Two mismatches.** My n = 2 solutions run past the published 2.64. My peak K for n = 8, a = 8.5 is 753, 1139, 1535, 2475 at q/q_W = 1, 0.98, 0.97, 0.96. The published figure reads about 410, 620, 875, 1570. The blow-up sits at about the same charge (0.945 to 0.95) in both. I did not find the cause.

## Linear instability on the smooth 1/r background

The threshold drifts slowly with box size in log(rho). It tends to the charge where the far region violates the AdS2 stability bound. I found no bound state below that. Extrapolated values agree with the far-region value to about 0.6% for 0.5 <= a <= 0.67.

| Delta | threshold / q_W at a = 0.6 | at 0.65 | at the maximum 0.6775 |
|---|---|---|---|
| 2 | 1.114 | 0.979 | 0.857 |
| 4 | 1.285 | 1.124 | 0.977 |
| 5 | 1.318 | 1.151 | 0.999 |
| 6 | 1.339 | 1.169 | 1.014 |
| infinity | | | 1.076 (r0/a, exact) |

The last column, and all of Delta = 5, are far-region values, not separate two-dimensional runs. So the claim about large Delta holds, starting just above Delta = 5, but the margin is only 1.4% at Delta = 6. For Delta = 2 below 0.857 q_W, the scalar-free solution stays linearly stable up to its maximum.

## Nonlinear solutions, Delta = 2, smooth 1/r profile

Largest K. A dash means not run or not trustworthy. Most entries have xi^2 below 1e-3. The weak one is a = 1.5 at 0.90 (xi^2 = 0.1). For a = 2 at 0.87 and 0.85, xi^2 is not meaningful because the reference moves with the solution; there I checked the far-region K against shooting (within 2%).

| q/q_W | a=0.85 | 0.9 | 0.95 | 1 | 1.5 | 2 | 3 | 5 |
|---|---|---|---|---|---|---|---|---|
| 1.00 | - | - | - | 594 | 791 | 591 | 412 | 374 |
| 0.92 | 1573 | 2344 | 2936 | 3276 | - | - | - | 583 |
| 0.90 | 3537 | 5745 | 7198 | 6900 | 2850 | 1766 | - | 669 |
| 0.87 | - | - | - | - | - | 2513 | - | 841 |
| 0.85 | - | - | - | - | - | 3157 | - | - |

- At a = 1, 1/K falls in a straight line with q (K = 4541, 5491, 6963 at 0.91, 0.905, 0.90) and extrapolates to zero at 0.881 q_W.
- The same extrapolation gives about 0.884 at a = 0.85 and 0.886 to 0.891 at a = 0.9. The top of the singular line is 0.89, give or take 0.01.
- The peak sits far out on the axis (s = 5 to 9). The scale-invariant equations miss it because the solution must run from its smooth centre to the far region.
- At larger a the peak drops towards the scale-invariant value, so solutions exist below 0.89 q_W: a = 2 down to 0.85 q_W, a = 5 down to 0.87 q_W. Lower charges failed numerically. That is a resolution or gauge limit, not evidence that no solution exists.
- At q = 0.8 q_W I have no solution for the smooth profile. The scale-invariant equations do have solutions there with finite K (about 2700 at a = 2), and at 0.7 and 0.65 q_W too.

**Control, n = 8.** At exactly q_W, K grows with a (433, 753, 1290 at a = 8, 8.5, 9), and at a = 8.5 it blows up near 0.95 q_W. Both fit the published line rising to q_W. For n = 1, K at q_W falls with a beyond 1.5. I did not trace the n = 8 line to a = 10 with trustworthy accuracy.

## Is the horizon singular?

Yes, in the tidal sense. This is the effect described by Hickling (1504.03723).

- With a charged scalar that does not die off, the scale-invariant solution loses its SO(2,1) symmetry.
- For a null ray down the axis, affine distance x from the horizon, R_kk = C/x^2 with C = 4 q^2 phi^2 h^2 M^2/N^2 (from the metric, A_t = h/rho and phi on the axis). For a = 1, q = q_W: C = 1.77 from the ordinary differential equations and 1.75 from the two-dimensional solution. For a = 2: 1.87 and 1.86.
- C is above 1/2 in these cases, so neighbouring rays would refocus infinitely often on the way in.
- For n = 8 the scalar dies off as 1/rho and R_kk tends to a finite constant (about 9.6 E^2 at a = 8.5). That horizon shows no such divergence.
- The scalar-free 1/r solution has the full symmetry, so its horizon is regular.
- Small temperature (argument, not computed): it should replace the singular surface with an ordinary horizon, leaving tidal forces of order 1/T^2.
- So for 1/r tails, no charge gives a fully smooth zero-temperature endpoint once the scalar turns on.

## What could still rescue the match with q_W

1. Instability of the solutions with the scalar between 0.89 and 1 q_W. Not tested.
2. A competing solution, such as a hovering black hole. 1702.05490 says these had not been built for n = 1.
3. Time evolution. A slow ramp may not follow the static family, and the tidal singularity may count as a violation.
4. Amplitudes above 5, or other profiles with a 1/r tail. Not tested.
5. The two mismatches above, if they turn out to signal an error of mine.
