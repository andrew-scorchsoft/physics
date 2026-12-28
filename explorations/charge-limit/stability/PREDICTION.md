# Prediction, written 28 December 2026 about 08:10 UTC, before any run or search

Nothing has been computed yet. What I've read: the paper, and the time, light, heavy/repeat and hover reports. The last one says a spherical star
past the fold in mu only oscillates at fixed charge, and instability starts at the maximum of the charge. That shapes what follows.

## Theory I expect to be able to argue
1. The background is static, with a real scalar of one sign. So the linear problem is invariant under t -> -t with complex conjugation.
   The conserved quadratic energy then splits as (kinetic, in the time-odd fields) + (potential, in the time-even fields), with no cross term.
   In a gauge with real scalar and maximal slices the kinetic part should be positive. Then every growing mode has REAL growth rate G.
   Collisions of frequencies (complex growth) would be excluded. This would be the Prabhu-Wald argument plus a charged scalar.
2. So growing modes can only appear through G = 0, along a continuous family.
3. BUT the turning point in a is not where that happens. A growing mode must keep the total charge fixed (delta Q = 0), and lets the scalar
   rotate (delta omega not 0). The static zero mode at a fold has delta omega = 0 and delta Q not 0. So:
   - n_Omega (index with charge free) goes 0 -> 1 at the fold,
   - n_Q (number of growing modes) stays 0 there, and goes to 1 only further on, where dQ/domega at fixed a passes through 0.
   Just past the fold I expect no exponential growth, only a slow leak of charge through the Poincare horizon (power law in time, second order).

## Numbers I expect
| test | prediction | odds |
|---|---|---|
| spherical stars, fixed charge | first growing mode exactly at the max of Q, not at the fold in mu | 95% |
| spherical, growth rates complex anywhere (nodeless) | never | 90% |
| planar, m = 0, zero modes of static operator from onset to fold | none before the fold, one at it | 92% |
| planar, m = 0, a growing mode immediately after the fold | none; it appears later on the second branch | 75% |
| planar, 0.985 q_W, a = 6.4 to 14 | stable throughout; lowest static eigenvalue dips near a = 9.8 without reaching zero | 90% |
| Delta = 8 at 1.02 q_W down the throat | stable | 80% |
| m = 1, 2 | no zero mode; the star is trapped sideways, m = 1 softest | 85% |
| scalar-free solutions beyond the onset | one growing m = 0 scalar mode, real G | 97% |

## What would surprise me
- Any growing mode, of any m, before the fold. That would gut the critical charges in the paper.
- A complex growth rate.
- A growing mode starting exactly at the fold in a.
- An m = 1 zero mode at a below the fold (the star slides off).
