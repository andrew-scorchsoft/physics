# Referee report: does the critical charge reach the weak gravity charge?

Theory and profile as in Crisford, Horowitz and Santos (arXiv:1709.07880): Delta = 2, mu(r) = a(1+r^2)^(-4), zero temperature, no scalar source. All charges are given as q/q_W with q_W = 2.

## Verdict

- **The project's numbers are right and the published ones at a of 9 and above are not.** NUMERICAL. Smooth static solutions exist at a = 10 and a = 11 with q = 0.985 q_W, where all three published curves say they don't.
- My folds match the project's to four decimals: 0.9747 (a=9), 0.9814 (9.5), 0.9818 (10), 0.9736 (11), 0.9601 (12). The curve peaks at 0.9822 near a = 9.8.
- **A likely cause, reproduced in large part.** The published gauge (DeTurck with pure AdS as reference) squeezes a stretch of the axis into an ever thinner strip. The spacetime stays smooth, but the coordinates nearly break. In that gauge my own code reports a runaway K at q of about 0.975, 0.985 and 0.992 for a = 9, 9.5, 10. The finite-element curve in arXiv:2008.02513 reads 0.9755, 0.9849, 0.9915. In a different gauge the same solutions have ordinary K.
- The claim holds for this profile and this family of solutions. The part about a going to infinity is an argument backed by runs to a = 20, not a result.

## 1. Equations, code and tests

I derived the reduced field equations by hand and put the paper's ansatz, its (x,y) square, and DeTurck with an AdS reference into new code. Chebyshev collocation in both directions, Newton with GMRES, a sparse factorisation of a low-order version as preconditioner, residual in extended precision. No project code was opened.

| Test | Result |
|---|---|
| All seven equations, xi^2 and K against a brute-force 4D tensor calculation on a random metric with random fields | agree to every digit printed (double precision) |
| Reissner-Nordstrom-AdS, field equations | residual 1e-16 |
| Reissner-Nordstrom-AdS, K | 30.07428530101 against exact 30.07428530101 |
| Small a: A_t against its exact integral | differ by 8e-8 at a = 0.01 and 8e-10 at a = 0.001, so the gap is the expected a^2 correction |
| Scalar onset at q_W | a = 6.2625 (published: about 6.27) |
| O2(r=0), q_W, a = 8.05 | 10.0564 (published figure: 10.0567) |
| O2(r=0), q_W, a = 8.5 | 12.0885 (published figure: 12.0889) |
| O2(r=0), q_W, a = 9.77 | 18.362 (published figure: 18.357) |

"Published figure" means read from the vector data inside the paper's PDF figures, good to about 0.0005.

## 2. The disputed points

NUMERICAL. **Yes, smooth solutions exist at both.**

The paper's own set-up can't reach them. On plain Chebyshev grids, raising a at q = q_W:

| Grid | Last a that converges | xi^2 at a = 9 | xi^2 at a = 9.4 |
|---|---|---|---|
| 40x40 | 9.1 | 2.0 | none |
| 60x60 | 9.4 | 0.11 | 56 |
| 80x80 | 9.4 | 8e-4 | 0.5 |
| 100x100 | 9.6 | 2e-5 | 1.2 |
| 40x140 | 9.7 | 6e-8 | 8e-4 |

xi^2 should be zero. 44x80 gives the same as 80x80, so y is what limits it.

The fix was to use an already converged solution (at a = 9, or later along the branch) as the DeTurck reference metric, on Chebyshev grids with points gathered near the axis and near y = 0.77. Then xi^2 drops to about 1e-10 and everything converges.

| Point | Grid | K max | O2(0) | xi^2 |
|---|---|---|---|---|
| a=10, q=0.985 | 36x120 | 9266.4 | 18.549505 | 2e-8 |
| | 48x120 | 9267.65 | 18.549505 | 2e-10 |
| | 48x150 | 9267.66 | 18.549505 | 4e-11 |
| | 64x150 | 9267.66 | 18.549505 | 4e-11 |
| | 48x150, different reference metric | 9267.66 | 18.549505 | 1e-10 |
| a=11, q=0.985 | 48x150 | 6374.49 | 24.125442 | 3e-11 |
| | 64x150 | 6374.50 | 24.125442 | 3e-11 |

Folds, found by arclength continuation through the turning point:

| a | 8.5 | 9 | 9.5 | 9.7 | 9.8 | 9.9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| Fold q/q_W | 0.95523 | 0.97473 | 0.98138 | 0.98213 | 0.98220 | 0.98208 | 0.98180 | 0.97363 | 0.96010 |
| K at fold (rough) | 6500 | 11700 | 19900 | 24800 | 27300 | 30000 | 31500 | 63000 | 96000 |

I'd trust q to about 1e-4. K at the fold is only good to about 10%, because q barely moves there while K changes fast. The branch turns back to larger q beyond each fold. The last points on some returning branches are poorly resolved, and nothing here relies on them.

**At fixed q = 0.985 q_W the static family runs without a break from a = 6.4 to a = 18.** K never passes about 9300 (near a = 10) and falls to 778 at a = 18. So for this profile the published statement that any q below q_W ends in a singularity is FALSE for this family at q = 0.985, as far as a = 18.

At q_W, K peaks near 2700 around a = 10.5 and falls to 513 at a = 20.

## 3. Why the published numbers differ

**What happens in the published gauge.** NUMERICAL. The metric function Q2, which measures proper length per unit y, grows a spike on the axis near y = 0.82. It is a coordinate effect: K and O2 agree with my other gauge wherever the spike is resolved. At q_W the spike height is 1.6 (a=9), 3.7 (9.5), 10.5 (10), 33 (10.5) and 113 (11). It also grows as q falls.

**What a solver in that gauge reports.** With points gathered on the spike (140 in y):

| a = 10, q/q_W | Spike height | K reported, published gauge |
|---|---|---|
| 0.9943 | 35 | 3635 |
| 0.9935 | 47 | 4912 |
| 0.9927 | 67 | 43000 |
| 0.9919 | 111 | 2.5 million |

The true K stays between about 3600 and 4300 over that whole range. The runaway is an error, but it looks just like a singularity.

| a | Runaway K in published gauge (mine) | 2008.02513 figure | 1709.07880 v3 figure | True fold |
|---|---|---|---|---|
| 8.5 | none before 0.956 | 0.9552 | 0.9550 | 0.9552 |
| 9 | about 0.975 | 0.9755 | 0.9777 | 0.9747 |
| 9.5 | about 0.985 | 0.9849 | 0.9910 | 0.9814 |
| 10 | about 0.992 | 0.9915 | 0.9950 | 0.9818 |
| 11 | already at q_W | 0.998 (from the brief) | none | 0.9736 |

At a = 8.5 there is no spike worth the name, and everyone agrees. The gap opens as the spike grows. That is what you'd expect if the published curves mark where the gauge fails. It also explains the climb towards 1: the spike at q_W itself grows roughly exponentially with a. Whether the spike truly becomes infinite, or only becomes unresolvable, I can't say. Its inverse height falls almost linearly in q and then flattens, just where my resolution runs out.

**Direct evidence in the published data.** NUMERICAL. The published O2(0) curve at q_W follows my converged one to 0.0001 (after a constant 0.0004 reading offset) up to a = 9.57. Then it drifts: -0.0008 at 9.615, -0.004 at 9.70, -0.006 at 9.79. My 40x140 run in the published gauge is off by -0.0007 at a = 9.6. When a solution is off by that much in O2, the region near the axis is already badly wrong: at 100x100 and a = 9.6 the O2 error is -0.0075 and K reads 90000 instead of 2147. So the published solutions were losing accuracy at q_W itself by a = 9.6.

**Copying the published recipe** (lower q until Newton fails, extrapolate 1/K to zero, last four points):

| Grid | a = 8.5 | a = 9 | a = 9.4 or 9.5 |
|---|---|---|---|
| 40x40 | 0.9575 | fails at 0.992 | doesn't converge at q_W |
| 60x60 | 0.9549 | 0.9865 | fails at 0.997 (a=9.4) |
| 44x80 | 0.9527 | 0.9767 | fails at 0.998 (a=9.4) |
| 44x100 | 0.9533 | 0.9775 | 0.994 (a=9.5) |
| 40x140 | not run | 0.9792 | 0.994 (a=9.5) |
| Published v3 | 0.9550 | 0.9777 | 0.9890 (9.4), 0.9910 (9.5) |

These use every point that converged. If you drop points with xi^2 above 1, the a = 9 answer falls to about 0.969. So I reproduce 0.977 at a = 9, and get within 0.003 at a = 9.5. I could not run the recipe at a = 10: none of these grids converges there at q_W. The authors must have used something finer or better placed. I say "likely cause" for 1709.07880 for that reason. For 2008.02513 the match is close at three amplitudes, but I haven't seen either code.

**Two more things in the published data.**
- The v3 points flatten out. From a = 9.6 to 10 they read 0.9925, 0.9937, 0.9945, 0.9949, 0.9950. Version 2 of the same figure peaks at 0.9953 at a = 9.9 and dips to 0.9950 at a = 10.
- The K figure in v3 is the same file as in v2, though v3's footnote says an earlier phase diagram had an error. Its straight-line extrapolation gives 0.950, which is v2's value at a = 8.5, not v3's 0.955.

## 4. K at a = 8.5, q = q_W

**K = 765.3** (NUMERICAL; the project has 763). It's 764 to 765 on every grid from 40x40 up and doesn't depend on the gauge. The published curve reads 407.0 at that point.

The published O2 for the same solution matches mine to about 0.0004, so the solution is the same and only K differs. What I tried, none of which works:
- **Coarse grids:** FALSE. 40x40 already gives 764.7.
- **Missing the axis:** the off-axis distance needed to read the published value changes from x = 0.071 to 0.022 along the curve, so it isn't one fixed grid column. FALSE as a single explanation.
- **A plain factor or offset:** the ratio runs from 0.525 to 0.62. FALSE.
- **Another invariant** (Weyl squared, Ricci squared, R squared, or simple mixtures): no fit better than about 4% without free coefficients that mean nothing.
- **Wrong scalar or Maxwell normalisation inside K** (factors 1/4, 1/2, 3/4, 4): no match.

So the 407 is unexplained. The Einstein-Maxwell K plot in arXiv:2401.07866 doesn't match mine either, this time on the high side (about 160 against 111.7 at a = 7, read by eye). K itself passed the exact-metric and brute-force tests, so I'd stand by 765.

## 5. What follows, and what doesn't

**Follows (NUMERICAL).** On the ground-state hairy family without hovering black holes, for Delta = 2 and n = 8, the least charge peaks at 0.9822 near a = 9.8 and falls to 0.960 by a = 12. Static solutions at 0.985 q_W exist at every a tried up to 18. The published evidence for an exact match, for this profile, goes away.

**Weak points in the proposed claim.**
1. **One profile, one mass.** The conjecture is about the charge that protects against all profiles. Another profile could come closer to q_W, so this doesn't show the general bound is below q_W. This is the biggest gap.
2. **Other families.** I followed one family. Others can only lower the charge needed for some smooth solution to exist, so 0.982 is an upper limit for that question on this profile. The returning branch wasn't followed to its end.
3. **Hovering black holes.** Not built here. With charged matter present they might form during a slow ramp, as 1709.07880 itself says. That could keep censorship safe below 0.982 too.
4. **Stability.** Not computed. A fold brings a zero mode, so the lower-K side is the natural stable one (ARGUED). Other instabilities, including non-axisymmetric ones, are open.
5. **Slow ramps.** Static solutions matter only if a slow ramp follows them. That needs stability and a time evolution. Both sides rest on this assumption. At zero temperature there is no gap, so "slow enough" needs care.
6. **A fold isn't a singularity.** At the fold K is finite, around 30000. What happens to a ramp that passes it is unknown. "Critical charge" should be defined as where this family ends, not where curvature diverges.
7. **a going to infinity.** ARGUED only. A large flat extremal black hole is unstable to the scalar near its horizon when q^2 > 2m^2 + 3 = 2 Delta(Delta-3) + 3. I rederived this from the AdS2 throat (radius squared 1/6). It is -1 for Delta = 2, so any charge will do. That removes the reason to expect q_W to be special at large a, but it doesn't prove smooth solutions exist, or fix the limit. The flat hairy ground state for negative m^2 has a mildly singular horizon (arXiv:0908.3677, the section on q^2 > |m^2|/6), so the limit isn't trivially smooth. The numbers point the right way: K falls with a at both q_W (to a = 20) and 0.985 q_W (to a = 18).
8. **It's special to light scalars.** The flat threshold passes q_W at Delta = 3 + sqrt(6), about 5.45. Don't carry the large-a argument over to heavier fields.
9. **No clean account of the 407.** Say so openly.

**Wording I'd accept.** "For Delta = 2 and n = 8, the family of static hairy solutions without hovering black holes ends at a fold. The charge at the fold peaks at 0.982 q_W near a = 9.8 and has fallen to 0.960 q_W by a = 12, so for this profile it doesn't approach the weak gravity charge over the range we studied. Published values rise towards q_W in a gauge whose coordinates nearly break down in the same place, which is a likely cause of the difference."

Drop "isn't approached as a goes to infinity", or label it an argument.

**What would change my mind.** A solver with a different gauge that fails at a = 10, q = 0.985 q_W while keeping xi^2 below 1e-8. Or the authors' solutions showing real curvature growth at a = 10, q = 0.995 q_W with the Q2 spike resolved.

## Limits of this report

- Both of my gauges share one code for the field equations, though that code was checked against a separate tensor calculation.
- I had the project's fold values in the brief, so I wasn't blind to the answer.
- The 2008.02513 values are read from a bitmap, good to about 0.0005. The 2401.07866 critical charges were not digitised.
- One run went over the 3 GB memory cap (about 3.6 GB) for under two minutes before I stopped it.
- Papers opened: 1709.07880 (v1, v2, v3), 2008.02513, 2401.07866 (searched, not read in full), 0908.3677 and 1604.06465 (searched for the relevant parts).
