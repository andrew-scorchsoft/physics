# Does a hidden black hole take over where the smooth solutions end?

Delta = 8, charge exactly at the weak gravity value (q = 8), boundary potential a(1+r^2)^(-4), zero temperature on the boundary. L = G = 1. One agent, one code for the holes, no referee and no specialist check. Labels: PROVED, NUMERICAL, ARGUED, CONJECTURE.

## Short answer

- **Available: yes. NUMERICAL.** Just past the end of the smooth family (a = 7.245) I built static hovering black holes with an ordinary, non-extremal horizon, both without the scalar and with it. The ones without it were followed from a = 6.5 to 9.05, the ones with it from 7.256 to 7.87.
- **Reached by the dynamics: plausible, not shown.** The energies say that at the fold the big scalar-free holes are out of reach. Only a small hole with scalar hair (areal radius about 0.1 or less) could be, and that is borderline within my errors.
- **So the fold is not evidence of an exposed singularity.** It is also not evidence that censorship survives. Only a time evolution of the real problem can decide.

## 1. The two-dimensional holes (NUMERICAL)

**Method.** Einstein-DeTurck equations in one chart: spherical coordinates of hyperbolic space centred on the hole. The hole is the inner edge, the conformal boundary the outer edge, the two axis pieces are the poles, and the whole Poincare horizon is the single boundary point c = +1. Static time is Poincare time. The reference metric has a non-extremal horizon with constant surface gravity. A_t = y^2 Q5 with y = 0 at the hole, so A_t vanishes on both horizons. 1412.1830 uses two patches because its holes are extremal; here one is enough. The seed is the smooth solution with a small charged hole put at the balance point of section 2, after a change of coordinates that makes the local metric round. Plain Newton then converges. The earlier attempt aimed at extremal holes directly, which is the hard end.

**Checks**
- Exact Reissner-Nordstrom-AdS: residuals fall from 1e-6 to 1e-9 with resolution, Kretschmann right to 2e-10.
- Small holes obey the balance formula of section 2. At a = 6.75 a fit gives 4 pi T r = 0.0425 as r goes to 0, against 0.0420 predicted. At a = 6.5: 0.0943 against 0.0939.
- A first-law identity not imposed anywhere, dS/da at fixed T = d(int p rho)/dT at fixed a: 0.92 against 0.90 at a = 6.958.
- Published result (1412.1830, right-hand figure of its entropy plot, which I re-digitised). Extremal radius r = sqrt(S/pi), theirs at a* = 6.99 against mine at T near 0:

| a | published | mine |
|---|---|---|
| 7.256 | 0.206 | 0.215 |
| 7.638 | 0.325 | 0.331 |
| 9.053 | 0.603 | 0.608 |

  The curves have the same shape, shifted by 0.3 per cent in a (0.02 to 0.03). I did not find the cause. The earlier digitisation (S_n8.npz) ignored the size of the plot marker. The error runs nearly along the curve, so the radius at a given a hardly moves (0.2084 against 0.2059 at a = 7.256), and the earlier report's window is not materially affected.
- S(Q) of the extremal limit matches the exact near-horizon formula to better than 1 per cent.
- Grid tests: r at a = 7.256, T = 0.01827 is 0.30433 on three grids. Hairy hole at T = 0.0066: r = 0.1029, 0.1027, 0.1029. The DeTurck norm is largest at the Poincare-horizon point (about 3e-4) and about 1e-7 or below next to the hole. In the coldest and smallest hairy holes (r below 0.05) it rises to 0.1 to 0.9, so treat those as rough.

**Holes without the scalar** at T = 0.01827: r = 0.205 (a = 7.02), 0.304 (7.256), 0.410 (7.638), about 0.54 (8.24), about 0.68 (9.05). At a = 7.256 the family runs from T = 0 at r = 0.215 up to a largest T of about 0.037 near r = 0.43 and then turns towards a hole far above the star.

**Do they resist the scalar at q = q_W?** Smallest charge that allows a static scalar mode on the hole, divided by q_W, Delta = 8:

| a | T | q_crit/q_W |
|---|---|---|
| 7.256 | 0.0166 | 1.117 |
| 7.256 | 0.0097 | 1.070 |
| 7.256 | 0.0042 | 1.020 |
| 7.256 | 0.0014 | 0.984 |
| 7.256 | 0.0001 | 0.946 |
| 7.638 | 0.0015 | 1.021 |
| 7.638 | 0.0002 | 0.980 |

So at a = 7.256 scalar-free holes warmer than about 0.0026 have no static scalar mode at q_W. I read that as stable to the scalar (ARGUED, since it assumes instabilities start at zero frequency). For Delta = 10 the same holes are stable above T of about 0.0014. Colder ones grow hair.

**Holes with the scalar around them.** At a = 7.256 they branch off at T = 0.0026, r = 0.225, and shrink as the scalar grows:

| T | r | scalar on the horizon | largest scalar | Kretschmann, horizon |
|---|---|---|---|---|
| 0.0031 | 0.200 | 0.034 | 0.089 | 5.8e3 |
| 0.0066 | 0.103 | 0.164 | 0.235 | 5.6e4 |
| 0.0069 | 0.074 | 0.242 | 0.294 | 2.0e5 |
| 0.0037 | 0.051 | 0.343 | 0.374 | 9.5e5 (rough) |

T peaks at 0.0071 near r = 0.08, then falls towards zero near r = 0.035 with the scalar on the horizon still growing. That end looks singular (rough). At fixed T = 0.0066 the hairy hole was followed to a = 7.87, where r = 0.066.

I searched arXiv titles and abstracts once (27 December 2026) for "hovering" black holes and found only 1412.1830. That is not a proper prior-work search. 1412.1830 predicted that both non-extremal and hairy hovering holes should exist.

## 2. A small hole in a smooth solution

Let N = sqrt(-g_tt), A = A_t in the static gauge, phi = A/N at the hole, r the areal radius, r much less than 1.

1. **Potential.** At a bifurcate horizon N goes to 0, so A^2 Phi^2/N^2 is finite only if A_t = 0 there wherever Phi is not zero. This is standard (PROVED, two lines). It also gives zero flux of charge and energy through the horizon, so the hole is in equilibrium with the cloud. A_t is zero on the Poincare horizon too, so no freedom is left.
2. **Charge.** Near the hole the metric is flat-space Reissner-Nordstrom. The horizon potential is zero if Q/r = phi. Hence Q = phi r, M = r(1+phi^2)/2.
3. **Temperature.** 4 pi T r = N(1 - phi^2) = W, where **W = (N^2 - A^2)/N**.
4. **Force.** Balance is M grad N = Q grad A. Put A = phi N: grad phi = [(1-phi^2)/(2 phi)] grad ln N, which is the same as **grad W = 0**. Equivalently the energy at fixed entropy is E = M N - Q A = r W/2, and the hole sits where it is stationary.
5. **Scalar.** Near a small hole with A_t = 0 on it, Phi is constant to leading order. The hole has no scalar charge at order r, so no extra force.

This is ARGUED (leading-order matching) and checked numerically in section 1. Corrections add a positive multiple of r^2 to 4 pi T r. **A small hole needs W > 0, that is phi < 1.** If W < 0 there is a smallest possible hole, r of order sqrt(|W|).

**Applied to the hairy smooth solutions (Delta = 8, q = q_W):**

| a | phi at the star | W at the star |
|---|---|---|
| 7.159 | 1.054 | -0.023 |
| 7.238 | 1.147 | -0.036 |
| 7.2445 (fold) | 1.187 | -0.039 |
| 7.225 (past the fold) | 1.279 | -0.046 |

- W is negative on both sides of the fold and does not cross zero. **So an arbitrarily small hole cannot sit in the star on either side, and the hairy-hole family does not join the smooth family at the fold.** It starts from the scalar-free hovering hole instead, as section 1 shows. The spherical model behaves the same way: phi at the centre is above 1 all along its q = q_W branch.
- There is a second balance point on the axis well above the star (height about 5.5, phi = 0.54, W = 0.09) on both sides. It is a maximum of W, so a hole there is pushed away. It hides nothing.

## 3. Which way would it go?

**Turning points.** Everything is static at a fold, so one mode has zero frequency there. In the planar problem that mode keeps the boundary potential fixed and the total charge is zero for this profile, so it is a fair candidate for the start of instability on the second branch (ARGUED, no mode calculation done).

**What papers say (opened).**
- 1606.00830 (same theory in global AdS4): solitons go unstable at extrema of mass and charge. Past a threshold the soliton "is destroyed and collapses to a hairy black hole".
- gr-qc/0007039 (flat space, no charge): unstable boson stars either form a black hole or disperse.
- 1601.01384: an unstable charged hole in AdS4 settles to a stable hairy one.
- 1610.03496: for intermediate charges the zero-size limit of hairy holes is "likely singular and certainly not the soliton". That was for a massless scalar, so it is a parallel to section 2 and not a test of it.
- 1709.07880 itself says hovering holes "might be possible for q < q_W" and that a full evolution is needed.

**My evolution of the spherical model (NUMERICAL).** A slow ramp of mu there is empty: with no scalar source the total charge cannot change. So I evolved perturbed static stars at fixed charge instead.

- The fold in mu (scalar 0.425, mu = 1.0464) is **not** where instability starts at fixed charge. A star past it (0.44), with its fields scaled down by 1 per cent, just oscillates to t = 59. Scaled up by 1 per cent, which puts its charge above the largest a star can have, it collapses.
- Past the maximum of charge and mass (scalar about 0.475): a star at 0.54 scaled up by 0.1 per cent collapses. f/(1+r^2) falls steadily to about 1e-4 at r = 0.214 by t = 31. Scaled down by 0.1 per cent it swings to the stable branch and back, with no hole by t = 59.
- In the collapse the Kretschmann scalar outside the forming horizon stays below 3900, falls slowly at the end, and agrees between 1024 and 2048 points. The big curvature (1.3e6) is inside.
- Every star on this branch is heavier than the extremal scalar-free hole of the same charge, so collapse is allowed.

**How far to trust that model.** It shows that collapse hides the curvature once a star collapses, and that migration is the other outcome. It does not fix which happens in the planar case. There charge and energy can leave through the Poincare horizon, there is no reflecting box, and the model also folds at Delta = 2 to 6 where the planar problem does not.

**Energy test in the real planar problem (NUMERICAL).** With the source held fixed, the energy (including the source term) can only fall, by loss through the Poincare horizon (ARGUED). For static families dG = T dS at fixed a and dG = -(int p rho) da without a hole. Relative to the smooth scalar-free solution at a = 7.2445:

| state | G |
|---|---|
| hairy star at the fold | -0.0032 |
| extremal hole, no scalar | -0.0026 to -0.0027 |
| warmer holes, no scalar | higher still |
| hairy holes, r from 0.23 down to 0.04 | from about -0.0026 down to about -0.0033 |

The extremal value was found along two different paths, which agree to 1e-4. The hairy-hole numbers were computed at a = 7.256 and shifted.

- **At the fold the star already lies about 0.0005 below every scalar-free hovering hole.** If energy can only be lost, it cannot settle to one at that field strength (ARGUED). The gap is about five times the difference between my two integration paths, but the star and the holes come from different grids, so an independent check is needed.
- A hairy hole can lie at or just below the star only if it is small, r of about 0.1 or less. The gap is no bigger than my error, so I cannot say whether there is any room at all. Pushing a further up puts more energy in, and I did not work out how much is needed.

## 4. Verdict

At a slightly above 7.245 a hidden black hole is **available** (NUMERICAL). That it forms is **possible but undecided** (CONJECTURE). If one takes over right at the fold, it should be small and carry scalar hair, not one of the known 1412.1830 holes.

**A careful paper may say**
- At Delta = 8 the weak gravity charge does not guarantee a smooth, horizonless static end state.
- Static solutions with a regular horizon do exist there, at the same field strength and charge. So the fold is not a counterexample to censorship, and is not evidence that the weak gravity charge is too small to protect it.
- Whether slowly raising the field reaches such a hole is open.

**It may not say** that the weak gravity charge fails for heavy scalars, or that it succeeds.

## What would settle it
1. A 2+1 dimensional time evolution at Delta = 8, a ramped slowly past 7.245.
2. A sharper energy comparison between the fold star and the small hairy holes (error near 1e-5).
3. An independent code for the hairy hovering hole.

## Limits
- Each process used one thread, but for short spells three ran at once, one more than the two-core limit I was given.
- No stability test of the holes under metric or position changes.
- Balance points were looked for on the axis only.
- Hairy holes built only for a from 7.256 to 7.87, not up to 9.
- The coldest hairy holes are rough.

## Files
`nh.py` (solver and exact check), `t_ex.py`, `seed.py`, `track.py`, `go.py` (tracking), `qh.py` (scalar modes), `hairgo.py` (hairy branch), `hires.py` (grid tests), `W.py` (balance function), `thermo.py`, `G2.py`, `G3path.py`, `GF.py` (energies), `dig.py`, `dig2.py` (published figure), `evo.py`, `t_evo.py`, `scan1.py`, `toyphi.py` (spherical model). Helpers copied from the earlier solver: `fd2.py`, `hov.py`, `pde_orig.py`, `g3.py`, `bare.py`, `hair.py`, `toy.py`. Logs: `A3` (a at fixed T), `D1`, `E76`, `E9` (cooling), `F1`, `F2` (hairy holes), `X1`, `X2`, `evo_*`.
