# Heavy scalars at the weak gravity charge: do the hairy static solutions end?

Everything here is NUMERICAL unless a line says otherwise. No specialist has checked it, and no second person or agent has either. Whoever set the question has a pre-recorded prediction. I was not told it.

## Short answer (n=8 profile, q_W = Delta)

| Delta | q/q_W | what the static, horizonless hairy branch does | furthest or turning amplitude |
|---|---|---|---|
| 2 | 1 | carries on | followed to a=14.62 (control, passes the published a=10) |
| 4 | 1 | carries on as far as followed | a=9.18 |
| 6 | 1 | carries on, only just | a=7.73 |
| 8 | 1 | **ends in a fold** | a_max=7.245 |
| 10 | 1 | **ends in a fold** | a_max=7.169 |
| 8 | 0.95 | ends in a fold | a_max=7.224 |
| 8 | 1.01 | no fold as far as followed, outcome undecided | a=7.42 |
| 8 | 1.02 | carries on as far as followed | a=7.55 |
| 8 | 1.05 | carries on as far as followed | a=8.27 |
| 8 | 1.10 | carries on as far as followed | a=9.18 |
| 8 | 1.15 | carries on as far as followed | a=10.03 |
| 8 | 1.20 | carries on as far as followed | a=11.80 |

"Carries on as far as followed" means only that. Nobody can follow a branch numerically to infinite a.

So at exactly the weak gravity charge, the heavy scalars Delta=8 and 10 do not give a static horizonless solution at larger amplitude on the branch that starts from the onset. The bare solution goes on to a of about 8, so between 7.245 and about 8 (Delta=8) the only static horizonless solution I know of is the bare one, and it is unstable to the scalar there.

I looked only at the branch connected to the onset. A separate branch at larger a is not ruled out (see Limits).

## Set-up and method

- Action, conventions and boundary conditions as in arXiv:1709.07880, with L=1, T=0 and mu = a(1+r^2)^(-n/2).
- Einstein-DeTurck equations in 2D. High-order finite differences radially, Chebyshev in angle, a steep z^(Delta-1) factor taken out of the scalar, a grid that follows the star, and pseudo-arclength steps so that folds are passed.
- When the gauge became badly sheared I replaced the reference metric by the last solution found. The answers do not depend on this: a(Phi) agrees with the AdS-reference runs.
- Phi is the largest value of the scalar on the axis. K is the largest Kretschmann scalar (24 in pure AdS). xi^2 is the largest DeTurck norm, zero for a true solution.

**Checks**
- The field equations in the borrowed code were re-derived symbolically by a different route. Residuals agree to about 1e-15 for all 7 equations.
- Published values recovered: the Delta=2, n=8 onset at a=6.263 (published 6.27), the bare n=8 point-particle threshold at a=6.99 (published 6.99).
- Delta=2 control past a=10, as asked: xi^2 = 2.5e-9 at a=10.02, 2e-8 at a=12.40, 4e-7 at a=14.62. K peaks at about 2500 near a=10 and then drops to 1016.
- Two boundary identities that are not imposed (stress tensor trace, and its conservation with source rho d(mu)). Conservation holds to 0.6 per cent on the Delta=8 and Delta=2 q=q_W solutions and to 2 to 4 per cent on the worst others. Trace holds to between 2e-4 and 5e-2. These use third derivatives at the boundary, which are the noisiest numbers in the calculation.

## The fold at Delta=8, q=q_W

| a | Phi | K | xi^2 |
|---|---|---|---|
| 7.2084 | 0.371 | 2747 | 3e-9 |
| 7.2379 | 0.427 | 5596 | 6e-9 |
| 7.2440 | 0.453 | 7912 | 3e-7 |
| 7.2448 | 0.466 | 9365 | 2e-7 |
| 7.2443 | 0.476 | 10633 | 9e-7 |
| 7.2418 | 0.489 | 12820 | 1e-6 |

- a rises, stops at 7.2448 and falls back while K, Phi and the redshift all keep growing smoothly. K is finite at the fold.
- Four grids give the same curve. At Phi=0.45: a = 7.24355, 7.24353, 7.24351 (112x34, 155x42 and 140x40 points). A coarser grid (104x32) also turns back, at 7.2447, but with xi^2 up to 3e-4 there.
- No long throat: the proper half-width of the star falls slowly (0.86 to 0.66).
- Past the fold I expect a spiral towards a singular core, as in the spherical model below. I followed only the first part of the turn, so in 2D that is CONJECTURE.

Delta=10 does the same: 7.1645 (Phi 0.371, K 6718), 7.16911 (0.408, 1.1e4), 7.1682 (0.420, 1.3e4). xi^2 is 1e-4 to 3e-4 at the turn, so quote 7.169 to three decimals at best. One grid family only.

Delta=8 at 0.95 q_W turns at a=7.2244 (Phi 0.21, K 434, xi^2 6e-8), then runs back to a=7.03 with K=6.9e4 and rising (xi^2 2e-4). That matches the published statement that K blows up for q<q_W.

## Delta=6 is the edge, and it fooled me once

At a=7.38 to 7.45 the slope da/ds was falling and K rising towards 1e4, and extrapolation gave an end at a of 7.46 to 7.51. **That extrapolation was FALSE.** Better grids show the slope bottoming out at a=7.457, K peaking at 1.63e4 near a=7.485, and then the branch going on with K falling: 1.05e4 at a=7.627 and 7440 at a=7.732. xi^2 is about 1e-5 or below up to a=7.64 and is 4e-5 at the end. The run stops there because I stopped it.

The same lesson applies to the folds, which is why I only claim folds that I actually went round.

## Charge above q_W (Delta=8)

The fold at 7.245 goes away with a very small increase in charge.

- 1.02 q_W: no fold up to a=7.549. K peaks at 3373 near a=7.49 and then starts to fall. xi^2 is 3e-5 there, 9e-4 at the last point.
- 1.01 q_W: no fold up to a=7.422, already well past 7.245. K is flattening near 6500 but has not turned, and xi^2 has risen to 1e-3, so the outcome beyond that is **undecided**.
- So the fold at a of about 7.2 is present at 1.00 and gone by 1.02 at most. The charge needed at Delta=8 is slightly **above** the weak gravity charge.
- For comparison, 1709.07880 puts the critical charge for Delta=2 about 0.5 per cent **below** q_W at a=10.

At 1.05 and above K rises and then falls as a grows. K at the last point: 676 (1.05), 194 (1.10), 161 (1.15), 146 (1.20). The lapse at the star keeps falling, and for 1.05 it falls fastest. My near-horizon estimate below suggests that the 1.05 branch may still end, as a long throat near a=10.7. I did not reach that.

## A simple reason for the dividing line (argued, algebra checked by computer)

- For this action a scale-invariant (Lifshitz) charged condensate needs m^2/q^2 = (z-1)/(2z) < 1/2. At q=q_W this means Delta<6.
- For heavier scalars the condition is q/q_W > sqrt(2) sqrt(1-3/Delta): 1.000 at Delta=6, 1.118 at 8, 1.183 at 10, tending to 1.414.
- So a wide, flat condensate can exist at the weak gravity charge for Delta<6 only. A solution at very large a has to look flat in the middle, so for Delta>6 at q_W there is nothing for the branch to turn into.
- This fits the table: 2 and 4 carry on easily, 6 only just, 8 and 10 end. It is an argument about very large a, not a proof, and it does not give the fold amplitude. For Delta=8 at 1.05 and 1.10, below 1.118, it predicts that the horizonless branch ends eventually even though it lasts far beyond 7.245.

## Smallest charge that makes the bare solution unstable, near a_max

q_min/q_W, scalar zero mode on the bare background, with the point-particle limit min of sqrt(-g_tt)/A_t:

| Delta | n=2, a=2.625 | n=4, a=4.8125 | n=8, a=7.5 | n=8, a=7.625 | n=8, a=7.75 |
|---|---|---|---|---|---|
| 2 | 0.842 | 0.803 | 0.798 | 0.778 | 0.756 |
| 3 | 0.894 | 0.862 | 0.859 | 0.842 | 0.825 |
| 4 | 0.915 | 0.884 | 0.882 | 0.865 | 0.848 |
| 6 | 0.930 | 0.898 | 0.896 | 0.876 | 0.856 |
| 8 | 0.935 | 0.900 | 0.899 | 0.876 | 0.854 |
| 10 | 0.936 | 0.900 | 0.898 | 0.875 | 0.851 |
| 12 | 0.937 | 0.899 | 0.898 | 0.873 | 0.848 |
| 16 | 0.937 | 0.898 | 0.896 | 0.870 | 0.843 |
| 20 | 0.937 | 0.896 | 0.894 | 0.868 | 0.840 |
| 30 | not done | 0.894 | 0.892 | 0.864 | 0.835 |
| particle limit | 0.934 | 0.888 | 0.886 | 0.856 | 0.824 |

- Yes, the ratio to q_W stays below one for every Delta tried, and in the point-particle limit. It rises from Delta=2, peaks at Delta of about 6 to 16 and comes down to the particle limit from above, with a gap of about 0.2 to 0.35 divided by Delta.
- The ratio falls as a rises, so at a_max it is lower still. Lowest limits reached: 0.862 (n=2, a=2.72), 0.840 (n=4, a=4.94), 0.813 (n=8, a=7.80). Those last points have xi^2 of 4e-3 to 9e-3, so treat them as rough.
- So q_W is enough to make the bare solution unstable before it ends. **It is not the same as having somewhere static and horizonless to go.** That is where Delta=8 and 10 differ from Delta=2.
- In units of m, q_min falls below m for Delta of about 12 to 16 upwards (n=8). q_W itself is always above m.

**A mismatch in quoted a_max.** The task quotes 8.06 (n=8) and 4.95 (n=4). The table in 1709.07880 has 7.97 and 4.88. My n=4 branch still solves at a=4.9375 (xi^2 5e-3) and n=2 at 2.72 (table: 2.64), both past the table values. My n=8 run stops at 7.80 because the far region needs a better grid, so it does not decide that case.

## What does the ending mean?

**Shown**
- The horizonless hairy branch from the onset has a largest amplitude at Delta=8 and 10, well below the bare one, with K finite there (about 9e3 to 1.1e4).
- An extremal probe hole (q=m) has a potential minimum below zero at the star all along the Delta=8, q=q_W branch, down to -0.019 at the fold. By the criterion used in 1412.1830, a small extremal hole can hover there. The same holds for Delta=6 to a=7.73 (-0.010). For Delta=8 at 1.05 and above, the minimum has gone positive by the end of my runs.

**What the papers say (opened)**
- 1412.1830 ("Hovering Black Holes from Charged Defects") builds extremal hovering holes without charged matter for a above 6.99 at n=8. They grow with a.
- 1604.06465 argues that hovering holes cannot form dynamically without charged matter.
- 1709.07880 says hairy solutions "seem to exist for arbitrarily large values of a" for Delta=2, n=8, q=q_W, shown to a=10, and that "other values of n and Delta have similar conclusions" without showing them. My Delta=2 and 4 runs agree with it. My Delta=8 and 10 runs do not. It also says a small hole below the weak gravity bound cannot have smooth scalar hair, and that hovering holes might be possible for q<q_W near the amplitude where the static solution becomes singular.

**Argued only**
- The hovering holes exist at a=7.245, where the Delta=8 branch stops, so there is a static solution with a horizon at larger a.
- Near the horizon of an extremal spherical hole of radius r, the scalar is unstable if [m^2 - q^2(1+3r^2)/(1+6r^2)] r^2/(1+6r^2) < -1/4. With hole sizes read off the published entropy curve, the bare hovering hole at Delta=8, q=q_W is unstable for a of about 7.07 to 8.99 and stable above. For Delta=10 the window is 7.05 to 8.17, for Delta=7 it is 7.08 to 10.06, and for Delta=6 it does not close in the range covered.
- Inside the window an extremal hole with regular hair needs a positive near-horizon mass squared, meaning r > 1/sqrt(Delta-6), so a>9.67 at Delta=8. That lies outside the window. Extremal holes with regular hair therefore look unavailable, leaving a hairy hole that is not extremal.
- Spherical model (same theory, global AdS, 1D): at q=q_W the star branch folds for every Delta tried (Delta=8 at mu=1.0463), then spirals to a singular core. Hairy black holes that are not extremal do exist beyond that fold (radius 0.05 at mu=1.196, 0.1 at 1.107). The local star is the same object as in 2D: at the same scalar value K is 2900 against 2800. But the model also folds at Delta=2 to 6, where 2D does not, so it cannot stand in for 2D.

**My reading (CONJECTURE).** The fold does not by itself expose a singularity. The likely next step past a=7.245 is collapse to a small hovering black hole, with hair up to a of about 9 and possibly bare above that. If so, censorship can survive for heavy scalars at q_W, but by making a horizon and not by a smooth star. Nothing here is a time evolution, so I have not shown that this happens.

**Tried and failed.** I tried to build the 2D hovering hole directly, bare and hairy. The solver stalled before the horizon became extremal, so I have no 2D hovering hole of my own.

## Limits

- 2D hair only for n=8. n=2 and 4 were done for the bare solution only.
- Only the branch connected to the onset. In the spherical model Delta=2 and 4 have a second branch at large mu, so a separate 2D branch is possible. The scaling argument makes one unlikely at large a for Delta>6 at q_W, but does not exclude it.
- No stability test of the hairy solutions, and no time evolution.
- Hole sizes were read off a published figure, not computed.
- The Delta=10 fold and the Delta=6 continuation each rest mainly on one family of grids.
- No literature search was done beyond the papers named, so I make no claim about who has seen this before.

## What would settle it

1. A time evolution at Delta=8, q=q_W, ramping a slowly past 7.245.
2. A 2D hovering hairy hole at Delta=8 for a between 7.25 and 9.
3. A second, independent code for the Delta=8 fold.

## Files

`hair.py`, `cont.py`, `g3.py`, `fd2.py` (hair solver), `bare.py`, `qm2.py` (bare branch and q_min), `eqcheck.py`, `ident.py` (checks), `toy*.py` (spherical model), `hov.py` (failed hovering hole). Logs: `r8b`, `v8lo`, `v8hi`, `v8lo2` (Delta=8 fold), `g10_1` (10), `r6b`, `r6c` (6), `r2` (2), `r4` (4), `g_D8_r0.95_n8`, `w1.01`, `w1.01b`, `w1.02`, `r8_105`, `r8_11b`, `g8_1.15`, `r8_12b`.
