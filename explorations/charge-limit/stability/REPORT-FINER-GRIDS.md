# Finer grids, and what the stability test can't rule out

28 December 2026. Same agent as REPORT.md. [A referee](referee/REPORT.md) has since checked it. Two runs were lost to memory limits and not redone.

**Verdict**
- **NUMERICAL:** I found no instability with a real growth rate before the turns or throats. That includes Delta 2 at 0.985 q_W for a = 9.8 to 12, m = 0, 1, 2.
- **Still open numerically:** oscillating growth (complex growth rates). My test for it failed. Only my argument T1, which nobody has refereed, excludes it.
- The paper can say "we found no real growing mode, and no zero crossing of the static operator, at the solutions we sampled". It shouldn't say "linearly stable" without qualification.

**1. Delta 2, 0.985 q_W (NUMERICAL)**

Lowest static eigenvalue for m = 0 / 1 / 2. All signs are positive.

| a | First method, 100x36 | First method, 140x48 |
|---|---|---|
| 9.53 | .249/.343/.396 | .246/.331/.375 |
| 10.0 | .257/.341/.393 | .254/.329/.373 |
| 10.58 | .268/.339/.390 | .264/.328/.370 |
| 11.49 | .278/.337/.385 | .272/.325/.366 |
| 12.10 | .282/.335/.382 | .276/.324/.364 |

| a | Second method, 36 angles | Second method, 48 angles |
|---|---|---|
| 9.8 | .287/.416/.502 | .280/.400/.477 |
| 11 | .319/.412/.493 | lost |
| 12 | .333/.410/.440 | lost |

- The two methods normalise eigenvalues differently, so compare signs and trends between them, not values.
- A scan at a = 9.8 with real growth rate G = 0.003, 0.1 and 3 showed no sign change for m = 0, 1, 2.
- dQ/domega stays between 3.2 and 3.4.

**2. Delta 8 at q_W (NUMERICAL)**
- The second method is clean for m = 0, 1, 2 on two grids at a = 7.230, 7.238, 7.244 and 7.2447. It's also clean at 7.117 on one grid.
- The first method at 7.2447 is clean for m = 0, 1, 2.
- 7.2447 is the last point I tested before the turn, not 7.247. The stored solutions labelled up to 7.2467 re-solve to about 7.2447 on my grids.
- dQ/domega rises from 2.0 to 10–12 there, as expected close to a turn.
- Just past the turn, at a = 7.2219, there is one real growing mode.

**3. Delta 8 at 1.02 q_W (NUMERICAL, one grid)**
- a = 9.6734 has positive signs for m = 0 and 1, but the lowest m = 0 value is only 0.0041.
- Across a = 9.354, 9.587, 9.650 and 9.673 it falls as .353, .101, .031, .004, along with the lapse. That is marginal, so I claim no safety margin at the throat end.
- m = 2 is tested only up to a = 9.354.

**What "no sign change of the static operator" can and can't rule out**
- **Can:** an odd number of real modes crossing zero between sampled solutions. Eigenvalues well above zero make a missed pair unlikely, except near the 1.02 q_W throat.
- **Pairs of oscillations colliding:** the sign test can't see them. T1 (ARGUED) says growth rates must be real. It needs a scalar that is nonzero everywhere and modes that die off at the horizon.
- **Modes from the continuum:** its edge is at G = 0, so one could emerge there without a clear static zero. The real-G scans test this only at a few solutions, and not for growth slower than about 0.003.
- **Not covered at all:** power-law growth, horizon (Aretakis-type) growth and nonlinear instability.

**The failed complex test**
- At a = 9.8 (26 angles, m = 0) the full operator shows many complex roots with positive real part, and no real ones.
- Empty AdS, which is stable, shows the same kind on the same grid, and they move when the grid changes. So the method makes false complex roots.
- About half of the a = 9.8 roots match an AdS root to within 0.003. The rest are 0.01 to 0.07 away, no closer than the spacing between roots, so I can't identify them. A physical mode could hide there.
- None match my separate gauge operator either, which I couldn't explain (the referee did: the gauge part of these equations really does grow round the star, and small grid errors split gauge and constraint modes that share a frequency). It also leaves "gauge modes enter twice, so they don't affect the sign" as an argument I haven't confirmed numerically.
- I briefly logged these roots as "pure gauge". That was wrong, and it's marked FALSE in REPORT.md.

**Other caveats**
- Some solutions I converted for the second method had Einstein-equation errors up to 0.1–0.3 near the axis. Re-solving cut that to 0.008–0.065 for the Delta 2 cases. For Delta 8 at a = 7.244 and 7.2447 it made things worse, so I used the unpolished versions, with errors up to 0.02–1.1 in the innermost row.

**Best next step:** referee T1, and find a complex-growth method that gives a clean result on empty AdS first.
