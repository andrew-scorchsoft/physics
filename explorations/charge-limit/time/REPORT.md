# Could a time evolution settle what happens past the end of the smooth solutions?

27 December 2026. One agent, no referee, no specialist check. Labels: PROVED, NUMERICAL, ARGUED, CONJECTURE, KNOWN. "Core-hours" are estimates unless marked measured.

Setting: AdS4, charged scalar with Delta = 8 at the weak gravity charge q = 8, edge potential a(1+r^2)^(-4). The smooth static family is said to end in a fold at a = 7.245. That result is being repeated by someone else, and this report does not assume it holds.

## Short answer

- **Has anyone done it? We found no example.** The 2017 evolution had no charged matter and used only the 1/r field. Its authors say in print that the version with a charged scalar had not been done.
- **The 2017 method can't be reused as it stands.** The star bends light so strongly that the light rays used as grid lines cross inside it. NUMERICAL, two separate equations agree, tested below.
- **What could settle it:** a 2+1 dimensional evolution on ordinary time slices, starting from a static star and pushing a to about 7.4 or more. The computer time looks affordable (tens to a few hundred core-hours). Writing a correct, stable code is the hard part.
- **What to do first:** find the growing mode of the static star (option d). It is cheap, tests the claim itself, and is the linear half of the evolution code.
- **Chance that we get a convincing answer on whether a horizon forms: about 10 to 15 per cent.** Judgement, not a calculation.

## Part 1. Has anyone done it?

### Closest papers

| Paper | How read | What it has | What the claim would add |
|---|---|---|---|
| 1702.05490, Crisford and Santos | Method, results and supplement | The only evolution of this kind of system we found. Einstein-Maxwell, no scalar, n = 1 (1/r) field only | Charged scalar, fast-fading field, a fold |
| Crisford's Cambridge thesis (2019) | Numerics chapters, chapter 6 and 7 passages, word search | Same evolution in more detail, and static solutions with the scalar | As above |
| 1709.07880, Crisford, Horowitz and Santos | Passages on evolution, plus the earlier reading | Static solutions with the scalar. Shown for Delta = 2; "other values of n and Delta have similar conclusions" | A heavy case where the static family ends |
| 1901.11096, Horowitz and Santos | Word search, plus the earlier reading | Static follow-up with other matter. Delta = 2 and 4 only. Quotes the 2017 evolution, adds none | Heavy case |
| 1412.1830, Horowitz, Iqbal, Santos and Way | Word search, plus the earlier reading | Static hovering holes with no scalar | Whether one forms |
| 1604.06465, Horowitz, Santos and Way | Passages on evolution | Static. Says a small ramp past the maximum should not settle, and that they "stopped short" of evolving it | The case with charged matter |
| 1805.06469, Crisford, Horowitz and Santos | Word search | Vacuum version with a rotating edge. Static or stationary only | Not the same system |
| 1606.00830, Arias, Mas and Serantes | Passages | Closest in spirit: charged massless scalar in global AdS4, spherical. The squared frequency of the lowest mode changes sign at the maximum of the mass, and a pushed soliton "collapses to a hairy black hole" | No edge field, no planar horizon, massless |
| 1601.01384, Bosch, Green and Lehner | Passages | Spherical evolution of an unstable charged AdS4 hole to a hairy one | Starts with a hole |
| 2407.00151, charged static AdS binaries (2024) | Passages | Static holes held apart by an edge potential. Reads stability off the DeTurck operator | No scalar, no evolution |
| 2612.08194 (this month) | Word search | Charged boson stars in global AdS. Says its result is "not a demonstration of dynamical stability" | No edge field, no evolution |
| 2008.02513, 2207.11703, 2401.07866 | Word search | Variants of the 2017 static work. No evolution found | Heavy case |

**The authors say it's open.**
- 1709.07880: "we have not yet done the complete time dependent evolution (analogous to [9]), and there is value in doing so."
- The thesis: "the time dependent numerics are challenging". It adds that the n = 1 case was used because it was "numerically simpler", and that a full evolution is needed to know whether hovering holes form.
- The thesis also reports trying the vacuum version at zero temperature and being unable to run it for long enough.

**Verdict on the claim.** We found no earlier example of a fold for heavy scalars, or of an evolution with a charged scalar and an edge field. The search below was wide but mostly by title and abstract. The idea that stability changes at a turning point is KNOWN (1606.00830 shows it for a cousin of this system).

**Wording to fix.** "Don't guarantee" is right only for the branch joined to the onset. A separate smooth branch is not ruled out. "Fast-fading" has only been tested at n = 8. And the fold means nothing for the real problem if the star becomes unstable before it, which nobody has checked.

### The 2017 method

- Ingoing light rays from the edge as grid lines, spectral methods, axisymmetry. At each edge point the ray's angle is chosen so that, in empty AdS, the rays cover the edge and the whole Poincare horizon.
- Grid: 30 by 40 points, checked at 25 and 35. Fourth-order Runge-Kutta. A filter every few steps. Runs to v = 7.5, one past 10.
- No cost is stated. At that size it is small.
- Curvature grew as a power of time, not to infinity in finite time.

### Other evolutions, for method and size

- **2011.12970:** Cauchy evolution of global AdS4 in generalised harmonic form, no symmetry, 325 points in each direction, massless scalar. It warns that ingoing light-ray coordinates fail when rays cross, "whenever there is a strong localized perturbation". That is our situation.
- **2001.05476:** the same method in five dimensions with a flat edge, base grid 33 by 385 by 385 plus four finer levels. No core-hours given.
- **1201.2132:** the same method in 2+1 dimensions, AdS5. It never evolves a regular centre: the black hole is there from the start and is cut out.
- **gr-qc/0301127:** collapse of a star in axisymmetry with light cones from its centre. It shows such cones can work, but it has no AdS edge.

### What was searched

- INSPIRE citation lists: 1702.05490 (104), 1709.07880 (146), 1412.1830 (49), 1604.06465 (97), 1805.06469 (14), 1901.11096 (62), 2008.02513 (12). That is 286 different records. All titles since June 2023 were read, and all titles citing 1412.1830 or 1805.06469. The rest were filtered by keyword, with lists from two earlier searches (806 records).
- 28 INSPIRE and 12 arXiv searches: hovering holes, charged defects and impurities, localised holographic superconductors, boson stars in AdS, turning points, characteristic and harmonic evolution, collapse with a planar horizon. Newest first, up to this month.
- Zenodo (4 phrases, with a control search that worked) and GitHub (6): nothing relevant.
- Six web searches.
- **Weak spots:** a 2026 thesis, "Numerical Adventures in Black Hole Spacetimes", was seen as an abstract only. It covers long AdS evolutions but the abstract names no edge field. Most citing papers were judged by title. The review 2201.08380's citation list was not gone through again.

## Part 2. What is feasible

### What the star is like (NUMERICAL, from the saved fold solution)

- Peak curvature scalar about 9e3, so a length scale of about 0.1. Scalar half-width along the axis 0.35.
- Clocks at the centre run about ten times slower than at the edge (lapse 0.095), so the star reacts slowly in edge time. A small mass nudged from the point where clocks run slowest would swing back in about 15 units.
- The saved coordinates are badly stretched there: one step across the star covers about four times the real length of one step along it. A new code should not inherit them.
- A small hole of radius 0.05 needs a spacing near 0.005.

### Test 1: do the light rays cross? Yes, and it rules out the 2017 scheme here

Method: light rays in a static solution are shortest paths of a simpler "optical" geometry. I launched rays from the edge as the 2017 scheme does, with its angle constant c from 0.02 to 1000. I then checked with a separate focusing equation along the axis. In empty AdS neither gives a crossing, as expected.

| Solution | a | first crossing on the axis, Z (rays) | (focusing equation) |
|---|---|---|---|
| no scalar | 7.25 | none | none |
| star, Delta 8 | 7.025 | 4.5 to 5.1 | 4.6 to 5.1 |
| star, Delta 8 | 7.159 | 2.18 to 2.19 | 2.17 to 2.19 |
| star at the fold | 7.2445 | 1.93 | 1.93 |
| star, past the fold | 7.225 | 1.91 | 1.91 |
| star, Delta 2 | 8.28 | 2.58 to 2.72 | 2.62 to 2.72 |

- The star sits at Z = 1.87, so at the fold the rays cross in its core.
- **No launch angle helps.** The most spread-out choice, all rays from one edge point, still crosses. By the standard comparison theorem for this equation, any smooth family of rays from the edge that starts less spread out crosses sooner (ARGUED).
- It also happens at Delta = 2, the case in the 2017 paper. So the published scheme can't reach even the accepted smooth end state. It should still work with no scalar at n = 8.
- Both checks use the same saved solutions, so an error in those would carry over.

**A variant survives.** Light cones sent out from the centre of the star did not cross in any of the four solutions tried (81 rays each, to t = 14). The centre matters: from a point off to one side of the star (a = 7.159, Z = 2.22), rays did cross. Only 6 or 7 of the 81 rays reach the edge by then, and nobody we found has combined such cones with an AdS edge.

### Test 2: evolving the scalar on a fixed background

Fourth-order differences, one core, unoptimised Python.

- **Exact solution in AdS, Delta = 8.** Errors at t = 6: 0.68 then 0.24 on 60x12 and 120x24. These grids are too coarse. An earlier form of the equations gave 0.51, 0.13 and 0.010 up to 240x48, so it approaches fourth order.
- **Holding the star's own scalar still on the fold background.** It should not move. Drift at t = 6: 0.017, 0.0063, 0.0025 on 60x24, 90x36, 120x48. Order about 2.5 to 3. With a 1 per cent kick it stayed within 0.026 to t = 60 at 90x36, with no blow-up.
- **Measured cost:** 3 to 5 ms per step for one field.
- **Two lessons.** Dividing out the z^8 fall-off made the edge unstable at once; evolving the scalar itself is stable, so z^8 isn't an obstacle. And polar coordinates centred on the edge force steps about ten times too small (0.001), so the grid should be centred on the star.

This tests neither gravity nor the edge conditions on the metric, which are the hard parts.

### The options

| Option | Grid and step | Core-hours | What it could show | What it couldn't | Main way it could fool us |
|---|---|---|---|---|---|
| (a) Light rays from the edge, as in 2017 | About 60x120 spectral | 5 to 50 if it worked | The early ramp, before the scalar builds up | Anything once the star forms. **Ruled out by test 1** | The filter hides a ray crossing |
| (a2) Light cones from the star's centre | About 400x60 | 10 to 100, very uncertain | Slowing of clocks as a hole forms | The horizon itself, and anything after | A freeze from slow clocks read as a horizon. Edge condition is untried |
| (b) Ordinary time slices, full ramp from empty AdS | 300x100 to 600x240, centred on the star. Step 0.005 to 0.01, T of 200 or more | 30 to 500 for three grids | The whole question | Very late times | A slow ramp stalls near the fold, where grid error acts like extra a |
| (c) As (b), but start from a static star | Same, T of 50 to 150 | 20 to 100 for three grids, one set-up. Four or five set-ups needed | Collapse, or none, past the fold | Whether the ramp from empty space gets there, unless the stable branch is shown to be stable | Grid error picks the direction. Fix: use a = 7.4 or more, and kicks of both signs |
| (d) Growing modes only | 112x34 and 155x42, 12 fields | 2 to 7 | Which branch is unstable, how fast, which way | The end state | Coordinate ripples that look like modes |
| (e) Sharper static energies | Existing solvers, three grids, 40 to 100 solutions | 1 to 5 | Whether a small hairy hole lies below the star | That one forms | Star and holes on different grids. Small, cold holes are the roughest |

**Where the numbers come from**
- (d): one static solve at the fold took 16 s and 0.8 GB on one core (measured, 155x42, 7 fields). Twelve fields scale that to about 80 s and 2.3 GB. Allow 100 to 300 solves.
- (b), (c): 3e4 points, 1e4 to 2e4 steps, four stages, 5 microseconds per point per stage in compiled code (assumed, not measured) gives 2 to 4 core-hours. The 600x240 grid at 5e4 steps gives about 40. Memory is under 1 GB.
- Edge time needed: the spherical model collapsed by t = 31 after a tiny kick. Close to the fold it takes longer, which is why the target should be well past it.

**On (b) and (c).** Generalised harmonic form fits best. The static solver already uses the matching gauge (Einstein-DeTurck), so its solutions are at rest in that system. BSSN would throw that away. The dangers are known ones: the edge gauge has to be chosen right (2011.12970 says so), constraint errors can grow, and the axis meets the edge at a corner.

**On (e).** The numbers in hand put the smallest hairy holes about 1e-4 below the star, with an error of the same size.
- Follow one path in which both are reached from the same scalar-free solution. The heat term T dS is only about 1e-3 in total, so 1 per cent accuracy there is enough. The harder part is the term in a.
- If every hairy hole lies above the star by more than 5e-5, a very slow ramp just past the fold can't settle to a known hole (ARGUED, since energy can only leave through the Poincare horizon). That would be a striking result.
- If some lie below, collapse is allowed and nothing more. Pushing a well past the fold adds energy, so (e) can't rule out collapse there.

## Part 3. Recommendation

**Do (d) first.** Look for modes growing as e^(kt), with k real, along the smooth branch, across the fold and onto the second branch.
1. Set up all 12 perturbations (7 static ones, plus time-radius, time-angle, two vector and one phase component) in the harmonic gauge.
2. Test it on the scalar-free solution, where the onset of the scalar is already known.
3. Reject any mode that breaks the constraints.

What it would mean:
- **Stable up to the fold, one growing mode after:** the claim is firmer, and we know the kick and the time needed for (c).
- **Unstable before the fold:** the claim changes, because the smooth solutions would stop being end states earlier.
- **Kill:** if no version passes the scalar-free test after a fair try, stop. The evolution code would fail for the same reason.

Run (e) alongside it if a core is free. It uses code that exists. Then go to (c) only if (d) works.

**Gates for (c), in order.** Empty AdS stays empty. The scalar-free solution at a = 6 stays put. The stable star at a = 7.2 stays put to t = 100. A Delta = 2 star, pushed from a = 8 to 9, settles to the known static one. Stop at the first failure we can't explain.

**What would settle it (at Delta = 8, n = 8)**
- **A horizon forms:** starting from the stable star, a is raised to about 7.4 to 7.8. A trapped surface appears on three grids, curvature outside it stays bounded and converges, and the outside settles to a static hovering hole of matching size and charge. The control at 1.1 times the charge must stay smooth.
- **No horizon forms:** curvature visible from the edge keeps growing, on three grids, with no trapped surface, by a factor of 100 or more and with a steady growth law. This is strong evidence, not proof.

**What would leave it open**
- The star just oscillates or drifts until the run ends.
- Curvature grows but the grids disagree. The spherical study 1606.00830 needed 131,000 points in one dimension to follow its spikiest collapse.
- The answer changes with ramp speed or kick.
- A new smooth branch appears past the fold. That would settle the question the other way: no horizon needed.

**Honest odds (judgement)**

| Step | Chance |
|---|---|
| (d) gives a trustworthy answer | 60 to 65 per cent |
| (e) reaches 1e-5 | about 50 per cent |
| Evolution code passes all the gates | 20 to 25 per cent |
| We settle whether a horizon forms | 10 to 15 per cent |

The full thing is close to "not feasible for us", because of the code and not the computer time. (d) and (e) are feasible, and worth doing even if we never get further. Neither settles censorship. Nothing here meets the project's bar.

## Not done
- No gravity was evolved, and no growing modes were computed.
- The compiled-code speed is assumed.
- The ray test used static solutions from one solver.
- No second agent has checked any of this.

## Files
In `code/`: `rays.py`, `thr.py` (ray crossing), `jacobi.py` (separate check), `star_src3.py` (cones from the centre), `wave.py`, `star_evo.py` (scalar tests), `tjac.py` (solve timing). In `lit/`: search scripts and lists.
