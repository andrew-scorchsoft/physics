# Is the near-miss with the weak gravity charge meaningful?

27 December 2026. Units of arXiv:1709.07880: L = 1, weak gravity charge q_W = Delta (AdS4). Labels: KNOWN (source opened), NUMERICAL (my code), ARGUED, CONJECTURE, FALSE. Nobody has checked my own numbers beyond the comparisons stated.

## Plain summary

- **The closeness probably has a reason, but not an exact one.** q = Delta is the charge at which two particles' electric push cancels their gravity. Several different "critical charges" of charged stars all collapse onto that line for heavy particles. Miss it by a per cent or so at moderate Delta and you're seeing the leftover, not a new constant.
- **A sister problem does the same thing, including the sign change.** Charged stars in AdS5 have a critical charge within about 1% of the weak gravity charge for every Delta from about 2.75 to at least 17, and it crosses from above to below near Delta = 3.2.
- **It isn't yet shown that our six numbers have this cause.** That needs heavier runs. The present trend (still growing at Delta = 8) doesn't yet support it.
- **"Just above" doesn't mean naked singularities,** and "just below" doesn't prove there are none.

## 1. Near-coincidences elsewhere

| Case | How close | What settled it | Shape of the correction |
|---|---|---|---|
| Type I / type II superconductors (1311.5624, eqs. kappa_ast) | Four critical values, all exactly 1/sqrt2 at T_c. Below it: 1+0.951t, 1+0.093t, 1-0.027t, 1-0.407t times 1/sqrt2, t = 1-T/T_c | At 1/sqrt2 vortices exert no force on each other, so all states have equal energy. Any small extra effect splits the values | Linear in t, **both signs**. KNOWN |
| Kagome lattice percolation (cond-mat/0602431; table in 1401.7847) | Wu's conjecture 0.5244297 against 0.524404999173(3): 0.0047% | High-precision numerics. The conjecture is the first of a series: 0.5244297, 0.5244067, 0.5244052, 0.5244050... | Right method, lowest order. KNOWN |
| Spin glass, Nishimori point (0902.4153, introduction) | Conjecture 0.889972 against 0.89081(7): 0.09% | Numerics, then a better version using clusters of sites gave 0.89079(6) | Duality used on one bond, improved with more. KNOWN, not proved |
| Electron magnetism g/2 (2209.13084) | 1.00115965218059(13): 0.12% from 1 | Exactly 1 without photon corrections; rest is a series in alpha/pi | Exact limit plus small coupling. KNOWN |
| AdS5 charged stars, massless scalar (1112.4447, summary) | Published as "a numerical coincidence for which we do not have an explanation" at e^2 = 32/3 | See section 2a: the two values differ by 0.64% in charge | 1 + c/Delta at large Delta. NUMERICAL |

Coincidences thought accidental, or not explained:
- Proton/electron mass ratio and 6 pi^5: 1836.15267 against 1836.1181, 0.002% apart. Killed by better measurement. 1603.00299 counts a 1.2% chance of matching any given five-digit number with a formula that simple. KNOWN.
- Koide's lepton mass formula (hep-ph/0506247): predicts 1776.97 MeV for the tau, measured then as 1776.99 +0.29 -0.26. No accepted reason. Unsettled, not shown accidental.

## 2. Closest relatives

### (a) Charged stars: a REAL link (same field equations, different boundary)

KNOWN:
- Flat space, 2303.04066 and 2307.13071: stars exist for q above critical, up to 0.739/0.7071 = 1.045 times (2307.13071: 0.73995, so 1.046). They are unbound, and total charge never exceeds total mass.
- 1112.3979 (AdS4, Delta = 2): critical q^2 = 1.259, so 1.122 times q_W.
- 1301.2452 (AdS5): e^2 = 1.3575, 2.3696, 2.6529 for m^2 = -3, 0, 1. No comparison with the weak gravity charge is made there.
- 0804.1882: bound on compact charged spheres, sqrt M <= sqrt R/3 + sqrt(R/9 + Q^2/3R), reached by thin shells. It assumes Q < M. It limits size, not particle charge: resemblance only.

NUMERICAL (mine; stard.py, heavy.py). The star's critical charge is where its main and second branches merge.

| Delta | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 10 | 14 |
|---|---|---|---|---|---|---|---|---|---|
| AdS4, q/q_W | 1.1220 | 1.0563 | 1.0335 | 1.0229 | 1.0169 | 1.0133 | 1.0108 | 1.0078 | 1.0050 |
| AdS5, q/q_W | 1.0425 (at 2.1) | 1.0028 | 0.9936 | 0.9911 | 0.9906 | 0.9907 | 0.9911 | 0.9921 | 0.9937 |

- Checks: AdS4 Delta = 2 gives the published 1.122. My three AdS5 ratios reproduce 1301.2452's values as 1.3576, 2.3696, 2.6526, taking its weak gravity value as 0.15 Delta^2. That 0.15 fits their numbers (one constant, three matches); I didn't derive it from their printed action.
- So 1112.4447's coincidence at 32/3 (= 10.667) is a near-miss: I get e^2 = 10.53. Their plotted curves nearest to it are e = 3.2 and 3.29, which bracket both 3.245 and 3.266. I did not do a full search for an earlier correction.
- Heavy limit: (ratio-1) x Delta is 0.075 to 0.069 in AdS4 (Delta 11 to 14) and -0.082 to -0.092 in AdS5 (11 to 17). Central field x sqrt(Delta) levels off at about 1.6 and 1.8. So ratio = 1 + c/Delta, with c roughly +0.05 and -0.11 (rough extrapolation).
- ARGUED reason: heavy stars become extremal charged dust, for which push and pull cancel exactly at q = m. What is left is the pull of AdS and the scalar's own spread, both of relative size 1/Delta in a star of size Delta^(-1/2).

### (b) Higher-derivative corrections to extremal black holes: resemblance only
KNOWN: hep-th/0606100 (abstract) and 1801.08546 (section on the WGC): the ratio "asymptotes to unity from above" for growing mass. The shape (exact limit plus a small signed term) is the same. But the small parameter comes from new terms in the action, and there are none here.

### (c) Two-particle binding in AdS: REAL link (small-star limit of the same equations), but not the cause
From table 1 of 2211.04477, photon and graviton terms cancel in AdS4 at q^2/Delta^2 = (4 Delta - 6)/(4 Delta - 3). My separate calculation of the frequency shift agrees at every Delta tried from 2 to 200. In units of Delta: 0.632 (2), 0.877 (4), 0.926 (6), 0.947 (8), tending to 1 - 3/(8 Delta). In AdS5: (Delta-2)/(Delta-1). It never crosses 1, so it does not explain the sign change. At q = Delta exactly, the pair already repels.

### (d) Overcharging and collapse: resemblance only
KNOWN: gr-qc/9808043 found a test particle could overcharge a near-extremal hole if back-reaction is ignored. 1707.05862 proved the second-order terms prevent it, given the null energy condition. 2402.10190 built families crossing the extremal threshold with no naked singularity. The lesson carries over (don't trust the last fraction of a per cent before all effects are in). The maths doesn't.

### (e) Atoms: resemblance only
KNOWN: a two-electron atom needs nuclear charge above 0.91102822 (1507.08033), 9% below 1, with no small parameter. The heavy-nucleus threshold is about 170 (2301.02553) against 137 for a point charge. The mechanism for pair creation is related to the near-horizon test, but the equation is not ours.

### (f) Localised sources: REAL link (same problem)
Already covered in the repository's searches. Nothing further found.

## 3. The sign change near 5 to 6

No formula was fitted. Straight-line interpolation between Delta = 5 and 6 gives a crossing near 5.5, uncertain by perhaps 0.2. Counting numbers of the form (a + b sqrt c)/d with small integers gives 49 between 5 and 6, so about 20 would match by chance. **3 + sqrt6 = 5.449 is only interesting because it was known beforehand,** not because it fits.

Ideas, best first:

1. **Shared heavy limit** (CONJECTURE). The peak is 1 + c/Delta plus smaller terms; the crossing has no special meaning. *Predicts:* (peak-1) x Delta levels off, the peak returns towards 1, and the largest scalar x sqrt(Delta) is constant. *Kill:* one run at Delta = 12 and one at 16. If the peak exceeds about 1.01 and is still rising, it's dead. *Today:* (peak-1) x Delta is 0.011, 0.015, 0.024 to 0.040 at 6, 7, 8. Still growing, so not supported yet. The scalar scaling can be checked with existing files.
2. **The large flat black hole takes over at 5.449** (CONJECTURE). *Predicts:* the peak moves to ever larger amplitude as Delta nears 5.449 from below, and above it the curve stops turning over and heads for the flat value: 1.041 at 6, 1.097 at 7, 1.139 at 8. *Kill:* at Delta = 6, q = 1.02 Delta, push the amplitude up. If smooth solutions carry on with no throat, it's dead. *Today:* measured excesses are 0.2 to 0.5%, not 4 to 14%, so it fails as a size, unless runs stopped early or ended in throats.
3. **A trapped star reaching its own merger** (CONJECTURE). *Predicts:* local mass, charge and central field at the fold match a global star's. *Kill:* compare those from saved data. *Today:* weak. The global star's value is above 1 at every Delta, and ours is below 1 for Delta up to 5.
4. **Profile effect** (CONJECTURE). The peak depends on the source's shape and the best peak isn't a universal number. *Predicts:* the crossing Delta moves with the profile. *Kill:* find the crossing for two very different profiles. If it agrees to 0.05, it's dead. If the spread is as large as the gap, no universal reason is needed.
5. **Exactness needs supersymmetry** (CONJECTURE). *Predicts:* adding the right partner fields makes the peak exactly 1. *Kill:* repeat in one supersymmetric truncation. Expensive. Support is only by analogy: 2211.04477 finds binding vanishes exactly for BPS particles.

A clean way to tell 1 from 2: the same problem in AdS5. There the flat-hole line crosses at 6 + 3 sqrt3 = 11.2 (my arithmetic), while the star line crosses at 3.2.

## 4. Meaning for cosmic censorship and weak gravity

- **(i) Exactly or comfortably?** It matters. The bound says "at least", so equality is allowed. 1610.01533 (section 2) proposes that equality holds only for BPS states in supersymmetric theories. Our model isn't supersymmetric, so on that view real particles sit strictly above the line, though by no stated amount. An excess of 0.2 to 0.5% wouldn't contradict that version. It would contradict "exactly q_W is sufficient".
- **(ii) Which AdS bound?** Not agreed: see the repository's PRIOR-WORK-HEAVY. The flat-hole version (0901.1160, 2503.05862) asks for up to sqrt2 times more, so for Delta of 6 and over a particle that meets that version is above every peak measured. The binding version (2211.04477) asks for less than q = Delta.
- **(iii) No smooth static solution = naked singularity?** Not by itself. 1709.07880 (final section) says its case is "based on the structure of the space of static solutions" and "we have not yet done the complete time dependent evolution". 1702.05490 did evolve one case without a scalar: below the static limit it settled, above it curvature kept growing. That supports the link there, with growth over endless time, not a sudden singularity. 1709.07880 also says hovering black holes could hide things even below q_W. A smooth star ending in a long throat, or a jump to another smooth branch, is not a naked singularity.

**What the two sides would mean.**
- Peak below 1 (Delta 2 to 5): within this set-up, a particle meeting the bound is safe, with a margin of 0.2 to 1.3%. The bound is sufficient but not exactly necessary. It doesn't prove censorship: nature needn't contain that particle, and other set-ups aren't covered.
- Peak above 1 (Delta 6 to 8): a particle sitting exactly on the bound isn't enough to keep static solutions smooth. That's evidence against the exact match, and only a possible route to a naked singularity.
- Whether the gap is real matters more than its size. An inequality that fails by 0.2% still fails.

## Limits
- "Best peaks found" are lower limits on the true maximum. The published curves disagree with one another by up to 0.4%, similar to the gaps. The signs at 5, 6 and 7 need error bars from two codes.
- Papers were read in the sections named, not in full. Jetzer and van der Bij (1989), Wu (1979) and Lenz (1951) were not opened: they are quoted through later papers.
- Not checked: whether anyone has already published the AdS5 crossing.
