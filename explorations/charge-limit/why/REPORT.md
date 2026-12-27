# Which condition decides whether a charged field keeps a strongly driven spacetime smooth?

27 December 2026. One agent. No specialist and no second agent has checked any of this. Labels: PROVED, NUMERICAL, ARGUED, CONJECTURE, FALSE, KNOWN. Conventions of arXiv 1709.07880, L = 1.

## Short answer

Two different conditions matter, at two different strengths of driving.

1. **Moderate driving makes a small charged lump.** It needs q above roughly Delta. There is a reason, below, but it is only sharp for heavy fields. For light ones the match with weak gravity is close and not exact.
2. **Very strong driving makes a wide, nearly uniform middle.** It needs q^2 > 2 Delta(Delta-3) + 3 (condition 2). We found no case where condition 3 alone is enough.

So carrying on for ever needs the larger of the two (CONJECTURE). Below Delta = 5.45 that is about q_W. Above it, q_W is too small. This does not meet the project's bar: it is a partial explanation, not a proof.

## The four conditions, rederived

- **1.** KNOWN (1709.07880, III.6). Small extremal holes have mu = 1 and the lowest mode has energy Delta.
- **2.** KNOWN (0901.1160, eq. 15). Flat extremal hole: mu^2 = 3 r_h^2, AdS2 radius squared 1/6, effective mass squared (m^2 - q^2/2)/6 < -1/4.
- **3.** KNOWN type of solution, constants rederived here. Constant-scalar solution with time scaling z: 2 m^2/q^2 = 1 - 1/z, l^2 = (z+1)(z+2)/6, Phi^2 = 6z/(q^2 (z+1)(z+2)). It solves the equations to rounding error. z goes to infinity at q^2 = 2 m^2.
- **4.** KNOWN numerically from 1709.07880. It says a condensate starts. It does not say where it ends up.

## Question 1: very large a

**How regions join (ARGUED).** Each patch at radius r is a flat system with mu = a p(r). If it condenses, its deep region is the scaling solution of condition 3, carrying no flux. Its clock rate goes as mu^(1-z). The amplitude a then only rescales time, so what is left is one problem with no a in it: the scaling solution with clock-rate source p(r)^(1-z). Two separate things must exist:

- (a) a flat wall from the scaling solution to the edge with no scalar source;
- (b) a smooth core for that a-independent problem.

If either fails, there is no smooth horizonless solution of this type at large a.

**Test of (a), one-dimensional, seconds (NUMERICAL, one method).** The scaling solution always has exactly two growing directions, so a wall can exist at isolated points and need not. Every wall found obeys 3M = 4 Q mu, which was not imposed.

| Delta | sqrt(2m^2) | q_flat (condition 2) | sourceless wall found at | none found at |
|---|---|---|---|---|
| 4 | 2.828 | 3.317 | 3.4, 3.6, 4, 4.5 | 3.25, 3.1, 2.95 |
| 6 | 6.000 | 6.245 | 6.4, 6.6 | 6.23, 6.15, 6.05 |
| 8 | 8.944 | 9.110 | 9.15, 9.5 | 9.09, 9.06, 9.02, 9.0 |
| 10 | 11.832 | 11.958 | 12.5, 13 | 11.95, 11.9 |

Runs missed the wall at some charges just above q_flat (for example Delta = 4 at 3.33 and 3.35, Delta = 6 at 6.26 and 6.3, Delta = 8 at 9.12 and 9.25, Delta = 10 at 11.965 to 12.3). The throat there is exponentially long and beyond our precision. So the table brackets the threshold and does not pin it.

**Between 3 and 2.** The scalar-free flat middle is linearly stable and the scaling solution exists, but no sourceless wall connects it to the edge. The flow runs into the flat charged throat instead. So we see **no first-order jump in the uniform middle**. Condition 2 decides, not condition 3. A failed search is not a proof.

**Ways out.** Condensate: needs condition 2. Flat charged horizon: always exists as a flat solution, is stable below condition 2, but has a horizon. Compact star: only a limited size below condition 2 (next section). Hovering black hole: static ones exist (1412.1830), so an ending here does not mean a naked singularity.

## Question 2: why the light threshold sits near q_W

**Step A: heavy limit (PROVED within the charged dust model, not checked by anyone else).** For a heavy condensate the field equation gives A_t = N/k, with k = q/m and N^2 = -g_tt. Write g = |grad ln N| and s >= 0 for the matter density. The tt Einstein equation and Maxwell are

D^2 N = N(3 + g^2/k^2 + s),   D^2 ln N = k^2 s.

Subtracting gives, at every point inside the matter,

**s (k^2 - 1) = 3 - g^2 (1 - 1/k^2).**

If k <= 1 the right side is at least 3 and the left side is not positive. So static charged dust in AdS4 needs q > m. In flat space the 3 is missing and k = 1 is allowed. The scaling solution satisfies the identity exactly. At the centre s = 3/(k^2 - 1), so just above the bound the lump is dense and tiny. For k^2 < 2 its size is limited, and a wide flat one needs k^2 > 2 (ARGUED).

**Step B: why Delta and not m (ARGUED, leading order in large m; checked numerically).** A carrier hovering at rest has zero-point energy. At a balance point where A_t = v N with v = m/q, the squares of its three trap frequencies (proper units) add up to

**w1^2 + w2^2 + w3^2 = 3 - g^2 (1 - m^2/q^2) <= 3 for q >= m.**

So the sum of the w is at most 3, and the lowest energy is at most m + 3/2, which is below Delta = 3/2 + sqrt(9/4 + m^2). Equality needs an even trap, as at the centre of global AdS. So a small charged object in *any* static driven background sees nearly the same threshold as one in global AdS, at or slightly below q_W.

*Check:* on the exact scalar-free a/r solution, the zero-point term should tend to 1.0260, 1.1715 and 1.2910 at three strengths. The solved threshold gives 1.0414, 1.1826 and 1.2975 at Delta = 64, with the gap halving each time Delta doubles.

**Exact or close?** Close. The corrections are of order 1/Delta in the trap and grow with the lump's size. In the sphere test below they push the light threshold *above* Delta, by 12 percent at Delta = 2 and about 1 percent at Delta = 8.

**Sphere test (NUMERICAL).** Horizonless charged solitons with a uniform potential mu on a round edge. This is the same matching problem, in one dimension. Smallest charge at which the branch survives, against mu:

| Delta | peak | where | peak / Delta | then |
|---|---|---|---|---|
| 2 | 2.24 | mu = 1.4 to 1.5 | 1.12 | falls to 1.49 at mu = 6 |
| 3.5 | 3.65 | 1.2 | 1.04 | falls below 2.9 at 1.7 |
| 4 | 4.11 | 1.2 | 1.03 | falls to 3.57 at mu = 2 |
| 6 | 6.10 | 1.1 | 1.02 | dips to 5.6, then climbs past 6.1 |
| 8 | 8.09 | 1.07 | 1.011 | dips to 7.65, then climbs to 9.10 at mu = 3 |
| 12 | 12.06 | 1.04 | 1.005 | not followed |

- The Delta = 2 peak agrees with q_c^2 = 1.259 in 1112.3979 (5.04 in our units, q = 2.244).
- Values at mu above about 2 for Delta >= 4 still fall as the grid grows, so read them as upper estimates.
- Two bumps, two conditions: a small-lump bump near Delta, then for heavy fields a climb towards condition 2.
- Just below the first bump there are two separate smooth branches at the same charge. That *does* mean a jump as the strength rises, caused by the small lump and not by the window between conditions 3 and 2.

## Question 3: the cleanest claim we can defend

**CONJECTURE.** Take a smooth positive profile p falling faster than 1/r, zero temperature, no scalar source, and the branch that starts at the onset. Smooth horizonless static solutions carry on for every a if and only if q exceeds both q_small(Delta, p) and sqrt(2 Delta(Delta-3) + 3), where q_small tends to Delta for heavy fields.

Assumptions: slow variation over the middle; no wall below condition 2 (numerical only); the core problem (b) has a solution whenever the wall does (not tested for a driven profile); no other horizonless state takes over.

**Does this explain the weak gravity link?** Partly. Steps A and B explain why a charge near Delta is needed to hold a small lump, and why the profile hardly matters. They also show that the 2017 agreement is partly an accident: it used Delta = 2, where condition 2 is empty, and strengths near the top of the first bump. It does not show that censorship fails, because a horizon may form.

The 2017 paper itself suggests the small charged object as a clue, saying it "might help explain why we are obtaining the same bound". Steps A and B make that quantitative.

## Question 4: prediction and score

`PREDICTION.frozen.md` was written at 07:36:53 UTC on 27 December 2026, before opening the repo's results. sha256 7a2e9ec72b0c94747d7433819c7780d91c8c84b7d271fe3a8af3b8062f6bceda. **Not fully blind:** the brief already listed all four conditions, and the 2017 results were known.

Predicted thresholds for carrying on for ever, n = 8: 4.0, 6.25, 9.11 and 11.96 for Delta = 4, 6, 8, 10.

| Prediction | Repo result | Score |
|---|---|---|
| Delta = 8, q = 8 stops | ends at a = 7.245 | right |
| Delta = 10, q = 10 stops | ends at a = 7.169 | right |
| Delta = 8, q = 8 stops near a = 9 | 7.245 | **wrong**, 24 percent too high |
| Delta = 6, q = 6 stops | no end up to a = 7.73, curvature already past a peak | **not seen**; undecided |
| Delta = 4, q = 4 borderline | carries on to 9.18 | consistent, weak test |
| Delta = 8, q = 8.5 and 9 stop | 8.4 and 8.8 not ended at 8.27 and 9.18 | undecided |
| Delta = 8, above 9.11 carries on | 9.2 to a = 10.03, 9.6 to 11.80 | consistent |
| Light fields: stopping charge peaks, then falls | Delta = 2, q = 2: curvature peaks near a = 10, then falls by more than half by 14.6 | supported, indirectly |
| Delta = 10 at q = 11; exact thresholds | no runs | untested |

The sphere test also gives the repo's odd finding that the Delta = 8 ending vanishes by 1.02 q_W: its first bump is at 1.011. That was noticed after reading the repo's result, so it is not a prediction.

## What would settle it

1. Delta = 2, n = 8, q = 0.97 q_W: smooth solutions should come back at strengths well above 10.
2. Delta = 8 at 1.05 and 1.10 q_W should end, at larger a.
3. Delta = 6 at q_W should end late. At 1.06 q_W it should not.

## Prior work

- **Searched 27 December 2026.** Titles and abstracts of all 201 distinct INSPIRE records citing 1709.07880 (146), 1901.11096 (62) or 1702.05490 (104), by keyword; arXiv's newest on weak gravity with censorship; the newest 15 of 178 Zenodo hits by title; three web searches. We also used the repo's earlier search notes, after writing the prediction.
- **Opened by us:** 1709.07880, 1901.11096, 1112.3979 and 2612.08194, in the relevant parts. 0901.1160, 2503.05862 and 1412.1830 were not opened by us; they are cited through the repo's notes.
- 1112.3979 has the critical charge for solitons on a sphere at Delta = 2 and the second branch. It does not mention censorship in the parts read.
- 2503.05862 has the size-dependent bound and the crossing at 3 + sqrt(6), according to the repo's notes.
- 2612.08194 (4 December 2026) ties boson star stability to binding energy. It is the closest recent idea. It cites the 2017 and 2019 papers but, in the parts read, does not treat driven edges.
- We found no earlier use of the dust identity, the trap sum or the two-condition matching to explain this link. Dust with a negative cosmological constant was searched only once, so step A may well be known.

## Limits

- The wall search is one method, and blind just above threshold.
- The sphere is a stand-in. Its bump lies above Delta at Delta = 2, while the published n = 8 curve was still half a percent below it at a = 10.
- Core problem (b) was not solved for a driven profile.
- Nothing here evolves in time, and nothing here could be observed.

Files: `flat.py`, `flat2.py` (walls), `sph.py`, `t2.py` (sphere), `trap.py` (zero-point check), `sold.c` (early shooting check), and the `.out` logs.
