# Referee report 4: which throat radius is picked, the open miss, and the runs above the line

27 December 2026. One agent. No specialist has checked this. I wrote my own round-problem code before opening any code in the folder. For the scalar-free hovering holes I ran a copy of `hover/curve/code`, so those backgrounds aren't independent. The scalar test on them is mine, with a separate check.

## Main finding

**Claim 2 is FALSE as a general rule, and claim 7 has an answer (NUMERICAL).** The round problem gives the radius only while the scalar-free hole outside is stable to the scalar everywhere *outside* its throat. For Delta = 8, n = 8 that stops being true at r of about 1.24, which is a charge of about 1.09 q_W. Above it, the ending is where the hovering hole itself first has a static scalar mode. That depends on the edge field.

| q/q_W (n = 8) | round problem | outside sets it: r, a | full runs |
|---|---|---|---|
| 1.10 | 1.4344, a = 15.162 | **1.4426, 15.228** | 1.442 +- 0.003, 15.22 +- 0.02 |
| 1.12 | 2.1365, a = 21.09 | **2.309, 22.58** | 2.30 +- 0.04, 22.5 +- 0.3 (later widened to 2.32 +- 0.06, 22.8 +- 0.5) |

The suggested escape (the amplitude peaks and falls back) is not what happens. Nothing here was fitted, but I had seen the full-run numbers first, so this isn't a blind prediction.

## Why

1. In the throat phi = rho^(-1/2) psi and psi'' = nu^2 psi in s = -ln rho. The star fixes one end, the outside the other.
2. If the outside is stable, a long throat forces the star's slow mode to vanish, or nu = 0. That is the round problem. (ARGUED)
3. The l = 2 shape fades only as rho^gamma, with gamma about 0.045 at r = 1.43 and less for bigger holes. So a long stretch near the mouth stays out of round, and there the effective nu^2 is lower. If that stretch is deep enough, the hole at r = r_BF already has a scalar mode with a node. The nodeless branch must then run on to a larger r, where the outside has exactly one static nodeless mode, regular down an infinite throat. A star with a non-zero slow mode matches onto that, and my star family has one for every r I followed above r_BF. (ARGUED)
4. For r below that value the outer solution reaches zero at a finite depth, so the throat has finite length. The depth grows steadily as r rises to the ending (a Dirichlet eigenvalue falls as its region grows). So a rises to its limit and doesn't come back. (ARGUED)

## Numbers (NUMERICAL)

Critical charge of the bare hole x_c(r), against the throat's own limit x_BF(r). Delta = 8, n = 8:

| r | 0.707 | 0.862 | 1.0 | 1.18 | 1.307 | 1.434 | 1.6 | 1.8 | 2.0 | 2.1365 | 2.3 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| x_BF | 1.02461 | 1.05118 | 1.06846 | 1.08476 | 1.09327 | 1.10000 | 1.10682 | 1.11296 | 1.11753 | 1.12000 | 1.12244 |
| x_c | throat first | throat first | throat first | throat first | 1.09320 | 1.09963 | 1.10591 | 1.11143 | 1.11552 | 1.11776 | 1.11990 |

- Grids: x_c(1.4344) = 1.0996313, 1.0996307, 1.0996314 at N = 14, 16, 18. x_c(2.3) = 1.119898, 1.119895 at N = 14, 18 with refined corners.
- Separate check: a Rayleigh quotient with its own quadrature and energy formula gives the same x_c to 1e-7 at r = 1.4344 and 1.6. The mode has no node.
- Edge-field dependence at r = 1.4344: x_c = 1.09963, 1.09968, 1.09974, 1.09981, 1.09987, 1.09993, 1.09997, 1.09999 for n = 8, 7, 6, 5.2, 4.6, 4, 3.6, 3.3. At n = 3 it is borderline throat-first (DeTurck norm 0.07). At r = 2.3: 1.11990, 1.12005, 1.12026, 1.12049 for n = 8, 7, 6, 5.2.
- Length check with nothing fitted, at 1.10 and r = 1.4344: matching star to outside gives ln(redshift) of about -32.5. The full run has about -32.2 to -32.8 at that a. At 1.12 the same estimate is several e-folds short, because my star piece ignores the shape there.
- Delta = 6 at q_W: the throat still goes first (the switch is near r = 1.57), so 1.284 stands.
- Exactly round RN-AdS outside: stable up to x_BF for all r tried from 0.3 to 10, Delta = 8 and 11.61. So claim 6 isn't affected.
- `hover/curve` already had a sign of this. Its log gives q_min = 8.908 and 8.914 against a throat limit of 8.940 at r = 2. Its report says the two "coincide within the error". That is FALSE at r = 2.

My round radii: 0.62146, 0.64200, 0.66300, 0.70674, 0.86213 (Delta = 8 at 1, 1.005, 1.01, 1.02, 1.05) and 0.54890 (Delta = 10, 1.02). For 1209.2378: 0.30580, 0.33236, 0.35789, 0.41666, 0.47137, 0.52490, 0.63549, 0.83614 at q = 0.562, 0.566, 0.57, 0.58, 0.59, 0.60, 0.62, 0.65.

## Verdicts

| Claim | Verdict | Wording I'd accept |
|---|---|---|
| 1 | Holds with changes | "Between q_W and the planar line, the large-amplitude family ends at finite a in an infinite throat. The branch from the onset joins it only above about 1.004 q_W; below that it folds first. The radius is independent of the edge field up to about 1.09 q_W (Delta = 8, n = 8), and depends on it above that." Nothing was run between 1.12 and the line. |
| 2 | Holds to 1.05 (and 1.02 at Delta = 10). **Fails at 1.10 and 1.12** | "The round problem gives the radius while the hole outside is stable. Otherwise it gives only a lower bound, and the ending is where the hovering hole first has a static scalar mode." |
| 3 | Holds, at two charges where it had to | "At 1.02 and 1.05." It doesn't test higher charges. At 1.10 I expect about 1.434 for n = 3 against 1.443 for n = 8. |
| 4 | Holds, and extends to n = 3 | a(0.7067) = 5.0606 and a(0.8621) = 5.6301 for bare n = 3 holes, against 5.0606 +- 0.0005 and 5.6305 +- 0.0008. It follows in a line: at infinite length the scalar outside goes to zero. |
| 5 | Holds with changes | "No ending up to a = 35 (1.15), 48 (1.16), 50 (1.20), and 17.6 (1.20, n = 3)." Drop "heading for the power -17.2". |
| 6 | Holds where I checked | Radii confirmed from 0.562 to 0.65. The top edge is algebra. I didn't reach the bottom edge, 0.5576. |
| 7 | **Resolved, against claim 2** | "The endings at 1.10 and 1.12 are at r = 1.443 and 2.31. The amplitude doesn't fall back." |

## Claim 5 in detail (NUMERICAL, from the stored runs)

- At 1.15 the redshift's local power is -16.0 at a = 26 and -17.3 at a = 33 on the fine grid. That has already passed the flat value, -17.24, and is still steepening. At 1.16 it is -13.3 against -13.08, and at 1.20 -6.7 against -6.58, both on the coarse grid.
- So levelling off isn't shown. The steps are shrinking, which is what "carries on" needs. A small overshoot is expected, because a isn't yet proportional to the size of the wide region (ARGUED: a^2 = 84 r^2 + about 60 raises the power by 3% to 6% here).
- A missed ending would show the power running away with growing steps, as at 1.12 (-13, -31, -63, -112, -247), or a fold, or a jump to another family. None is seen. An infinite throat of a stable size can't happen above the line (PROVED algebra, tiny radii aside). A fold further out can't be ruled out.

## Known or trivial

- KNOWN: the throat's stability formula, the planar line, a frozen star inside an extremal hole, and the slow l = 2 decay. I relied on the folder's search notes for these and didn't reopen those papers.
- I did no literature search for the new mechanism. It needs one, starting with scalar instabilities of hovering or lumpy extremal holes.

## Biggest weakness

The bare-hole backgrounds come from one code. The zero mode is converged and double-checked on them, and the results match full runs made with different code, but a second hovering-hole solver at r = 1.44 and 2.3 would settle it. The argument in "Why" is not a proof.

**A clean test.** Full runs at 1.12 with n = 6 or 7. The round problem says 2.137 for every n. This mechanism says a value that falls with n: about 2.31 at n = 8, 2.30 at n = 7 and 2.28 at n = 6.

## Not done

No full two-variable solve (not needed for the verdicts), no time evolution, and no n = 3 hole beyond r = 1.4344. I didn't rerun any DeTurck check on the full solutions, only read the stored values: the largest squared norm is 8e-4 at 1.12, in the outer corner, and a moves by 0.0005 between grids.

## Process note

I once stopped my own job by name instead of by process id. The listing afterwards showed the other agent's job still running, and I found no sign that anything else was hit.

## Code

`eqcheck_ref.py` (field equations against the paper), `round.py`, `three.py`, `three2.py`, `low.py` (radii), `byr.py`, `starz.py` (star family by r), `rnout.py` (round outside), `bare/thr.py`, `bare/thc.py` (critical charge of the bare hole), `bare/ray.py` (Rayleigh check), `bare/outer.py` (length check), `bare/nn.py`, `bare/nn2.py`, `bare/vn.py`, `bare/vn2.py` (other edge fields).
