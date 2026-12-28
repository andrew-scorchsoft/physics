# Are the driven stars of Gravity 32 stable? (working notes, 28 December 2026)
Status 08:17 UTC, partial.
- Theory (ARGUED, from Prabhu-Wald 1501.02522): growing modes about a static star with a one-sign scalar have real growth rates.
- Spherical testbed (NUMERICAL): first growing mode at fixed charge sits exactly at the maximum of Q (scalar 0.75457 for Delta 2 at q_W), not at the turn in mu (0.70283). No complex rates.
- 2D operator (16 fields, any m, any G) written and checked against covariance to 1e-11 and against the static solver to 1e-15.
- Delta 2, 0.97 q_W: no zero mode from a = 7.15 to the turn; the determinant changes sign at the turn.
08:33 UTC:
- Delta 2, 0.985 q_W: lowest static eigenvalue m=0,1,2 between a = 6.52 and 11.5 never near zero; no sign change. dQ/domega > 0 throughout.
- Past the turn at 0.97: real growing mode G = 0.058 at a = 8.818 (dQ/domega = +1.6). At 0.98, a = 9.3239, just past the turn: dQ/domega = -0.59 and NO growing mode (G = 0.003 to 3). Further on (a = 9.130): dQ/domega = +2.9 and G = 0.175. All as the theory says.
- Delta 8 at q_W, a = 7.2443 just past the turn: no growing mode.
- Trap estimate: small charged object is trapped both sideways and vertically at every a tried (2 to 7.75).
08:50 UTC WARNING, unresolved: for Delta 8 the linear operator (background as its own DeTurck reference) shows sign changes that do not follow the pattern above:
 q_W past the turn: r8b_last has a pair (G=0.084 and one between 3 and 30); static sign has not flipped although the turn is passed. 1.02 q_W: m=1 and m=2 static signs flip between a = 7.7 and 8.8.
 Candidate explanations being tested: (i) grid too coarse for the compact Delta 8 core, (ii) pure-gauge modes of the DeTurck vector operator, (iii) a real instability. Nothing claimed for Delta 8 until settled.
08:55 UTC: the Delta 8 oddities are mostly grid error. On a finer 160x48 grid the solution just past the q_W turn (a=7.2441, Phi .478) has static sign -, dQ/domega = -1.37, as the theory needs. For 1.02 q_W the first grids (101x34) are too coarse (curvature 7% off); refining.
09:15 UTC: built a second discretisation (code/dop.py: polar grid centred on the star, independent solver's solutions in cl-repeat/d). Agrees on dQ/domega (0.723 at a=7.642; first method 0.731 at a=7.738) and shows NO small or negative m=0 eigenvalue. First-method sign flips at 1.02 (m=1,2) shrink and disappear with resolution (a=7.738: m=1 -0.17 -> +0.26 at 162x54). Sweep along 1.02 up to a=9.67 running (d102.log).
09:22 UTC:
- Delta 8, 1.02 q_W, second discretisation: a = 7.27 to 8.29 all static signs + for m=0,1,2, lowest eigenvalue about 0.49, dQ/domega 0.72 to 1.01. (An m=2 complex value near -0.5+0.4i sits in the outermost grid row at a corner: numerical.)
- Delta 8 at q_W just past the turn on the 160x48 grid (a=7.2441): no growing mode for G=0.003 to 10, dQ/domega=-1.37. As predicted.
- Scalar-free Delta 2: lowest static scalar eigenvalue +0.35 (a=2), 0.31 (4), 0.24 (5), 0.072 (6), -0.078 (6.5), -0.286 (7); bound frequency crosses zero at the same place (0.082 at a=6, -0.081 at 6.5).
09:33 UTC: 0.985 q_W now covered a = 6.52 to 14.36 (19 solutions, m=0,1,2): no zero mode. 1.02 q_W, Delta 8, star-centred grid: a = 7.27 to 9.006 clean for m=0,1,2 (dQ/domega 0.72-1.01). Next: 1.02 to 9.67, q_W second branch on the star-centred grid (dq8.log), scalar-free sweep (swB.log).
09:42 UTC:
- 1.02 q_W, Delta 8, near the throat end (9.677): a=9.354, 9.587, 9.650 (lapse 1.4e-3, 1.0e-4, 8.5e-6): signs + for m=0,1; lowest m=0 number 0.353, 0.101, 0.031, falling to zero together with the lapse and still positive; it sits inside the throat. dQ/domega steady at 0.80. m=2 clean to 9.354.
- q_W, Delta 8, second method, just past the turn (a=7.2436): static sign -, dQ/domega=-0.75, no growing mode G=0.003 to 30.
09:52 UTC (second method = star-centred grid, solutions from the independent solver):
- Delta 2, a=9 fixed: q=0.97806 (before the turn in q at 0.97517): lowest 0.265, no growing mode G=0.003-3. q=0.97542 just past the turn: static sign -, dQ/domega=+2.6, one growing mode with 0.03<G<0.3.
- Delta 8, q_W: a=7.2219 and 7.1723 past the turn: static sign -, dQ/domega +0.62, +0.72, one growing mode with 0.03<G<0.3 each.
# Is the family stable? (final notes, 28 December 2026; earlier working notes are in REPORT.md)
Verdict: no instability found before the turning points or before the throats. (Corrected after refereeing: growth starts slightly after the turn, not at it.)
See the hand-back message for the tables. Logs in code/: sw1,sw2,sw985,swx8,g1,g2,nx8,nx9 (first method); dq8,dA9,d102,d102b,drest,d10,dm34,dref (second method); gcmp (same solution, both methods); swB (scalar-free); trap.py (trap estimate); sphscan.py (round test).
Not to be trusted: anything for Delta 8 from the first method on grids coarser than about 160x48 (r8b_*, v8lo2_*, sw102.log, X9).
10:06 UTC: 0.985 q_W, a=10, second method, m=0,1,2: static signs +, no growing mode at G=0.003,0.1,3; m=3,4 static signs +. 1.02 at a=8.42: m=3,4 signs + (one m=4 value -0.04 in the outermost grid row: numerical).
Same solution, both methods: Delta 2, a=9, q=.98246: G=0.24132 (first), between 0.2332 and 0.2418 (second); gauge violation of the mode 0.3%. Delta 8, q_W, a=7.2219: G between 0.0983 and 0.1020.
1.05 q_W: a=8.46,10.22,10.66 clean m=0,1. 1.10: a=9.26,10.74 clean m=0,1. Separate family at q_W: a=8.68, 9.08 clean m=0,1.
Scalar-free growth rate: attempt with complex scaling failed (sf3/sf4: answer depends on the contour), so no rate is claimed.
10:20 UTC follow-up round. The killed process (9930) was mine: last file of d102b (1.02 q_W, a=9.673, m=0,1). Will rerun with a sign routine that needs far less memory.
Weakness found in my own second-method runs: the solutions I converted from the P2 solver (Q8_*, D2A9_*, D2A10_985) had pure-Einstein residuals of up to 0.1-0.3 near the axis away from the star (median 1e-3), because the reference metric was an interpolated one that broke axis regularity. Fixed in disc/polish.py (max 8e-3, median 5e-5). Repeating the key cases with polished solutions on two grids. The stored cl-repeat/d solutions (1.02 etc.) were fine (max 7e-3 in the outermost row, median 1e-6).
10:27 UTC: no killed file other than 1.02 a=9.673. Fine first-method grid (140x48), 0.985 q_W: a=9.53 and 10.0 clean m=0,1,2 (m=0 0.246, 0.2535 against 0.25-0.27 on 100x36). New: wind.py counts complex growing modes by the phase of det(sol)/det(AdS) round a sector |arg G|<80 deg.
10:38 UTC: VERDICT SO FAR: no instability before the turns or throats. 0.985 q_W, m=0,1,2, two grids first method at a=9.53,10,10.58; second method (polished solutions) at a=9.8 (static + real G scan 0.003,0.1,3), 11, 12: all clean, lowest m=0 0.287, 0.319, 0.333. Delta 8 q_W second method on two grids at a=7.117 (one grid), 7.230, 7.238, 7.244: clean m=0,1,2; dQ/domega 2.0 rising to 3.8 near the turn.
11:00 UTC IMPORTANT: the gauge-fixed operator has COMPLEX growing modes at 0.985 q_W, a=9.8 (e.g. G=0.625+1.311i, 0.350+0.854i, 0.183+0.526i, 0.958+1.036i). They are exact roots of the separate gauge operator box eta_a + R_ab eta^b (code/vecop.py, vtest.py), so they are pure gauge or break the gauge condition: not physical. Counting physical modes needs det(full)/det(gauge)^2: code/windp.py, running.
1.02 q_W, a=9.6734 (the killed run) redone: signs + for m=0,1, lowest m=0 0.0041, dQ/domega 0.797.
11:01 UTC CORRECTION. The entry headed "11:00 UTC IMPORTANT" (really written about 10:54) is wrong in its conclusion. FALSE: "exact roots of the gauge operator, so not physical". Those four values were found by Newton ON the gauge operator (vtest.py), so they say nothing about the full operator. The direct root search on the full operator (roots.py, r_WA.log, r_WB.log, 26-angle grids) finds many complex roots with Re G>0, and NONE matches a gauge root. The gauge roots don't show up in the full list either, though they should appear twice. So: open question whether the full complex roots are physical, gauge or grid artefacts. Until settled, complex growth is NOT excluded numerically; only argument T1 excludes it.
11:08 UTC final verdict written to FINAL.md. Header times of the entries 10:20 to 11:00 above run up to about 10 minutes ahead of the clock.
# Is the family stable? Final verdict, 28 December 2026, 11:08 UTC (replaces the earlier FINAL.md; working notes in REPORT.md)
VERDICT. NUMERICAL: no instability with a REAL growth rate found before the turns or throats. Real growing modes appear just past the turns, as expected.
OPEN numerically: COMPLEX (oscillating) growth. Only the unrefereed argument T1 (ARGUED) excludes it. The numerical test for it failed: see below.
## Tables (lowest static eigenvalue m=0/1/2; all signs +)
0.985 q_W, Delta 2, first method, 100x36 -> 140x48:
 a=9.53  .249/.343/.396 -> .246/.331/.375 ; 10.0 .257/.341/.393 -> .254/.329/.373 ; 10.58 .268/.339/.390 -> .264/.328/.370
 a=11.49 .278/.337/.385 -> .272/.325/.366 ; 12.10 .282/.335/.382 -> .276/.324/.364
 second method, 36 angles: a=9.8 .287/.416/.502, 11 .319/.412/.493, 12 .333/.410/.440. 48 angles: a=9.8 only, .280/.400/.477 (a=11 and 12 lost to a memory kill, not redone).
 real G=.003,.1,3 at a=9.8, m=0,1,2: no sign change.
Delta 8, q_W: second method, 40 and 52 angles, m=0,1,2 at a=7.230, 7.238, 7.244, 7.2447; 7.117 on 52 only. First method a=7.2447 m=2 .402. dQ/domega 2.0 -> 3.7 -> 10-12, as expected near a turn.
 At 7.2447 the lowest m=0 pair is complex on both grids (.24+-.13i, .26+-.15i): a non-symmetric operator, not a growth rate; sign +.
Delta 8, 1.02 q_W, a=9.6734 (the killed run), one grid, m=0,1: signs +, dQ/domega .80, but lowest m=0 only .0041. Trend .353,.101,.031,.004 follows the lapse to zero: marginal, no safety margin claimed.
## Complex growth rates
roots.py lists roots of the full gauge-fixed operator with Re G>0 (26 angles, m=0). Many complex ones appear at a=9.8, with no real one. Empty AdS, which is stable, has the same kind on the same grid, and they move when the grid changes, so the grid makes false complex roots. About half of those at a=9.8 match an AdS root to .003; the rest are .01-.07 away, no closer than the root spacing, so they are NOT identified. A physical complex mode could hide there. None matches the separate gauge operator either, which is unexplained.
wind.py/windp.py (phase counts) were stopped unfinished and give no result.
## Lost jobs: all four memory kills were mine (4924, 9930, 21277, 22237).
Logs in code/: fine985, sw985, n985a, n985a2, n985b, n8a, n8b, x8m2, dp102, npast, r_WA, r_WB, r2_ads, r2_ads0, r2_adsC.
