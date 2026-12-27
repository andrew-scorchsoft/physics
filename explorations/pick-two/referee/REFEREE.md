# Referee's report on R1 to R5

26 December 2026. One AI agent, not a specialist. I attacked the claims before opening the proofs.

| Claim | Verdict | To a specialist |
| --- | --- | --- |
| R1 | Correct | Short exercise |
| R2 | Correct with fixes. False if steps only run forwards in time | Short exercise |
| R3 | Correct with fixes to the wording | Classical part KNOWN, quantum part one line |
| R4 | Correct with fixes. A stronger version holds | Standard trick in a new setting |
| R5 | Correct, but not the best bound | One line |

## R1

Every step holds. Quadrature gives equality to six figures for even light rays, and uneven spreads never beat it.

- Define total variation as the largest difference in probability.
- The 2+1 constant equals (4/pi) arctan(tanh(h/4)). That is the sharp Schwarz lemma for harmonic functions, quoted in [Kalaj and Vuorinen](https://arxiv.org/abs/1010.4905), applied from the midpoint. I found no earlier statement of the 3+1 constant, but a specialist may recognise it.

## R2

**Counterexample to the loose wording.** Take the free group on two strong boosts. Give each element g a chain of events g(n+1)e0, and join neighbouring chains by a shared source in their past. Each event has one or two links out and at most five in all. Only 2r+1 events lie within r *forward* steps. The network's symmetries fix no frame, ray or pair (`r2_directed.py`).

- **Fix:** say steps may follow links either way.
- **Drop k.** Weight each event equally, not each link. The proof then needs only finite balls.
- "Pick two" overclaims unless "exact" is attached to the symmetry. R4 shows why.

## R3

The proofs hold.
- **Three observers aren't needed.** Two, moving at any speeds along different lines, are enough. Repeated boosts push any invariant finite measure onto that line's two rays, and two lines share no ray.
- Applying each boost only once, two observers at right angles suffice above 0.943c, and three at 120 degrees above 0.8c. So 0.8c isn't a threshold.
- State the assumptions: "shared" means one positive, additive N(S) with a_g N(S) = N(gS), and "events" are shared too. Counts are unbounded, so say their averages exist.
- Superpositions are covered only because averages are linear. The wording sounds deeper than that.
- [Bombelli, Henson and Sorkin](https://arxiv.org/abs/gr-qc/0605006), Theorem 1, already use disjoint boosted copies to rule out an invariant probability on frames. I found no earlier three-observer version.

## R4

**The construction works.** I rebuilt it and checked every link (`r4_paths.py`). At 0.6c, with four velocities at rapidity 0.05, links divided by proper time was 0.972 at T = 30,000 and 0.996 at 300,000. The limit is 0.9988.

- **Near the origin and boarding:** both fine. Bundle j stays at least 61 R_j away, and boarding takes about 10 l_j whatever T is.
- **Average valence:** well defined. Averages over growing balls converge to the same value about any centre, though not uniformly. Shifting each bundle at random gives a translation-invariant version.

**Fixes needed**
1. "Nearby" boarding links must last proper time 2 or more. Otherwise the upper bound fails: a clock at rest at (½,½,½), ticking at t = -1 and 1, can hop through F's point 0. That's two time-like links in proper time 2, where the proof allows one.
2. Light-like links must count zero. Counting them gives F's time, not proper time.
3. The stretch saved for landing must be along F's rest direction. Along u, F can't always reach the target.
4. "Every direction" means each fixed direction, evenly over speeds below a fixed limit. If links are all time-like with proper time at least 1, **no locally finite network of positive density can do it evenly over all directions**: infinitely many events lie within proper time T, all in reach of about T steps. At any finite scale, fast enough observers see F's frame.

**Strongest version (proof sketched, not refereed).** Make every link time-like with proper time at least 1. Then the plain number of links on the longest path works. **Maximum valence can be bounded too.** Each worldline needs one boarding and one leaving link per l_j. An unused F point always lies within O(j^(1/4)). In a test, all 57,448 found one within 2.41. Growth can be r^4 times any slowly diverging function, but never O(r^4).

**Is it interesting?** Mildly. It stops R2 being read as a ban on large-scale relativity. It isn't evidence that relativity emerges: the answer is put in by hand, as clocks at every speed. Other tick rates would give another geometry just as easily. Sparse fast lanes are a known trick for ordinary distances: Häggström and Meester (1995), in [arXiv:2110.00055](https://arxiv.org/abs/2110.00055), get any norm this way. See also Pach, Pollack and Spencer (1990) and Burago and Ivanov (2015), in [arXiv:2507.23105](https://arxiv.org/abs/2507.23105). Credit them. I didn't open the originals.

## R5

Correct. For h > d, `blind/PROOF.md` has a second bound, 2c/(1 - sqrt(1 - sinh²d/sinh²h)), which I checked. At d = 1, h = 4 it gives 2156c against 911c. Quote the larger.

## Overall

Nothing here meets the breakthrough bar. The useful message is R2 and R4 together: full exact symmetry is impossible, large-scale proper time isn't. I ran seven web searches and opened the papers linked above.
