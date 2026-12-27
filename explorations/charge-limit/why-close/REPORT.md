# Why are the two charges so close?

27 December 2026. One agent, own codes plus the repo's edge code for one test. No specialist or second agent has checked it.
Labels: PROVED (short written proof), NUMERICAL, ARGUED, CONJECTURE, FALSE, KNOWN. Units and conventions of 1709.07880, L = 1.

## Verdict: a PARTIAL reason
There is a real reason why the peak lands within a few per cent of q_W. It is not a law, and nothing makes it exact.
The remaining gap is the leftover of two larger effects of opposite sign. How well they cancel has no explanation that I found.

## Reason, in four steps
1. A tiny extremal lump (M = Q) can hover only where P = A_t/N = 1. KNOWN (1412.1830 sec. III.B).
2. There the trap curvatures add to exactly 3, whatever the edge field (short proof in PREDICTION.md; the repo's why/REPORT.md had the same sum already).
   A sum of square roots under that constraint is at most 3 and is flat near its top. So shape hardly matters, and the heavy-scalar threshold is q_W, or just below. For n = 8 this term lowers q by only 0.0017.
3. The hovering frame accelerates (|grad ln N| about 1.5 to 1.8), which the harmonic step leaves out. Solving the scalar exactly in the P = 1 background gives candidate D, BELOW q_W by about 0.6/Delta^2 as a fraction.
4. The star has finite size and self-gravity. In a perfectly even trap (global AdS4) that puts the branch meeting-point ABOVE q_W: candidate B3.
   Product D x B3 = candidate E. Multiplying is ARGUED, not derived.

## Blind score (peak q / q_W, n = 8 edge). Predictions frozen 21:16:33 UTC, before opening any measured peak
D and E below use the later, better-resolved runs; the frozen n = 8 values of E were 0.9870, 0.9939, 0.9967, 0.9985, 0.9996, 1.0004, 1.0012.

| Delta | 2 | 4 | 5 | 6 | 7 | 8 | 10 | verdict |
|---|---|---|---|---|---|---|---|---|
| measured | 0.9822 | 0.98566 | 0.99513 | 0.99990 | 1.00218 | 1.003 to 1.005 | 1.000 to 1.005 | |
| A two-quantum binding balance, KNOWN formula | 0.632 | 0.877 | 0.907 | 0.926 | 0.938 | 0.947 | 0.959 | FALSE as explanation |
| B1 flat balance q = m | 0 | 0.500 | 0.632 | 0.707 | 0.756 | 0.791 | 0.837 | FALSE |
| B2 flat largest star 1.045 m | 0 | 0.523 | 0.661 | 0.739 | 0.790 | 0.826 | 0.874 | FALSE |
| B3 even-trap star | 1.122 | 1.0335 | 1.0229 | 1.0169 | 1.0133 | 1.0108 | 1.0078 | wrong sign at small Delta, too big |
| C plain q_W | 1 | 1 | 1 | 1 | 1 | 1 | 1 | no gap at all |
| D scalar threshold where P = 1 | 0.879 | 0.961 | 0.974 | 0.981 | 0.986 | 0.989 | 0.993 | right sign at small Delta, too big |
| **E = D x B3** | 0.9865 | 0.9933 | 0.9962 | 0.9980 | 0.9991 | 0.9998 | 1.0007 | right size; sign right except at 7 and 8; crossing predicted near 8, measured just above 6 |
| F large flat hole | none | 0.829 | 0.959 | 1.041 | 1.097 | 1.138 | 1.196 | FALSE for this peak |

E's typical miss is 0.5 percentage points over the 13 peaks for the standard shapes, bar n = 1 and 1.5 (rms 0.7 over all 13). Plain q_W misses by 1.5 (3.2 with n = 1).

## Second quantities
**Shape dependence. Formula frozen, but I had seen the measured numbers before running most of these.**

| Delta | edge field | measured peak | E | E - measured |
|---|---|---|---|---|
| 2 | best found by the repo's climb | 0.98704 | 1.0001 | +0.013 |
| 2 | n = 2 | 0.98550 | 0.9966 | +0.011 |
| 2 | n = 4 | 0.98405 | 0.9896 | +0.006 |
| 2 | n = 8 | 0.98220 | 0.9865 | +0.004 |
| 2 | n = 12 | 0.98160 | 0.9856 | +0.004 |
| 2 | ring | 0.97845 | 0.9826 | +0.004 |
| 2 | flat top | 0.97501 | 0.9781 | +0.003 |
| 2 | n = 1.5 | 0.98024 | 0.9966 | +0.016 (order wrong) |
| 2 | n = 1 | 0.89722 | 0.9041 | +0.007 |

- n = 1 is the telling one. Its trap has one flat direction (curvatures 0, 3/2, 3/2), so the reason says it must fall well short, by about 10 per cent. It does.
- For heavier fields, the CHANGE from n = 8 to the repo's best field: predicted +0.0048, +0.0030, +0.0020 at Delta 4, 5, 6; measured +0.0042, +0.0028, +0.0019. From n = 8 to n = 4 at Delta 5: predicted +0.0003, measured +0.0003. The best fields have a gentler acceleration (1.54 against 1.78).

**Strength at the peak.** a_peak / a(P=1) hardly depends on shape: at Delta 2 it is 1.38 to 1.41 for nine fields, though a_peak itself runs from 0.93 to 20.9. The even-trap star gives this ratio with no fit (its potential to the power 1/1.49):

| Delta | 2 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| measured ratio, n = 8 | 1.399 | 1.118 | 1.088 | 1.068 | 1.055 |
| predicted | 1.278 | 1.107 | 1.081 | 1.066 | 1.055 |

**The star itself** (blind: these were in PREDICTION.md, at least for Delta 4 and 6; the central scalar for the rest was already computed).

| Delta | 2 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| scalar at the centre, measured | 1.13 to 1.16 | 0.75 | 0.68 | 0.63 | 0.59 |
| even-trap star | 1.03 | 0.760 | 0.689 | 0.636 | 0.593 |
| K, measured | 3e4 | 1.4e4 | 1.7e4 | 2.0e4 | 2.5e4 |
| even-trap star | 2.0e4 | 1.9e4 | 2.1e4 | 2.4e4 | 2.7e4 |

So the object at the peak is, to a good approximation, the critical star of global AdS4, sitting in a slightly distorted trap.

## What fails
- The crossing of 1: predicted near Delta 8, measured just above 6 (n = 8). The leftover (E minus measured) runs +0.004, +0.008, +0.001, -0.002, -0.003 for Delta 2, 4, 5, 6, 7. It is the same for each shape at Delta 4 to 6, so it belongs to the star, not the edge.
- Sharpness of the hump in ln a: predicted -28, -42, -57 at Delta 4, 5, 6; measured about -15, -30, -35 to -55. Too sharp.
- The level of D depends on using P = 1. At P = 0.9 it is 0.010 to 0.015 lower and at P = 1.1 it is 0.017 to 0.026 higher. **(Corrected by the referee: that is true of q times P, not of q. At P = 0.9, q itself goes up, to 0.965, 1.051 and 1.075 of Δ at Δ = 2, 4 and 6. So 1% in P moves the estimate by about 1%.)** P = 1 is the principled choice, but the agreement in LEVEL is softer than it looks. Differences between shapes hardly depend on the choice.
- Using the scalar-free background at the actual peak strength instead of P = 1 gives E above 1.03 at Delta 4: FALSE as an improvement.
- D as a strict upper bound "q <= q_W wherever P = 1" held in every case run (CONJECTURE, no proof).

## How surprising is a gap of 0.2 to 2 per cent?
Less than it looks, but more than nothing.
- Being near q_W at all is natural. Both charges mark where a small charged lump just holds together in AdS, with the same bookkeeping (curvatures adding to 3). For heavy fields the gap must shrink as Delta grows.
- It is not automatic, though. The flat balances, the two-quantum balance and the flat-hole charge are just as natural and miss by 5 to 50 per cent.
- The natural size of a gap is that of each separate effect: about 12, 3.5, 2.5, 2 and 1.4 per cent at Delta 2, 4, 5, 6, 7. The measured gaps are 1.8, 1.4, 0.5, 0.01 and 0.2.
- So most of the closeness at Delta 2 is cancellation: +12.2 against -12.1 per cent. That cancellation is an accident as far as I can tell (ARGUED). It fails for the 1/r edge, where the measured gap is 10 per cent.
- The 0.01 per cent at Delta 6 is just the curve crossing 1. No significance.
- In AdS5 the even-trap star itself switches side: another agent's table (why-close/star-coincidence) has it below the balance charge for Delta of 3.5 and up. So the sign is not a general rule.

## Checks
- Even-trap star: my Delta 2 value 1.1221 matches q_c^2 = 1.259 of 1112.3979, and another agent's two-method values to 5 figures or better at Delta 4 to 10 (1.12203 at Delta 2, so mine is 8e-5 high there).
- Pair balance: my integral gives q^2/Delta^2 = (4 Delta-6)/(4 Delta-3), which is what Table 1 of 2211.04477 gives. KNOWN.
- Flat stars: my maximum 1.045 m matches 0.739 sqrt 2 of 2303.04066. KNOWN.
- Trap sum: 3.000 to 3.006 on resolved grids at P = 1. Edge solver onsets at q_W (a = 6.755 at Delta 4, 6.882 at 6, 6.27 at 2) match the repo's two codes (6.754, 6.883, 6.263).
- Pure 1/r edge: exact background, separate one-dimensional solver.

## Prior work
- 1412.1830 has the P = 1 hovering condition. 1709.07880 sec. V suggests the small charged object as a clue. 1112.3979 has the critical star. 2402.04552 and 2612.08194 tie small-star energy to weak gravity, without a driven edge.
- The repo already had the trap sum, the heavy limit and rough sphere peaks (why/REPORT.md). What is added here: the exact P = 1 threshold for each edge field, the product rule, and the comparison with shape, strength and star size.
- We found no earlier example of that combination. Searched 27 December 2026: two web searches, six arXiv queries (one malformed, five empty), three usable INSPIRE full-text queries, plus the repo's own two searches of papers citing 1709.07880. This is a light search, not a full one.

## The one forward test: 1/r edge at Delta = 4
Written in LOG.txt before the run: peak 0.946 of q_W, at a = 0.745. Plain q_W would say 1.000, and the best n = 8 to n = 1 trend was unknown.
Run with a copy of the repo's edge code, in edge/.

| a | fold charge, q/q_W | grid | quality |
|---|---|---|---|
| 0.750 | 0.9561 | 112x34 and 136x42 | squared constraint error 5e-3 just before the fold |
| 0.775 | about 0.9596 (slope nearly zero at 0.9598) | 124x38 | 1e-2, then worse |
| 0.800 | about 0.960, extrapolated | 124x38 | poor |

- **Peak about 0.960, near a = 0.79** (NUMERICAL, rough, perhaps 0.003 either way).
- Right: a gap of several per cent, unlike the 1.4 per cent of n = 8 at the same Delta. Wrong in size: 5.4 per cent predicted, about 4.0 found. The position is also off, by 6 per cent, so "a_peak / a(P=1) does not depend on shape" is FALSE for this edge at Delta 4 (1.19 against 1.12).
- This edge is poorly resolved: the star sits at r of about 4000 to 8000. The search for the top failed from a = 0.75 and I did not rescue it.

## What is ruled out, and what is left open
Ruled out as the reason (all miss by more than the gap itself): two-quantum binding balance, flat-space balance, flat-space largest star, the large flat hole.
Open:
1. Derive the product rule, or replace it: solve the critical star in a slightly uneven, accelerating trap to second order. That would settle whether the leftover is a real cross term.
2. Is q <= q_W a theorem for the scalar threshold wherever max A_t/N = 1? Every case here obeys it.
3. Why do +12.2 and -12.1 per cent nearly cancel at Delta 2 for compact edges?
Prediction: 1/r edges never cross 1. At Delta 10 the peak should be near 0.977 or a little above, while n = 8 is above 1.
