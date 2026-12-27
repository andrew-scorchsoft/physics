# K03: how much does the longest chain vary?

27 December 2026. Run by AI. This page covers the length (Q0058). [BUNDLE.md](BUNDLE.md) covers the width and shape of the bundle of longest chains (Q0061). An AI referee [checked both](REFEREE.md), and its corrections are in. It refitted these runs but didn't rerun `chains.cpp`. No specialist has checked either. **This doesn't meet the bar.** It tests numbers that surface-growth (KPZ) theory already predicts. All results are NUMERICAL.

## What we found

- **2+1: the spread of the longest chain grows as T^0.240(1).** The modern KPZ value is 0.2414(2). A 2003 thesis measured 0.240(1) for a square cone. We found no earlier measurement for the round light cone.
- **3+1: we can't tell yet.** For times of 32 and more, a plain power gives 0.171(2). With a constant added, anything from about 0.15 to 0.22 fits, including both 1/6 and the modern 0.1845. So the old low figure, 0.1665(20), isn't evidence that chains leave the KPZ class. Our runs don't confirm the modern value either.
- **The values 1/4 and 1/6 often quoted for causal sets.** In 2+1, 1/4 is ten error bars from our plain fit, and the thesis had already excluded it. In 3+1, 1/6 fits only as well as the others do, and it sits near the bottom of our range.

## Method

[chains.cpp](chains.cpp) scatters points at density 1 and keeps only a moving front of them. It finds, for every point, the exact longest chain from a flat starting surface, with the round light cone. Then it records the variance and skewness of the height over the whole surface. In the language of growth, this is the "polynuclear" model with ball-shaped islands. The link is KNOWN ([PRIOR-WORK.md](PRIOR-WORK.md)).

| | Box side | Longest time | Runs | Points in all |
| --- | --- | --- | --- | --- |
| 2+1 | 1,536 and 1,024 | 256 and 128 | 1 and 3 | about 1.2 billion |
| 3+1 | 160 | 200 and 128 | 2 and 5 | about 4.3 billion |

**Checks**
- Against a comparison of every pair of points: 92,390 points in 2+1 and 61,368 in 3+1, no mismatch.
- No point arrived too late for the moving front in any run used here.
- The long 2+1 run was stopped by hand to free the machine, not because of what it showed.

## 3+1 in detail

| Time | Runs | Variance | Local power, each run |
| --- | --- | --- | --- |
| 16 | 7 | 0.515(1) | 0.163 to 0.171 |
| 32 | 7 | 0.651(2) | 0.166 to 0.178 |
| 64 | 7 | 0.827(5) | 0.160 to 0.185 |
| 128 | 7 | 1.047(7) | 0.157 to 0.195 |
| 181 | 2 | 1.18(1) | |

Joint fits to times of 32 and more, var = A t^(2β) + B:

| Fit | Result | Misfit (χ² / freedom) |
| --- | --- | --- |
| Plain power, B = 0 | β = 0.171(2) | 0.1 / 4 |
| β fixed at 0.1845 | B = 0.057(9) | 0.6 / 4 |
| β fixed at 0.1665 | B = −0.022(10) | 0.0 / 4 |
| Both free | β = 0.165(26) | 0.0 / 3 |

- The start time matters more than the error: from time 23 the plain power is 0.175(1), and from time 16 nothing fits.
- The tiny misfits mean our error bars are too generous there, or that neighbouring times move together. Times within a run aren't independent: neighbours correlate at 0.5 to 0.96, so the misfit isn't a proper test.
- Below time 32, no smooth curve fits well. The spread is under one step, so rounding to whole numbers leaves ripples in the data.
- A positive constant is plausible: rounding alone adds up to 1/12 = 0.083. That's a reason, not a proof.
- In 2+1 the same constant comes out near zero (0.006(5) from time 8, 0.027(12) from time 32), so there a plain power is safe.
- To separate 0.171 from 0.1845 without assuming the constant, the times need to be many times longer.

Skewness in 3+1 is 0.44 to 0.47 from time 23 up. In 2+1 it climbs to 0.42, against 0.42 for a flat start in KPZ.

## What this changes

- Anyone using longest chains as clocks in causal set theory should use 0.24 in 2+1, not 1/4. The difference is small.
- In 3+1, these runs only say 0.15 to 0.22.
- The problem's other route, a proof, is still open.

## Files

`fit_beta.py` makes every table here from `runs/`, and its output is in `fit_beta.out`.
