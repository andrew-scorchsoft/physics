# Log

> **Correction, 26 December 2026.** Steps 2, 3 and 4 below used the wrong formula, so their limits of 33 to 35 micrometres are **FALSE** as limits on the fat graviton. We cubed the whole bracket. The paper (hep-ph/0611223, eq. 17) cubes inside the exponential: 1 - exp(-(0.914 r/L)^3). That one peaks at r = L, as the paper says it should. Ours peaks at 0.83 L, and we never checked. A referee found it. The blind check missed it because we gave that agent the wrong formula. Step 1 doesn't use the formula, so it stands. The redo is at the end.

## 26 December 2026: plan, written before any fit

**Question.** How big can Sundrum's fat graviton be, given the 2020 University of Washington data? The last published limit we found is 98 micrometres, from 2006 data.

**Data.** J. G. Lee's thesis (University of Washington, 2020): appendix A.1 lists 95 runs with three torques each. Chapters 4, 5 and 11 give the geometry, masses, errors and fitting recipe.

**Force.** The same formula as the 2006 limit (hep-ph/0611223, eq. 17): Newton's force times (1 - exp(-0.914 r/L))^3, where L is the size. It peaks at r = L. Written out, it's Newton minus a sum of forces of the form exp(-br)/r^2, and each of those is an average over ordinary Yukawa forces. So the published apparatus formula works unchanged.

**Step 1, must pass before step 2.** Reproduce the thesis:
- Newton alone: chi-squared 274.99 for 285 degrees of freedom, with the fitted gap offset, edge cut and scale near the thesis values.
- Yukawa fits, table 11.4, ranges from 10 to 200 micrometres: best strength within 0.3 of its published error, and the error itself within 15%.
- If this fails and we can't find an ordinary reason, stop and say so.

**Step 2.** Scan L from 5 to 150 micrometres, with the offsets free. The limit is where chi-squared rises 6.17 above its best value, the thesis's own rule. Also quote 3.84, the usual 95% rule for one number. The first is the headline because it's more cautious.

**What would settle the claim** (T16-101 says the limit falls below 60 micrometres but stays above 20):
- Above 60: the claim is false, and the old limit barely moves.
- Below 20: the claim is false in a better way, and the window closes.
- We must also report where the data prefer L to sit, not only the limit.

**Known weak points, listed first.** The formula is one guess at the shape. Sundrum gave a sketch, not an equation. His 20 micrometres is an order-of-magnitude argument.

**Checks.** Plant a fat graviton and recover it. Compute the torque a second way. Give a fresh agent the question without the answer.

## Step 1: reproduce the thesis. Passed on the third try

1. **First try, failed.** The Yukawa strengths came out 1 to 1.5 of their error bars away, and chi-squared was 13 too high.
2. **Cause one.** Gaps listed in the thesis table are 4.1 micrometres smaller than the same points in the paper's figure 5, for all 19 isolated points. That is what you'd get if the table left out the glue films, or allowed 10 rather than the fitted 14.1 for foil and glue. We don't know which, so we run both (cases A and B). With this fixed: 0.36 of an error bar away. Still a narrow fail against our limit of 0.3.
3. **Cause two.** The thesis corrects for the pendulum hanging off centre, run by run, but doesn't list the distances. The fitted curve in figure 5 carries the correction. It takes four values, in four stretches of runs. We had looked it up by gap instead of by run.
4. **Final.** Newton chi-squared 275.51 (published 274.99). Yukawa strengths from 10 to 200 micrometres agree to 0.05 of an error bar, and the error bars to 3%.

We tuned these two things to match Newton's curve and the published Yukawa table. Neither was tuned to the fat graviton, which hadn't been run yet.

## Step 2: first scan. Not yet checked by anyone

- Newton's law fits best. No fat graviton is preferred at any size from 5 to 150 micrometres.
- Limit at a rise of 6.17: 32.7 micrometres (33.0 in case B). At 3.84: 30.0. Offsets at the limit are ordinary.
- The kill rule was a limit above 60 or below 20. It falls between, so the idea is neither killed nor found.
- Still to do: a second way to compute the torque, plant and recover, a blind agent, a referee, a final literature search.

## Step 3: my own checks

- **Torque, second way** (`direct.py`): adding up the pull between points in ordinary space matches the main code to 1 part in 100,000, for Newton and for sizes of 33 and 60 micrometres.
- **Plant and recover** (`plant.py`): see `results/plant.txt`.
- **Changing the assumptions** (`sensitivity.py`): the limit moves between 31 and 38 micrometres. It is 38 to 41 if the closest runs are dropped, 44 with only the early runs, and 54 without the 120 signal, which carries nearly all the power.

## Search for earlier work, 26 December 2026

We found no earlier fit of this force shape to data after 2006. But switching gravity off has been limited with newer data for two other shapes, both near 27 micrometres, and those deserve the credit:
- Braccini et al., arXiv 2611.38148 (27 November 2026), section V.A. They point out that a Yukawa force of strength -1 is gravity from smeared-out masses, and read the limit off Lee et al.
- Chen, Qin, Tan and Shao, Phys. Rev. D 99, 104008 (2019). HUST 2015 data, "nonlocal" gravity, 27 micrometres. We could read only the abstract.
Someone still predicts this effect: Danielsson and Giri, arXiv 2606.20942, say gravity shuts off near 10 micrometres and link it to Sundrum's idea.
Cross-check: our code run on the strength -1 case is in `results/cross_check.txt`.

## Step 4: blind check, agrees

A fresh agent got only the question, the paper and the thesis. It wrote its own code (`blind-check/`).
- Newton fits best. Limit 32.7 micrometres when matched to the thesis's level for the 120 signal, 34.7 when using the stated geometry as it stands.
- It found the same 4 micrometre mismatch in the gap table and the same missing off-centre distances.
- **New from this check:** the thesis's 120 signal sits a steady 1.3% below what the stated masses and shapes give. We had put all of that down to the pendulum being off centre (38 to 53 micrometres). The blind agent uses smaller distances (6, 27 and 38) plus a flat 1.3% cut. Nobody has pinned down which is right. It moves the limit by about 2 micrometres, so we should quote the weaker figure, 35.
- Slip of ours: we reused a folder holding old galaxy scripts. The agent noticed and didn't open them. They have nothing to do with gravitons, so the check was still blind.

## Step 5: the referee, and the redo with the right formula

A fresh agent, told to break the claim, found the wrong formula. We checked the paper's source ourselves and it's right: 1 - exp(-(0.914 r/L)^3) peaks at 0.9996 L. It also computed the limit with its own code (`referee/`).

- **Newton still fits best.** Limit 91.6 micrometres at a rise of 6.17 (92.3 in case B), and 86 at 3.84. The referee got 91.
- **By our own rule the claim is FALSE.** We said the limit had to land below 60.
- Torque checked against a real-space sum again: agrees to 1 part in 50,000 or better at 56 and 100 micrometres. At 300 the effect is too small to compare.
- Planted 115 micrometres: found in 98% of 60 tries. Planted 92: wrongly excluded in 1.7% of 120.
- With no fat graviton, fake data give a typical limit of 100, so ours was a little lucky (1 in 10).
- Changing the assumptions moves it between 88 and 104 micrometres, 113 with only the early runs or without the closest, and 137 without the 120 signal.
- The referee's rough scaling couldn't reproduce the paper's 98 from 2006, so treat the gain from 98 to 92 as unproven. We don't have the 2006 data.

## Step 6: blind check again, from the source this time

The blind agent fetched the paper's source and read the formula itself. It reached the same reading, and wrote new code (`blind-check/`). Limit 91.5 micrometres matched to the thesis's level for the 120 signal, 95.0 with the stated geometry. Newton fits best. It wouldn't call this an improvement on 98, and nor do we. We quote 95, the weaker one.

**Lessons.** Check a copied formula against what its source says about it. Give a blind agent the source, never your copy of it.
