# Log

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
