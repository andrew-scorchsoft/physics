# T18-103: do published left-right models survive the corrected stability rule?

*An AI referee read this line by line on 26 December 2026 and reworked the main claims with its own code. The main results held. Four statements were wrong or too strong, and are corrected below. No second referee has read the corrections, and **no specialist has checked any of this**. The report is in [REFEREE.md](REFEREE.md).*

A model with extra Higgs fields needs its energy to have a floor. Without one, the model could fall to lower and lower energy for ever. Wave 1 (T18-25) showed that the published list of conditions for the left-right model, in arXiv:1907.07153, can approve models with no floor. We asked whether anyone was caught out by it.

**What this doesn't mean.** It's a bookkeeping flaw in the simplest version of some published formulas. It doesn't show that any of these models is wrong in nature, and it predicts nothing to look for.

## Answer

**Nobody we could test was caught out by the list. But three other published sets of couplings have no floor, for simpler reasons.**

- **The idea as intended is FALSE.** Every printed benchmark that relied on the list is stable. That covers two papers, 1907.07153 itself and 2012.13686. We have a proof for each point, not just a search. For 2012.13686 it needs one coupling, rho4, that the paper never prints. The proof assumes rho4 obeys the limit in the paper's own Appendix B.
- **Taken literally, one square of a plot does fail.** The list goes wrong in a hair-thin strip of one of the four planes plotted in 1907.07153. One 0.1-wide square there is coloured as bounded, and the potential at that point has no floor. It carries no physical weight, because a negative alpha3 already spoils that part of the plane.
- **Three papers that did not use the list print couplings with no floor.** They are 2612.12540, 1401.3345 and an appendix of 2501.14669. Each has an exact field direction in which the quartic energy is negative. In 2612.12540 the whole scanned range fails. **1401.3345 says its numbers "were chosen somewhat arbitrarily"**, to compare computer programs, so nothing there is claimed about nature.
- **A shorter four-line rule has been quoted as if it were enough.** 2506.09319 says it "ensures" a floor. It doesn't in general, because it never mentions the coupling lambda4. In fairness, it's enough if both bidoublet fields are taken positive and every quartic coupling is positive, as that paper assumes. The fall is in the direction where one of them is negative.
- **We also have a complete rule** for the region where the model has the right kind of vacuum.

"No floor" always means at tree level, with the couplings as printed. Quantum corrections could change the picture at very high field values.

## Exact claims

| # | Claim | Status |
|---|---|---|
| 1 | Every printed benchmark of 1907.07153 (sec. 6, eq. 7.1) and 2012.13686 (Table 2, and its scan) has a floor. For 2012.13686 this is on condition that \|rho4\| <= rho2 + (rho3 - 2 rho1)/2, which the paper's Appendix B asks for. It never prints rho4 | PROVED, with that condition |
| 2 | In the (alpha3, lambda1) plane of 1907.07153 Fig. 2, the points (-4, 3.1) and (-3.7, 2.6) pass the list and have no floor | PROVED |
| 3 | The paper colours the first of those squares unbounded and the second bounded | NUMERICAL. The paper doesn't print the grid, so we inferred it |
| 4 | The benchmark of 2612.12540v1 and every point of its scan (Table 2) have no floor | PROVED |
| 5 | The parameter settings in the last appendix of 1401.3345v2 have no floor | PROVED |
| 6 | The three couplings in 2501.14669, Appendix D, give a two-doublet potential with no floor, and the paper's test for this is not enough | PROVED |
| 7 | Running those couplings upwards at one loop doesn't repair them at any scale from 1e10 to 1e18 GeV | NUMERICAL |
| 8 | The limits on the quartic couplings printed in 2506.09319, eqs. (5.5) to (5.9) and (5.11), allow points with no floor, although the text says eq. (5.8) ensures one. The fall is at kappa2 < 0 | PROVED |
| 8a | Our earlier version of claim 8, "inside every printed limit (5.4) to (5.11)" | FALSE. The point breaks eq. (5.4), a limit on the mass terms |
| 9 | Theorem A in `PROOF.md`: a necessary and sufficient rule when rho1 > 0, rho2 >= 0, rho3 >= 2 rho1 and \|rho4\| <= rho2 + (rho3 - 2 rho1)/2, with beta = 0 and real alpha2 | PROVED |
| 10 | T18-103 as intended: some benchmark chosen with the list has no floor | FALSE for the papers we could test |

## The failures, one by one

**2612.12540v1** (dark matter in a left-right model with three fermion triplets, arXiv only). The benchmark has lambda1 = 0.124, lambda2 = 0.75, lambda3 = 0.4 and lambda4 = -1. At P = diag(7, -2), with no triplet field, the quartic energy is -282521/250. The two light Higgs masses the paper wants (95 and 125 GeV) come out of the printed numbers at 96.5 and 124.8 GeV, so we are reading the couplings as the authors do. The paper doesn't mention a stability check. At fixed lambda1 to lambda3 a floor needs |lambda4| below about 0.485 at the benchmark. Making lambda4 that small hardly moves the masses, so the light-Higgs part may be easy to repair. We didn't check its dark-matter results.

**1401.3345v2** (the FeynRules model file, Comput. Phys. Commun. 203 (2016) 18). The appendix with parameter settings has lambda1 = 0.118, lambda2 = 0.2, lambda3 = -0.234 and lambda4 = 0. At P = diag(1, i) the quartic energy is -258/125. **In fairness, those numbers were chosen to compare computer programs, not to describe nature.** Section 5.3 says they "were chosen somewhat arbitrarily", asking only for a sensible Higgs mass and heavy gauge bosons within reach of the LHC. The paper says nothing about stability, and comparing programs at tree level doesn't need a floor. The warning is only for anyone who borrows them. Keeping its alpha1 = alpha2 = 0.5, the assumed vacuum isn't even a local minimum (NUMERICAL): one squared mass is -0.81 TeV².

**2501.14669v2** (Phys. Rev. D 112, 015004), Appendix D, Fig. 4. At 1e10 GeV the couplings are 0.0078, 0.30 and -0.30. The paper reads "vacuum stability" from lambda1 + 2 lambda2 + lambda3 > 0. The exact test is lambda3 > -2 sqrt(lambda1 lambda2) = -0.097. **In fairness, the main text says this appendix "has little to no bearing on our DM phenomenology"**, and it sends readers to 1907.07153 and 1811.06869 for full conditions. The vacuum would probably live a long time (rough estimate). So the word "stability" is wrong, but the main results aren't touched. With +0.30 in place of -0.30, the same running stays stable.

**2506.09319v2** (JCAP 11 (2025) 034), eq. (5.8). It lists lambda1 >= 0, rho1 >= 0, rho1 + rho2 >= 0 and rho1 + 2 rho2 >= 0, and says they "ensure this potential is bounded from below". Its potential includes lambda4, which is scanned over positive values.

- **What the paper means by "this potential"** is a polynomial in kappa1, kappa2 and v_R only, with every quartic coupling positive. If kappa1 and kappa2 are both positive too, that polynomial can't go negative, and the sentence is fine.
- **Our point needs kappa2 < 0**, which is the angle theta2 = pi. The paper's Appendix A goes from sin(theta2) = 0 straight to theta2 = 0 and skips it. That direction is physical, so the potential does fall for ever there.
- **Our point breaks eq. (5.4),** 0 <= mu_i² <= 4 pi v_h². At the paper's v_R = 10 TeV it has mu3² of about -3.0 x 10⁷ GeV², where (5.4) allows 0 to 7.6 x 10⁵. But with the signs as printed, no point with positive couplings and this vacuum can meet (5.4) for mu3. With the other sign it would need rho1 below about 0.0076, and the samples in Fig. 1 have rho1 of roughly 0.04 and up, by our reading. So (5.4) can't have been applied as printed.

We can't say how many of its 19,813 points fail, because the points aren't published. From the spreads in its Fig. 1 we estimate 10 to 18%, treating the couplings as unrelated. The paper itself says lambda2 to lambda4 matter little for its signal, so its main result may well survive.

**2312.11045** (PTEP 2024, 033B04), eq. (54). It scans lambda2, lambda3 and lambda4 from -10 to 10, subject to "all theoretical constraints discussed on Ref." 1604.06987. That paper prints the same four lines and calls them only "necessary". If nothing more was applied, about 99% of an even spread of allowed points has no floor (NUMERICAL). We can't tell what was applied.

We would change our mind about any of these if the authors point to a condition or a sign convention we missed.

## What passed

Thirteen more printed points have a floor, by the same proof: 1909.02018 (four), 2212.05829 (six), 2202.11638, 1604.06987 and 1712.05351 (one each). 1909.02018 and 1811.06869 say they also checked numerically, and so does 2609.38431, whose model we didn't test. The starting points of 1811.08789 are safe by sign.

So ten papers print a full set of couplings that we could test (all but rho4, in the case of 2012.13686). Three fail. None of the three reports a complete stability check.

## Journal versions against arXiv, for the six rules in wave 1

| Paper | Journal version |
|---|---|
| 1907.07153 | Opened (JHEP 12 (2019) 137, eq. 4.23). Same list |
| 2111.08582, restated in 2605.20794 | Both opened (JHEP 03 (2022) 065, eqs. 4.13 and 4.14; PRD 114, 055007, eq. 12). Same. "Necessary and sufficient" is still there in the second |
| 2606.26752 | Opened (PRD 114, 115028, eqs. 22 and 23). Same, wording included |
| 2011.11262 | Opened in wave 1, with its erratum |
| 2203.11462 | **Could not open** (IJMPA 38, 2350164). The publisher asks for a browser check |
| 2002.08758 | **Could not open** (IJMPA 36, 2150093). Same reason |
| 2206.05024 | INSPIRE lists no journal version |

We also opened the journal versions of 2501.14669, 2506.09319 and 2312.11045. They match arXiv on the points above. The erratum to 2312.11045 only changes an affiliation. We did not open the journal version of 1401.3345.

## What it means for unification

Little. Left-right models are a step on the way to SO(10), and this is a check on how such models are built. It isn't evidence for or against any of them. The useful lesson is practical: check the bidoublet on its own first. All three failures show up there or in its two-doublet limit, and one line of algebra finds them.

**Nothing here can be observed.** A potential with no floor makes no prediction to test. The rough decay estimates (a bounce action of about 65 for 2612.12540, where about 400 is needed for a vacuum as old as ours) are tree-level and only show that long life can't be assumed.

## How to check it

From `scripts/`, with Python, numpy, scipy and sympy:

- `python verify.py` (about 3 seconds) checks every PROVED claim in exact fractions, then the planted failures and the running.
- `python theorem.py` tests Theorem A by brute force, with a planted fault (about 30 seconds).
- `python benchmarks.py` tests all 20 stable points two ways.
- `python shortrule.py` and `python modelfile.py` cover the four-line rule and 1401.3345.
- The referee's own code, which shares nothing with ours, is in `referee/`.
- `python planes.py`, `python running.py` and `python repair.py` cover the plotted planes, the running and possible repairs.
- `python figure.py FOLDER` reads the colours in 1907.07153 Fig. 2 (about 3 minutes). You need to download that paper's source first.

By hand, for 2612.12540: put P = diag(7, -2). Then Tr P†P = 53 and det P = -14, and three terms give the answer.

## Limits

- Theorem A needs beta = 0 and real alpha2, and says nothing when rho2 < 0.
- We searched papers' text by script for printed couplings, then read about 45 by eye. Couplings that appear only in a figure would be missed.
- Several papers print only some of their couplings (for example 1805.06910 and 1705.05358). We couldn't test those. 2403.07756 cites the list and prints a full set of default inputs, but as masses and mixings with a complex phase, not as couplings. We didn't test it either. It doesn't say it used the list to choose them.
- Everything is tree level except the one-loop running in claim 7.

## Earlier work, and what we searched

Searched on 26 December 2026: all 35 papers INSPIRE lists as citing 1907.07153, a pool of 396 papers (those citing eleven related papers, plus "left-right" titles since 2015), arXiv title and abstract queries, two web searches for comments or corrections, the INSPIRE errata links, and the lists of papers citing the five discussed above (titles only).

- **1907.07153**, **2109.01671** and **2211.08445** are the closest work on stability rules for these models. **1811.06869** studies the vacuum numerically.
- The bidoublet test that catches 2612.12540 and 1401.3345 is KNOWN. It is already in the 1907.07153 list. So is the two-doublet test that catches 2501.14669, which is textbook.
- **1508.02323** (Bonilla, Fonseca and Valle, section 3) has the complete rule for a simpler model, with one doublet and one triplet. The closed form in our corollary has the same shape: two end tests, plus a square-root line that applies only when a turning point lies inside. So our closed form applies their kind of argument to another model.
- We found no earlier example of anyone pointing out these particular failures, or of the closed form in the corollary to Theorem A for this model. Theorem A extends Theorems 1 to 3 of `explorations/wave-1/t18-25`.

Nothing has been sent to any author.
