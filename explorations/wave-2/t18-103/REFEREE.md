# Referee report on T18-103

Written 26 December 2026 by a fresh reader who had no part in the work. The four claims were attacked from the papers alone, with new code, before the folder was opened.

## Verdict

**The main results hold. Four statements need changing.** Every claimed failure is real at tree level, in the authors' own conventions. Theorem A and its corollary are correct. The faults are one false "inside every limit" check, one false sentence in `DEAD-ENDS.md`, one coupling the paper never prints, and missing fairness notes for 2506.09319 and 1401.3345.

## Best attack

I tried three things: a different reading of the couplings, printed statements that excuse the point, and running couplings that mend it.

- **2612.12540.** Its printed mass matrix follows from its printed potential, sign of lambda4 included. My two-field estimate from its benchmark gives 96.5 and 124.6 GeV, the two Higgs masses it wants. So there is no other reading. The sign of lambda4 doesn't matter anyway, because swapping the sign of one bidoublet entry reverses it.
- **2501.14669.** I ran the couplings up at one loop with my own code. The result matches the paper's Fig. 4 and stays without a floor from 1e10 to 1e18 GeV.
- **2506.09319.** This attack got somewhere. The witness is outside one of the printed limits, and the paper's sentence is narrower than the folder says. The counterexample to eq. (5.8) still stands.

## Claim by claim

| Claim | Verdict | Label | How checked |
|---|---|---|---|
| 1a. The 1907.07153 list isn't sufficient | Holds | PROVED | Own coding of the list. 183 of 9,899 random sets that pass it have no floor |
| 1b. That paper's two benchmarks have a floor | Holds | PROVED | Own minimiser, two methods, then the written argument |
| 1c. The five benchmarks of 2012.13686 have a floor | Holds if reworded | PROVED, given a bound on rho4 | As above. The paper doesn't print rho4 |
| 2a. 2612.12540, benchmark and whole scan, has no floor | Holds | PROVED | Own exact witness and own bound for the scan box |
| 2b. The 1401.3345v2 settings have no floor | Holds, with a fairness note | PROVED | Own exact witness |
| 2c. 2501.14669v2, Appendix D, has no floor | Holds | PROVED | Own exact witness, own running (NUMERICAL) |
| 3. Theorem A and the closed form | Holds | PROVED | Own derivation first, then line by line, then own code |
| 4. Eq. (5.8) of 2506.09319 doesn't ensure a floor | Holds if reworded | PROVED | Own witness, then theirs |

### Claim 1

- For the two benchmarks of 1907.07153 the lowest V4/(sum of squared fields)² is 0.609 and 0.0096. For the five of 2012.13686 it runs from 8.0e-6 to 0.0173. The direct 20-field search and a separate scan over orbit variables agree on all seven.
- **rho4 is missing from 2012.13686.** Its Table 2 caption and its scan box list the couplings that are set to zero, and rho4 isn't one of them. `LOG.md` section 3 says "r4 = 0" as if printed, and `benchmarks.py` sets it to zero without saying so. The points have a floor for |rho4| up to 0.96 (BP1 to BP4) or 1.5 (BP5). The paper's own Appendix B asks for exactly that, so the claim survives, but it is conditional.
- The two plotted squares of 1907.07153 are right. My rule gives -0.0034 and -0.0035 there, while my coding of the list passes both. I reran `figure.py` and got the same colours: unbounded at (-4, 3.1), bounded at (-3.7, 2.6).

### Claim 2

- **2612.12540v1.** At diag(4, -1), V4 = -28641/250. For the scan, at e = 1/2 the bidoublet part is at most 0.13 + 2.1/4 - 0.9 = -0.245, whatever the rest is. The paper never mentions vacuum stability or a floor. There is one arXiv version and no journal version.
- **1401.3345v2.** At diag(1, i), V4 = -2.064. A second direction, diag(1, -1) with a triplet, also goes negative. The assumed vacuum is a saddle: I get squared masses of -0.812, 0.726 and 2.415 TeV², as the folder says. Version 1 doesn't have this appendix.
- **2501.14669v2.** V4 = -168/625 from the potential as printed. The printed running equations use the same normalisation, so the couplings mean what the folder says. The paper does claim stability here, and its test isn't the right one. Version 1 has the same numbers.

### Claim 3

Every step of Theorem A follows. I had derived the same rule before reading it. The points most likely to hide a slip are all right:

- |z| = 2|det P| and |Tr RR| = 2|det R|, so the eigenvalues used in Step 2 are correct.
- The lower bound on the triplet part is a square plus AB times a bracket linear in pq, and both ends are non-negative on the stated region.
- Equality is reached with one nilpotent triplet, so "only if" holds with a strict sign.
- In the corollary, g is convex for k < 0, and the turning point, its condition and its value are all correct.

Own tests: 249 random sets, the rule against a 20-field search, no mismatch. 4,000 random sets, my closed form against the rule, no mismatch. The theorem is only for real alpha2 and beta = 0, as it says.

### Claim 4

Eq. (5.8) has no lambda2, lambda3, lambda4 or alpha in it, so it can't promise a floor. The JCAP version has the same words. I found my own counterexamples both with kappa2 < 0 and with both kappas positive (lambda1 = 0.129, lambda3 = -1).

## Faults

1. **README claim 8, `PROOF.md` last section, `shortrule.py`, `verify.py` part 4, `LOG.md` section 6: "inside every printed limit (5.4) to (5.11)" is FALSE.** Eq. (5.4) is 0 <= mu_i² <= 4 pi v_h², and `limits()` never tests it. At the paper's v_R = 10 TeV the witness has mu3² = -3.0e7 GeV², and the limit is 7.6e5 GeV². Even with the other sign, (5.4) would need rho1 below about 0.0076. The paper's own samples have rho1 of roughly 0.04 and up, by the folder's reading of its Fig. 1, so (5.4) can't have been applied as printed. Say "inside every printed limit on the quartic couplings, (5.5) to (5.9) and (5.11)", and mention (5.4) separately.
2. **2506.09319 needs a fairer description.** "This potential" in the paper is the polynomial in kappa1, kappa2 and v_R only. The paper also takes every quartic positive. If kappa1 and kappa2 are both kept positive as well, that polynomial can't go negative. The witness needs kappa2 < 0, which is the angle theta2 = pi. The paper's Appendix A goes from sin(theta2) = 0 straight to theta2 = 0 and so skips it. That direction is physical, so the claim stands, but the README should say so.
3. **`DEAD-ENDS.md`, first bullet, is FALSE as written.** It says that in the good-vacuum region the list can fail only if lambda3 < 2|lambda2| and alpha1 < -alpha3/2. The corollary proves that only for alpha2 = lambda4 = 0. The folder's own plotted squares break it (lambda3 = 3, lambda2 = 1/2). So does my example in `referee/ref_run4.py`. The sentence "So in this region an error needs..." in `PROOF.md` should repeat the condition.
4. **2012.13686 and rho4**, as above: README claim 1, `PROOF.md` ("safe" section), `LOG.md` section 3 and `benchmarks.py`.
5. **1401.3345: quote the paper.** Section "Comparing MLRSM results in matrix element generators" says the values "were chosen somewhat arbitrarily", asking only for a sensible Higgs mass and gauge bosons in LHC reach. The README says roughly this lower down, but the headline bullet doesn't. Tree-level code comparisons aren't affected by a missing floor.
6. **Credit.** The three-line form of the corollary (two end tests, plus a square-root line that applies only when a turning point lies inside) is the form of Bonilla, Fonseca and Valle, 1508.02323, section 3, for one doublet and one triplet. The folder doesn't mention it. The closed form here is an application of that method to another model.
7. **Small.** The words quoted from 2312.11045 are "all theoretical constraints discussed on Ref.", not "discussed in". The README's "No referee has checked this" line needs updating after the fixes.

## Earlier work

Searched on 26 December 2026: INSPIRE's 35 papers citing 1907.07153 (titles, and the source of those that treat this model), three web searches on corrections, exact conditions for this model, and errata or comments on the three papers. No erratum is listed on INSPIRE for any of the six papers named in the claims.

- **1907.07153v2 and JHEP 12 (2019) 137, section 4.** Has the bidoublet test that catches 2612.12540 and 1401.3345 (KNOWN), and a list for alpha2 = beta = 0 called "necessary and sufficient". It doesn't scan the angle between the ends, which is the gap.
- **1508.02323, section 3.** Complete rule for the triplet seesaw, one doublet and one triplet. Same shape as the corollary, not this model.
- **2109.01671.** Orbit-space rules for a bidoublet with left and right *doublets*, not two triplets.
- **2612.22567.** A sufficient bound for a different left-right model.
- **2501.14669's failing test** is the textbook two-doublet condition (KNOWN).

We found no earlier example of Theorem A for the bidoublet with two triplets, or of anyone pointing out these three failures.

2403.07756 cites the list and prints a full set of default inputs as masses and mixings. The couplings follow from its formulas, with a complex alpha2. The folder doesn't list it among the papers it couldn't test. It didn't use the list to choose them, so claim 1 isn't affected.

## What I didn't check

- The 13 other stable points: I reran the folder's script but didn't check the numbers against those papers.
- 2312.11045's scan percentage and the 10 to 18% estimate for 2506.09319. Both are model-dependent and labelled as estimates.
- Journal versions of 1401.3345 and 2501.14669. I opened those of 1907.07153, 2012.13686 and 2506.09319, and the points above match arXiv.
- Loop corrections, beyond the one-loop running for 2501.14669, and the vacuum lifetime estimates. For 2612.12540 loops with alpha3 = 4 could matter far above v_R, so "at tree level" must stay in every statement.
- The 396-paper pool.

## Code

In `referee/`: `ref_potential.py` (potential and two minimisers), `ref_run1.py` (all printed sets), `ref_run2.py` (exact witnesses and running), `ref_run3.py` (list, Theorem A, closed form), `ref_run4.py` (checks made after opening the folder). The folder's own scripts all ran and match the numbers in its README.

## In plain words

Some published particle-physics models have energy formulas that, taken at face value, let the energy fall for ever. Three papers' printed numbers do that. It is a bookkeeping flaw in the simplest version of the formula. It doesn't show that the models are wrong in nature, and it predicts nothing to look for.
