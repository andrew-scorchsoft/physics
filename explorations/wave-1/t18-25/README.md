# T18-25: which published stability rules for Higgs potentials are wrong?

A model with extra Higgs fields only makes sense if its energy has a floor. Without one, the model could fall to lower and lower energy for ever. Papers give lists of inequalities on the couplings and call them "necessary and sufficient": pass the list and there is a floor, fail it and there isn't. We checked ten such lists and found six that give wrong answers.

## Answer

**The claim is true. PROVED, by exact counterexamples.** The claim needed two wrong lists. As printed on arXiv, six of the ten fail on whole regions of couplings, not just at special points. Five of the six let through models with no floor. The sixth throws out good models. Its authors widened it in a 2025 erratum, and the corrected version still throws out some good ones.

We also give a proved complete rule for one model, the alternative left-right model that comes from E6 unification (`PROOF.md`, Theorem 1).

| Paper | Its claim | What we found |
|---|---|---|
| 2203.11462v6, two doublets | Theorem 1, "if and only if" | Passes unstable potentials |
| 1907.07153v2, left-right model | "necessary and sufficient", boxed list | Passes unstable potentials, through two separate gaps |
| 2111.08582v2, alternative left-right model | Boxed list. 2605.20794 calls such conditions "necessary and sufficient" and restates them | Passes unstable potentials when l2 < 0. Correct when l2 >= 0 |
| 2206.05024v1, compact 341 model | "necessary and sufficient", "in any direction in the field space" | Passes unstable potentials |
| 2002.08758, longer list for the same model | The same | Rejects stable potentials. Read literally, it also passes unstable ones |
| 2606.26752v2, scotogenic model with a singlet | "necessary and sufficient", eq. (bfb) | Passes unstable potentials |
| 2011.11262v2, Higgs and two real singlets | "if and only if", final conditions | Rejects stable potentials. The journal erratum fixes part of this |
| 2001.08550v2, 331 model | "necessary and sufficient" | Edge failure only: at couplings where the quartic part is exactly flat, the model's own cubic term removes the floor |
| 1907.01963v2, 1508.02323, 1404.2640 | Three doublets, triplet seesaw, Georgi-Machacek | No failure found (NUMERICAL, 5,500 random points each) |

The two 341 papers count as one list.

There is no single cause. In the two-doublet and both left-right papers, the worst direction is a compromise between pieces of the potential, and the list tests only simpler directions. The short 341 list leaves out four couplings. The scotogenic list tests too few directions. The singlet list drops a case.

## The corrected rule

For the alternative left-right potential, put G = min(r1, (r1+r2)/2), m = a1+(a2+a3)/2 and d = |a2-a3|/2. The energy has a floor in the strict sense (V4 > 0) exactly when

1. l1, l1+l2, r1 and r1+r2 are all positive,
2. m - d + sqrt(l1 G) > 0, and
3. if l2 < 0 and d² l1 < G l2², also m + sqrt((l1+l2)(G + d²/l2)) > 0.

The published list is 1 and 2. Part of line 3 was known. Two papers on closely related potentials, 2109.01671 and 2211.08445, already test the far end of the angle range, m + sqrt((l1+l2)G) > 0. We found no earlier example of the formula for a worst direction strictly between the ends. Our example (l1,l2,r1,r2,a1,a2,a3) = (1,-49/100,1,2,-7/10,1/5,-1/5) passes the published list and both end tests, yet V4 = -151/6400 in one direction.

## The left-right model has two gaps

- The list misses compromise angles of the bidoublet field. We prove one missing condition (Theorem 2).
- The paper assumes, "using the above symmetry arguments", that the two triplets are equal at the worst point. The first referee found an exact counterexample. With alpha3 = 5 and the other couplings in `PROOF.md`, every direction with one triplet or two equal ones is safe, but an unequal pair gives V4 = -12973787/62500000.

Theorem 3 proves that three kinds of triplet direction are enough to test when alpha2, beta and r4 are all zero. The three kinds aren't enough once r4 isn't zero: the second referee found an example where a different pair is lower (NUMERICAL, in `PROOF.md`). We don't have a complete list of inequalities for this model.

## In fairness

- **2111.08582 and 2605.20794.** The scan in 2605.20794 takes a1+a2 and a1+a3 positive. We prove the published list is right there, so this gap doesn't affect its scan. The first paper states its list as the requirement for the quartic potential. The words "necessary and sufficient" are in the second.
- **1907.07153.** The paper sets alpha2 and beta to zero and says so. Our examples respect that. The failure is rare (7 of 945 accepted points in one scan).
- **341 papers.** They ask for the list "together with" positive masses. The mass formulas in 2002.08758 make l7, l8 and l9 positive. Our unstable example has l8 = -3, so the full set of demands would reject it. The fault is in the statement that the list alone is enough. The longer list splits into cases "If l6 and l7 > 0" and "if l5 or l6 < 0", which looks like a misprint. If all its conditions always apply, it rejects our unstable example, and its only certain fault is rejecting stable potentials.
- **2606.26752.** Every input coupling in its scan is positive, so the gap doesn't affect the scan's starting points. We didn't check the couplings after running to higher energy.
- **2203.11462.** The theorem is about V4 >= 0 with real couplings, and our example is inside that. We found no failure when L6 = L7 = 0.
- **2011.11262.** The authors published a correction themselves (Theor. Math. Phys. 222 (2025) 522). We read its Russian original and the Russian journal article. The correction accepts our first example. A second stable example is still rejected.
- **2001.08550.** "Edge failure only" assumes that the test for aligned fields always applies. The paper demands it when all three zeta' couplings vanish, but leaves it out of the closing sentence for the case where none do. Read literally, that sentence fails on an open region too. We think the authors meant the test throughout. The full 331 conditions are treated in 2509.18250.

We would change our mind about any row if the authors point to a condition in the paper that excludes our example, or to an erratum that does.

## Does it matter for unification?

Modestly. For both left-right models there are couplings that pass the published list, give a vacuum of the wanted shape with no tachyons, and still have no floor (NUMERICAL, in `verify.py`, with toy vacuum sizes). The alternative left-right point also meets the unitarity bounds of 2605.20794. So the lists can approve a sick model. This is a check on model building. It isn't evidence for or against any unified theory.

## How to check it

- `python scripts/verify.py` takes seconds. It rebuilds every counterexample in exact arithmetic. Only the vacuum masses and the unitarity check are numerical.
- `python scripts/audit.py 300 1` runs the random comparison, including three planted errors it has to find.
- `scripts/referee/` and `scripts/referee2/` hold the two referees' separate checks. `PROOF.md` has the proofs. `REFEREE.md` and `REFEREE-2.md` are the reports.

**Who has checked what.** Both referees were AI agents that hadn't done the work. No specialist has read any of it.

- **Checked by both:** Theorem 1 and its corollary. The second referee found no wrong step and no counterexample.
- **Checked by the second only:** the full proof of Theorem 3, which was written after the first report.
- **Checked by the first only:** Theorem 2, a failure of each of the six lists, and the scan ranges quoted from 2605.20794 and 2606.26752.
- **Not checked by any referee:**
  - the alternative left-right example printed above, which replaced an earlier one after the first report. `verify.py` checks it exactly
  - our reading of the 2025 erratum to 2011.11262, and the second example it still rejects
  - our copies of the three lists with no failure found. The first referee ran our script on them but didn't retype them
  - the vacuum masses and the unitarity check. The first referee only ran our script, as it stood then
  - the flat-direction failure in the 331 model, for the same reason
  - the side remark in `LOG.md`, section 7, on the k = 0 test of 2109.01671
  - the changes made after the second report

## Limits

- The ten papers were hand-picked, and three already looked wrong before the test was fixed. This says nothing about how common such errors are.
- We read arXiv versions, not journal versions, except for 2011.11262. On 2026-12-26 INSPIRE listed no erratum for the other failing papers.
- Edge failures were checked only for the 331 paper.
- Everything is at tree level.

## Closest earlier work

- **Kannike, 2109.01671v3** covers a more general bidoublet and doublet potential. It gives necessary conditions at each fixed ratio k and separate sufficient ones, and says the full set "becomes very complicated".
- **2211.08445, Appendix B** tests both ends of the angle range and calls the result the "full set" of conditions. Our example shows it isn't sufficient. In fairness, the paper doesn't say "necessary and sufficient", and we haven't checked its scans.
- **Tooby-Smith, 2603.08139** found and formally checked the error in the 2006 two-doublet rule.
- **Bonilla, Fonseca and Valle, 1508.02323** corrected the first triplet seesaw rule.
- **Faro and Ivanov, 1907.01963** corrected a three-doublet rule and gave the overlap method.
- **Kannike, 2401.15126** explained the two-singlet slip, in a later note by an author of 2011.11262. The remaining fault in the erratum is the same one: the Higgs coupling can be positive in some singlet directions and negative in others.
- **Ivanov and Vazao, 2006.00036** warned about flat directions and mass terms.

Apart from the two-singlet error, we found no earlier example of these failures or of the complete alternative left-right rule. We searched on 2026-12-26: arXiv listings, INSPIRE records and citation lists, and web searches for corrections. We didn't open every citing paper, so someone may already have noticed.
