# T18-25: which published stability rules for Higgs potentials are wrong?

A model with extra Higgs fields only makes sense if its energy has a floor. Papers give lists of inequalities on the couplings and call them "necessary and sufficient": pass the list and there is a floor, fail it and there isn't. We tested ten such lists.

## Answer

**The claim is true. PROVED, by exact counterexamples.** Six of the ten lists are wrong as printed, on whole regions of couplings and not just special points. In five of the six, a potential with no floor passes the list. The claim needed two.

We also found the correct complete rule for one of them, the alternative left-right model that comes from E6 unification (PROVED, `PROOF.md`, Theorem 1).

| Paper | Its claim | What we found |
|---|---|---|
| 2203.11462v6, two doublets | Theorem 1, "if and only if" | Passes unstable potentials |
| 1907.07153v2, left-right model | "necessary and sufficient", boxed list | Passes unstable potentials |
| 2111.08582v2, alternative left-right model | Boxed list. 2605.20794 restates it as "necessary and sufficient" | Passes unstable potentials when l2 < 0. Correct when l2 >= 0 |
| 2206.05024v1 and 2002.08758, compact 341 model | "necessary and sufficient ... in all the directions" | Both lists pass unstable potentials. The longer one also rejects stable ones |
| 2606.26752v2, scotogenic model with a singlet | "necessary and sufficient", eq. (bfb) | Passes unstable potentials |
| 2011.11262v2, Higgs and two real singlets | "if and only if", final conditions | Rejects stable potentials. The same slip in a later note, 2401.13863, was already pointed out in 2401.15126 |
| 2001.08550v2, 331 model | "necessary and sufficient" | Edge failure only: at couplings where the quartic part is exactly flat, the model's own cubic term removes the floor |
| 1907.01963v2, 1508.02323, 1404.2640 | Three doublets, triplet seesaw, Georgi-Machacek | No failure found (NUMERICAL, 5,500 random points each) |

The same mistake turns up again and again. The mixed inequality is tested only at the angle where one piece of the potential is lowest, but the worst direction is a compromise between pieces.

## The corrected rule

For the alternative left-right potential, put G = min(r1, (r1+r2)/2), m = a1+(a2+a3)/2 and d = |a2-a3|/2. The energy has a floor in the strict sense (V4 > 0) exactly when

1. l1, l1+l2, r1 and r1+r2 are all positive,
2. m - d + sqrt(l1 G) > 0, and
3. if l2 < 0 and d² l1 < G l2², also m + sqrt((l1+l2)(G + d²/l2)) > 0.

The published list is 1 and 2. Line 3 is new to us.

## In fairness

- **2111.08582 and 2605.20794.** The scan in 2605.20794 takes a1+a2 and a1+a3 positive. We prove the published list is right there, so its scan results aren't affected by this gap. The first paper states its list as the requirement for the quartic potential. The words "necessary and sufficient" are in the second.
- **1907.07153.** The paper sets alpha2 and beta to zero and says so. Our example respects that. The failure is rare (7 of 945 accepted points in one scan), and the paper's own numerical comparison used benchmark values where it doesn't show.
- **341 papers.** They ask for the list "together with" positive masses. The mass formulas in 2002.08758 make l7, l8 and l9 positive. Our unstable example has l8 = -3, so the full set of demands would reject it. The fault is in the statement that the list alone is enough.
- **2606.26752.** We didn't check whether any of its benchmark points fall in the bad region.
- **2203.11462.** The theorem is about V4 >= 0 with real couplings, and our example is inside that. The case L6 = L7 = 0 looks right.
- **2001.08550.** The failure needs exact equalities. Away from them we found no problem.

We would change our mind about any row if the authors point to a condition in the paper that excludes our example, or to an erratum. We read the arXiv versions named above, not the journal versions.

## Does it matter for unification?

Modestly. For both left-right models there are couplings that pass the published list, give the wanted vacuum with no tachyons, and still have no floor (checked numerically in `verify.py`). The alternative left-right point also meets the unitarity bounds of 2605.20794. So the lists can approve a sick model. This is a check on model building. It isn't evidence for or against any unified theory.

## How to check it

- `python scripts/verify.py` takes seconds. It rebuilds every counterexample from explicit matrices in exact arithmetic. Only the vacuum masses are numerical.
- `python scripts/audit.py 300 1` runs the random comparison, including three planted errors it has to find.
- `PROOF.md` has the proofs.

## Limits

- The ten papers were hand-picked, and three already looked wrong before the test was fixed. This says nothing about how common such errors are.
- Edge failures were checked only for the 331 paper.
- For the left-right model we prove one missing condition, not a full replacement.
- Everything is at tree level.

## Closest earlier work

- **Tooby-Smith, 2603.08139** found and formally checked the error in the 2006 two-doublet rule. It covers that one potential.
- **Bonilla, Fonseca and Valle, 1508.02323** corrected the first triplet seesaw rule.
- **Faro and Ivanov, 1907.01963** corrected a three-doublet rule and gave the overlap method.
- **Kannike, 2401.15126** corrected the two-singlet note.
- **Ivanov and Vazao, 2006.00036** warned about flat directions and mass terms.

What we add is counterexamples to the left-right, alternative left-right, 341, two-doublet (2203.11462) and scotogenic lists, and the complete alternative left-right rule. Searched on 2026-12-26: arXiv listings, INSPIRE citation lists for these papers, and web searches for corrections. We found none, but didn't open every citing paper, so we can't promise nobody has noticed.
