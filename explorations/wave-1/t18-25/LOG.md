# Working log: T18-25

All entries are dated 2026-12-26.

## 1. Search and reading

- Queried the arXiv listing for "bounded from below" with "necessary and sufficient", "copositivity", "vacuum stability conditions", "boundedness from below" and "doublets", then ran three web searches for corrections to the left-right and alternative left-right criteria. Downloaded the LaTeX of about 55 papers and read the stability sections.
- Known errors we can plant as controls:
  - Two doublets, hep-ph/0605184. Tooby-Smith (2603.08139) found the marginal case fails. The arXiv version now carries a repaired theorem.
  - Triplet seesaw, 1105.1925. Bonilla, Fonseca and Valle (1508.02323) showed it is sufficient but not necessary.
  - Three doublets, 0904.2173. Faro and Ivanov (1907.01963, Discussion) say it does not give the necessary and sufficient conditions.
- While reading, three papers already looked wrong on paper: 1907.07153, 2111.08582 and 2206.05024. So the list below was not chosen blind. It is a hand-picked list, not a random sample, and it can't be used to estimate an error rate for the field.

## 2. The ten criteria, fixed before running anything

Rule: the paper gives a closed set of conditions on quartic couplings (or a finite algorithm), calls them necessary and sufficient, full, or "if and only if", for a named potential, and the failure isn't one of our controls. The list has to cover the five families named in the entry.

1. 2HDM, CP conserving: 2203.11462v6, Theorem 1
2. 3HDM with U(1)xU(1): 1907.01963v2, steps 1 to 3
3. Triplet seesaw: 1508.02323, eq. (bfb_condition)
4. Georgi-Machacek: 1404.2640, eq. (bfbcond2)
5. Left-right symmetric model: 1907.07153v2, boxed conditions
6. Alternative left-right model: 2111.08582v2 boxed conditions, restated in 2605.20794
7. 331 model, three triplets: 2001.08550v2
8. Compact 341 model: 2206.05024v1, and the longer list in 2002.08758
9. Scotogenic model with a singlet: 2606.26752v2
10. Higgs plus two real singlets: 2011.11262v2

## 3. Kill test and its failing outcome

- Claim: at least two of the ten admit an explicit rational counterexample, inside the paper's own scope.
- Test: random couplings. Compare the published yes/no with a direct minimum of the quartic potential over the fields. Look for false passes (criterion says stable, potential goes negative) and false alarms (criterion says unstable, potential is positive).
- The claim dies if at most one criterion disagrees with the direct minimum, provided the test finds the planted errors.
- Before believing any "pass", the same code must find the 1105.1925 and 0904.2173 errors, and must notice when we delete one line from a correct criterion.
- A disagreement only counts if it is confirmed in exact arithmetic from the potential as printed, with the full matrices, by separate code.
- We separate three grades: open-set failure (survives small changes of the couplings), edge failure (only where the quartic part exactly vanishes in some direction), and none found.
