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

## 4. Controls

- `scripts/audit.py` finds the 1105.1925 error (14 to 72 false alarms per run), the 0904.2173 error, and a line deleted from 1508.02323.
- It can't find the 2006 two-doublet error: that needs the quartic part to vanish exactly, which random couplings never do. `scripts/verify.py` checks that one by hand, using the example in 2603.08139. So edge failures have to be looked for one paper at a time. I did that only for the 331 paper.
- Reproduced: 1508.02323 never disagrees with the direct minimum in 5,500 random points (two were too close to call), as that paper says it should.

## 5. Results (runs: 300 points seed 1, 4,000 points seed 7, 1,200 points seed 11)

Counts below are from the 4,000-point run. "Accepted" means the published rule says stable.

| Criterion | Accepted | Accepted but unstable | Truly stable | Stable but rejected |
|---|---|---|---|---|
| 2203.11462, 2HDM | 1993 | 55 | 1938 | 0 |
| 1907.01963, 3HDM | 2222 | 0 | 2222 | 0 |
| 1508.02323, triplet seesaw | 1137 | 0 | 1137 | 0 |
| 1404.2640, Georgi-Machacek | 1289 | 0 | 1289 | 0 |
| 1907.07153, left-right | 945 | 7 | 938 | 0 |
| 2111.08582, alternative left-right | 1700 | 36 | 1664 | 0 |
| 2001.08550, 331 | 2212 | 0 | 2212 | 0 |
| 2206.05024, 341 short list | 3338 | 1126 | 2212 | 0 |
| 2002.08758, 341 long list | 1815 | 21 | 2212 | 418 |
| 2606.26752, scotogenic | 1006 | 37 | 969 | 0 |
| 2011.11262, two singlets | 821 | 0 | 2298 | 1477 |

These percentages depend on the box I drew couplings from. They aren't statements about realistic models.

- The tester made one mistake. For the alternative left-right model it called an unstable point stable, because it missed a thin valley where the potential is -0.0064. I corrected that row by hand. `audit.py` now takes a denser second look before reporting a false alarm, and the 1,200-point run shows none for that model.
- The left-right failure is rare: 1 in 300 points, 7 in 4,000, 0 in 1,200. A reader using random scans could easily miss it.
- Turned each failure into round-number couplings and checked them exactly with explicit matrices (`scripts/verify.py`).

## 6. Change of course: what is the right rule?

- A list of counterexamples is less useful than a repair. For the alternative left-right model the full problem reduces to one variable, and the exact answer is a closed formula. See `PROOF.md`, Theorem 1. It agrees with the direct minimum at every point tried.
- For the left-right model I proved a missing condition (Theorem 2) but not a complete list. In 500 random points the minimum never needed unequal left and right triplets, which suggests a complete one-variable rule. That is only a numerical hint.
- Checked whether the paper's other demands rescue the rules. For both left-right models there are points that pass the published rule, have a stationary vacuum of the wanted shape with six Goldstone modes and no tachyons, and are still unbounded. For the 341 model the masses do rescue the short list (see README).
- Looked for published corrections with two more web searches and the titles of the citing papers. Found none for 1907.07153, 2111.08582, 2002.08758, 2206.05024, 2203.11462 or 2606.26752. I didn't open every citing paper.
- The two-singlet error is already known in substance. Kannike's 2401.15126 points out the same omission in a later note by one of the same authors (2401.13863).
