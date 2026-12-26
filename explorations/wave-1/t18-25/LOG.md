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
- For the left-right model I proved a missing condition (Theorem 2) but not a complete list. In 500 random points the minimum never needed unequal left and right triplets, which suggests a complete one-variable rule. That is only a numerical hint. **Later found FALSE: see section 7.**
- Checked whether the paper's other demands rescue the rules. For both left-right models there are points that pass the published rule, have a stationary vacuum of the wanted shape with six Goldstone modes and no tachyons, and are still unbounded. For the 341 model the masses do rescue the short list (see README).
- Looked for published corrections with two more web searches and the titles of the citing papers. Found none for 1907.07153, 2111.08582, 2002.08758, 2206.05024, 2203.11462 or 2606.26752. I didn't open every citing paper.
- The two-singlet error is already known in substance. Kannike's 2401.15126 points out the same omission in a later note by one of the same authors (2401.13863).

## 7. After the referee's report

Each point was checked against the papers' own source files, not just against the report.

- **Fix 1, erratum to 2011.11262: accepted, and taken further.** The English page at Springer still won't open (error 503). The Russian originals of the article and the erratum are free on mathnet.ru, and we read both. The erratum drops the words "b < 0" from the test for a positive quadratic, and drops the demand that lH20 and lH02 are negative from conditions (IXb) and (Xb). It accepts our first example. It still treats the two cases as covering all singlet directions at once, so it rejects lH20 = 3, lH02 = -1, which is stable. PROVED in `verify.py`. The English translation wasn't read.
- INSPIRE lists no erratum for the other failing papers. A web search shows one for a sister paper by the author of 2203.11462 (2301.09256, general two-doublet potential). That is a different paper, and we haven't read its erratum.
- **Fix 2, earlier work: accepted.** Both papers are now cited and the novelty line is narrower. We didn't use the referee's suggested example: it has l1 + 2 l2 < 0, which 2605.20794 rules out. Ours, with l2 = -49/100, passes that too, and has a vacuum without tachyons at toy sizes (1, 1, 2).
- **One correction to the referee's wording.** The report says its example passes the end tests, in a sentence that covers both papers. That holds for 2211.08445. In 2109.01671v3 the k = 0 test uses the lowered value l1 + l2 together with the full range of the mixed term, so it rejects both examples. For the same reason it can reject stable potentials: l1 = 1, l2 = -49/100, r1 = r2 = 1, a1 = 0, a2 = -a3 = 4/5 satisfies Theorem 1 but fails that test, although the paper calls it necessary. This arises only when 2 lambda2 > lambda3 in that paper's notation. It rests on our reading of its substitution for lambda00, so it isn't counted in the table.
- **Fix 3, 331: accepted.** The assumption is now stated in the README and in `criteria.py`.
- **Fix 4, longer 341 list: accepted.** The two 341 papers now have separate rows.
- **Fix 5, unequal triplets: accepted.** Recomputed with our own code in `verify.py`. We checked the referee's sketch step by step and wrote it out as Theorem 3. The three-kinds statement is PROVED for r4 = 0.
- **Fix 6, scotogenic scan: accepted.** The table of input ranges in 2606.26752 has every quartic coupling positive.
- **Fix 7, "same mistake": accepted.** Replaced by a plain list of causes.
- Reran `verify.py` (all pass), `audit.py 60 5` (all three controls found) and `unequal_triplets.py 3000 2` (no exception to Theorem 3 in 1,415 points).

## 8. After the second referee's report

A second AI referee checked Theorem 1, its corollary and Theorem 3 (`REFEREE-2.md`) and found no wrong step. It didn't look at Theorem 2 or the audit of the ten papers. No specialist has read any of this. We worked each fix out for ourselves before making it, and none of them was wrong. No formula changed.

- **Fix 1, scope of Theorem 3: accepted.** The proof uses only the terms that contain triplets, so l1 to l4 are free.
- **Fix 2, "have to be tested": accepted, both ways.** The title now says "enough to test", and the example showing the first two kinds are needed is in. With no bidoublet its energy is T² + (r3-2)A1A2, so one triplet wins for r3 = 5 and an equal pair for r3 = 1/2. One limit on "needed": one triplet alone is what an unequal pair becomes as the smaller triplet shrinks to nothing. So the first kind is needed to reach the lowest energy exactly, but it can't show an instability that the third kind misses.
- The same overclaim was in the README, and more loosely in DEAD-ENDS ("which triplet directions matter"). Both now say "enough to test" and name all the couplings that have to be zero. Section 7 above says only "for r4 = 0". It also needs alpha2 = beta_i = 0.
- **Fix 3, "E falls": accepted.** The slope in s is -2 r2 s A² - wA, which is zero when r2 = w = 0.
- **Fix 4, r4 other than zero: accepted.** Recomputed with new code. A direct search over all 12 triplet components gives 0.05909 (sizes 0.219 and 0.781, |Tr ΔΔ| 0.048 and 0.702). Fine grids over the three kinds give 0.07915, 0.06847 and 0.06021. NUMERICAL. It's in PROOF, the README and DEAD-ENDS.
- **Fix 5, zero fields: accepted.** Put once in the notation, and widened to doublets, because Theorem 1 has the same gap.
- **Fix 6 (optional), the square root: accepted.** Condition 1 gives |l2| < l1, so d² < G l2²/l1 < G|l2|.
- Listed in the README which parts each referee checked and which nobody but us has.
- `proposals.jsonl` wasn't changed. Its second idea says to test published benchmarks "with the directions in Theorem 3". That works only for benchmarks with alpha2 = beta_i = r4 = 0. Any others need a direct minimum over all the fields.
- Reran the second referee's scripts with new seeds: `theorem1_brute.py 200 800 77` (no mismatch), `theorem3_brute.py 20 77` (no counterexample) and `exact_and_edges.py`. Reran `verify.py` at the end: all checks pass.
