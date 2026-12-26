# Referee report: T18-25

Referee: a separate AI agent, 2026-12-26. I did not do the work.

## Verdict: holds with fixes

The mathematics is right. I reproduced a failure of each of the six lists with my own transcriptions and mostly different numbers. I also derived Theorem 1 separately and got the same three lines. What needs changing is the wording around it:

1. One of the six papers has a published erratum that the README says doesn't exist.
2. Two papers that already had part of the left-right result aren't cited.
3. Two table rows depend on how a sentence in the paper is read, and the README doesn't say so.
4. The follow-up idea in `proposals.jsonl` is false. I have an exact counterexample.

Even without the erratum paper, five lists fail. The claim needed two.

## What I did before reading the proof

I typed the lists and potentials in from the arXiv sources and wrote `scripts/referee/independent.py`. It evaluates each potential from explicit matrices in exact fractions and shares no code with the author's.

| List | My example (all PROVED by exact arithmetic) | V4 |
|---|---|---|
| 2111.08582, alternative left-right | (l1,l2,r1,r2,a1,a2,a3) = (1,-1/2,1,2,-37/50,1/5,-1/5). It also passes the extra lines of 2605.20794 | -988937/4000000 |
| 1907.07153, left-right | l1=1, l3=-4/5, r1=r2=1, r3=4, alpha1=-12/25, alpha3=-4/5 | -15207781/1250000000 |
| 2203.11462, two doublets | (1,1,-1,31/10,4,1,1) | -2389871/5975290 |
| 2206.05024, 341 | l5=-3, l7=l8=l9=1. The list never mentions l5, l6, l8 or l9 | -1 |
| 2606.26752, scotogenic | (4,4,-6/5,2,1/10,4,-6/5,-6/5) | -3/5 |
| 2011.11262, two singlets | Rejects h^4 + h²(x²-y²) + (x²+y²)², which is positive | none needed |

Attacks on Theorem 1:

- **Rule against direct minimisation.** At 6,000 random rational points the rule was never wrong, with 1 point too close to call. The published list accepted 1,235 of them, and 25 of those were unstable. (NUMERICAL)
- **The reduction to one angle.** For 40 random couplings and 4,000 random complex fields each, no field went below the reduced formula. (NUMERICAL)
- **My own derivation.** The same function h(u), the same two cases and the same three conditions.

## Reading the proof and scripts

- **Theorem 1:** correct. The step that matters, that both inner minima can be taken together, is justified because L and R turn independently.
- **Corollary:** correct. The scan range quoted from 2605.20794 is as stated there.
- **Theorem 2:** correct as a necessary condition, which is all it claims.
- **Quotations:** the "necessary and sufficient" quotations I checked are in the sources. 2111.08582 does use the weaker wording the README reports.
- **`verify.py`:** all checks pass in about a second.
- **`audit.py 300 1`:** ran in 35 seconds. It found all three planted errors, no exception to Theorem 1, and the failures in the README's table.

## Required fixes

**Fix 1. The two-singlet paper has a published erratum.** The README says of corrections "We found none". INSPIRE lists an erratum to 2011.11262: Theor. Math. Phys. 222 (2025) 522-523, DOI 10.1134/S0040577925030110 (paper: Theor. Math. Phys. 220 (2024) 1567-1579). The publisher's page wouldn't load for me, so I haven't read it and don't know what it corrects. The README says an erratum would change its mind on a row, so this must be read. Until then, label the row "arXiv v2 as printed; a journal erratum exists and we haven't read it", and write the headline as "six of ten as printed on arXiv, one of which has a later erratum we couldn't open".

**Fix 2. Cite the two papers that already had part of the left-right result, and narrow "Line 3 is new to us".**

- **Kannike, 2109.01671.** It treats a bidoublet with left and right doublets, a more general potential. It gives necessary conditions for each fixed value of one ratio k, plus separate sufficient ones, and says "derivation of the full necessary and sufficient vacuum stability conditions becomes very complicated".
- **2211.08445, Appendix B.** Same field content. It tests both ends of the angle range and calls the result the "full set" of conditions.

Both include the far-end condition m + sqrt((l1+l2) G) > 0. The published list lacks it, and **it already catches the README's printed example**, which has d = 0. What is new is the closed form for a minimum strictly between the ends. This point shows the difference, and I suggest printing it instead:

> (l1,l2,r1,r2,a1,a2,a3) = (1,-4/5,1,2,-11/25,1/5,-1/5) passes the published list and both end tests. At P = diag(89/100,1), L = (91/100,0), R = 0, V4 = -15207781/1250000000. (PROVED, `endpoints.py`)

It also shows that the "full set" in 2211.08445 isn't sufficient. In fairness, that paper doesn't use the words "necessary and sufficient", and I haven't checked whether its scans are affected.

**Fix 3. The 331 row depends on an unstated reading.** For all three zeta' non-zero, 2001.08550 says "the co-positivity of *both* Q-tilde *and the transformed* Q-hat is the necessary and sufficient condition". Taken literally, that leaves out the matrix Q for aligned fields. With every l_i = 1, lambda'_ij = -6/5 and zeta' = 1, both named tests pass, but aligned fields give V4 = -3/5. That would be a seventh open-region failure. `criteria.py` adds the Q test silently. In fairness, the paper requires Q earlier, for the zeta' = 0 case, so the authors probably meant it throughout. Keep "edge failure only", but say that it assumes this.

**Fix 4. The longer 341 list also depends on a reading.** Its cases are split by "If l6 and l7 > 0 ... while if l5 or l6 < 0", which looks like a misprint. If all its earlier conditions are always imposed, the l8 = -3 example is rejected, because l5 + l8 is below -2. The certain fault in 2002.08758 is that it rejects stable potentials. The row still stands because of the short list in 2206.05024.

**Fix 5. Withdraw or mark as FALSE the first idea in `proposals.jsonl`.** It says the lowest direction always has one triplet off, or two of equal size and shape. The LOG's "In 500 random points the minimum never needed unequal left and right triplets" and the similar line in DEAD-ENDS need the same note. Counterexample (PROVED, `endpoints.py`), with couplings not listed zero:

> l1 = 34/5, r1 = 1, r2 = -19/20, r3 = 1/4, alpha1 = -7/2, alpha3 = 5.
> Every single-triplet and equal-pair direction is positive. Each reduces to a quadratic with a negative discriminant.
> But P = diag(0,1), Delta_L = [[0,43/50],[0,0]], Delta_R = [[0,109/50],[93/50,0]] gives V4 = -12973787/62500000.

**The published list in 1907.07153 accepts this point too.** So that list has a second, separate gap, which Theorem 2 doesn't cover (here l3 = 0). It comes from the paper's step "Thus, the minimum occurs at cos gamma = sin gamma and eta1 = eta2", which it draws from symmetry alone. DEAD-ENDS was right to distrust that step. This makes the left-right row stronger.

**Fix 6. Finish the scotogenic "in fairness" line.** I checked the scan ranges in 2606.26752. Every input coupling is positive (l1 from 0.40 to 0.60, the rest from 0.00001 to 0.2), so the gap doesn't affect the starting points of its scan. I didn't check the couplings after running to higher energy.

**Fix 7. Soften "The same mistake turns up again and again".** It fits the two-doublet and both left-right papers. The short 341 list simply leaves couplings out, the scotogenic list tests too few directions, and the singlet list drops a case.

## A replacement for the failed idea

For r4 = 0 a third family completes the picture. Write each triplet as a size A_i and a shape s_i between 0 and 1. Its energy is r1 A_i² + r2 A_i²(1-s_i²) + (m - D s_i) A_i with D >= 0, plus r3 A_1 A_2.

- If r2 >= 0, every term falls as s_i rises, so s_i = 1.
- If r2 < 0, each s_i is either 1 or D/(2|r2|A_i). When both are below 1, the shape terms add up to a constant.
- In both cases, with the same rule for both triplets, the energy at fixed A_1 + A_2 is a quadratic in A_1 - A_2 with no linear term. So its lowest point is at equal sizes, or at the edge where one triplet vanishes or the smaller one reaches s = 1.

So the lowest direction is one triplet, an equal pair, or a pair whose smaller member has s = 1. This is a proof sketch by me, not yet refereed. At 2,870 random points with r4 = 0, a grid search found no exception (NUMERICAL, `unequal_triplets.py`). I've added it to `proposals.jsonl`.

## Closest earlier work

- **2109.01671** and **2211.08445**: see Fix 2. The closest to Theorem 1, and both missing from the README.
- **2401.15126** (Kannike) corrects the same slip in the later two-singlet note. Already cited.
- **2603.08139** (Tooby-Smith) formally checks the 2006 two-doublet error. Already cited.
- **2509.18250** (Kannike and others) gives full 331 conditions, including the aligned case. Worth citing in the 331 row.
- **2210.00024** and **2301.09256** cite or follow 2203.11462 without correcting it. **2012.07359** repeats the 331 wording.

I found no paper that points out the failures in the 1907.07153, 2111.08582, 2203.11462, 341 or scotogenic lists. I read the INSPIRE citation lists for all of these but opened only the likely ones, so this doesn't show nobody has noticed.

**Couldn't open:** the text of the 2011.11262 erratum. I read arXiv versions, not journal versions.

## What would change my mind

- An erratum, or a condition in one of the papers, that excludes a printed example.
- For Theorem 1, one field with V4 <= 0 at couplings that pass all three lines.

## How to run my scripts

From `scripts/referee/`:

- `python independent.py`: about 10 seconds. The six examples, the 331 reading and the Theorem 1 tests.
- `python endpoints.py`: about 3 seconds. The Fix 2 and Fix 5 points, in exact arithmetic.
- `python unequal_triplets.py 6000 1`: about 30 seconds. The search for unequal triplets.
