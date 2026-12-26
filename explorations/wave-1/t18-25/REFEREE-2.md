# Second referee report: Theorems 1 and 3

**Verdict: both hold.** I tried to break them by brute force before reading the proofs, and couldn't. I then read both proofs line by line and found no wrong step. The fixes below are to wording and scope only. None changes a formula.

I had no part in the work. I took both potentials from the arXiv sources of 2111.08582v2 and 1907.07153v2, not from this folder's scripts, and wrote my own code. I didn't referee Theorem 2 or the audit of the ten papers.

## Theorem 1, the complete rule: holds

**Tests** (`scripts/referee2/theorem1_brute.py 900 3000 5`)

- **Sharp test.** V4 is a straight line in a1, so each set of the other couplings has one exact value of a1 where stability flips. I found it by maximising a ratio over all 16 real field components, then compared it with the rule. Over 900 coupling sets, 405 of them with line 3 in force, the largest difference was about 1e-14 in units of sqrt(l1 G).
- **Sign test.** Over 3,000 random sets, including ones that break condition 1 and a quarter aimed within 0.02 of the edge, there were no disagreements.
- **Edges.** I checked d = 0, d² l1 = G l2², l2 close to 0 and l1+l2 close to 0. The closed form matches a fine grid.

**Proof.** Each step checks out. The two minima (over directions, then over how T is shared) can be taken together, because the first gives the same factor for L and R. The square root in line 3 is always real when conditions 1 and d² l1 < G l2² hold, since then d² < G|l2|. There's no division by zero, because line 3 applies only when l2 < 0.

**Corollary.** All three points follow. I checked in the source that the paper's boxed lines are conditions 1 and 2. I didn't check the scan ranges quoted from 2605.20794.

## Theorem 3, the triplet directions: holds

**Tests** (`scripts/referee2/theorem3_brute.py 45 SEED`, seeds 1 to 4)

- I fixed a random bidoublet and T, then minimised over all 12 real triplet components. I compared that with the best of the three kinds. Over 180 cases, two thirds of them aimed at r2 < 0, the full minimum and the best of the three kinds agree to 8e-16 in scaled units.
- I also minimised each kind on actual matrices. These searches sometimes stick. The worst one stopped 3.6e-7 above the true minimum after all its extra starts. The reduced form of the same three kinds reaches the minimum in every case, so none is a counterexample.
- The third kind was the only winner in 65 of the 180 cases.
- Edge couplings (r2 = 0, alpha3 = 0, equal eigenvalues, r3 = 2 r1, r3 = 2(r1+r2), T = 2 a0) gave no failure on a grid.

**Counterexample behind "can't be dropped".** Rebuilt in exact fractions, V4 = -12973787/62500000. With one triplet or an equal pair, stability comes down to two quadratics in s being positive. They are (1959/100)s² - 5s + 9/25 and (667/100)s² - 5s + 69/50. Their discriminants are -2006/625 and -14773/1250, so both are positive for every s. The claim is right.

**Proof.** Both branches in s, the constant-plus-δ² step and the end points are right. A minimum with A1 <= a0 is always one of the three kinds, whatever the size of the other triplet.

## Fixes

1. **Theorem 3, scope.** "The same left-right potential" follows Theorem 2, which also sets l2 = l4 = 0 and l3 < 0. The proof doesn't need that. Replace the first sentence with: "Take the potential of arXiv:1907.07153 with alpha2 = beta_i = 0 and r4 = 0. The couplings l1 to l4 can be anything, because the bidoublet is held fixed."
2. **Theorem 3, title and claim.** The theorem proves that these three kinds are *enough*. "Have to be tested" also says each is needed, and that is shown only for the third. Either retitle it "which triplet directions are enough to test", or add: "The first two are needed too. With r1 = 1, r2 = 1/10 and no bidoublet, one triplet alone is lowest for r3 = 5 and an equal pair is lowest for r3 = 1/2."
3. **Theorem 3, case r2 >= 0.** Change "E falls as s rises" to "E never rises as s rises". If r2 = 0 and w = 0, E doesn't depend on s.
4. **Theorem 3, last line.** "It doesn't cover r4 other than zero" can be stronger, because the statement is false there. NUMERICAL: with P = diag(0,1), T = 1, r1 = 1, r2 = -0.824, r3 = 0.734, r4 = 0.034, alpha1 = -0.565 and alpha3 = 1.13, the true minimum is 0.05909 and the best of the three kinds gives 0.06021. The winner is an unequal pair in which both triplets have Tr ΔΔ different from zero.
5. **Both proofs, zero fields.** u isn't defined when x = 0, and s isn't defined for a triplet of size zero. Add: "If x = 0, take u = 0. If a triplet has size zero, take s = 1." Nothing else changes.
6. **Theorem 1, line 3 (optional).** Add: "The square root is real, because condition 1 and d² l1 < G l2² give d² < G|l2|."

## What would change my mind

A field with V4 <= 0 at couplings that pass lines 1 to 3, or a triplet pair at r4 = 0 below all three kinds for the same bidoublet and T. My searches are numerical and prove nothing by themselves. The written proofs do that, and I found no gap in them.
