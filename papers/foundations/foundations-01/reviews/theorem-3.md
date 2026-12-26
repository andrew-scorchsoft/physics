# Referee report: Lemma 6, Theorem 3, Corollaries 7 and 8

26 December 2026. An AI referee with no part in the work. I worked from `conspiracy.tex` and the cited papers, and wrote my verdicts before looking at anyone else's review or proof notes. No specialist has checked this report. Lemma 4 and Corollary 5 were assumed.

## Verdict

**I found no broken step in the proofs.** One leftover placeholder must go before publication. The rest are small wording fixes.

| Statement | Verdict |
|---|---|
| Lemma 6 | Correct. `nu` is exactly the second eigenvalue, so it can't be improved. |
| Theorem 3 | Correct, given Lemma 4 and Corollary 5. The constant 7 holds for every m. |
| Corollary 7 | Correct, given Bankston's Proposition 2, which is right. The constant 6 holds for every even n. |
| Paragraph after Corollary 7 | Correct, and fair to Bankston. |
| Corollary 8 | Correct. |
| "How it compares" and "Bad pairs" | Every number reproduces. The CHSH noise model and the method behind 16.8 need stating. |
| Figure 1 | Curves are right. The caption is slightly wrong above 60 pairs. |
| Abstract | Fair. One arithmetic mismatch that readers will notice. |
| Horodecki and Murta's quantity is S | Follows, given Theorem 9, which I didn't check. |
| Van Dam, Gill and Grünwald | Fair. One section reference is incomplete. |

## Where I tried to break it

**Dividing out P.** Maximal sets containing P match maximal sets on n-1 qubits one to one, and M goes to a rank m-1 subspace. Signs don't matter, because Lemma 6 is about arbitrary functions of the set x. Uniform goes to uniform. I also built the operator without dividing out, for n = 2, 3, 4 and every m. It agrees.

**One step.** `T` is an operator times its own adjoint, so it is self-adjoint and positive. `Tf` is a combination of the indicators `F_r`, as claimed. `T F_r = const + theta F_r` for every r, and T fixes constants. So T sends the image to itself and acts as `theta_N` on the whole part of it orthogonal to constants. On the complement it is 0. The values of a, b, c and `theta_N` are right. N = 1 gives `theta = 1`, as it should.

**Many steps.** Each new element is uniform over the non-zero classes of x modulo what is known. The remaining problem really is the uniform one on one fewer qubit, and the one-step bound applies inside each condition before averaging. Given M', x doesn't depend on the order of revealing, so revealing the chain is the same as revealing M'. P is fixed throughout, so the first p isn't affected by it.

**End points.** There are m-1 factors. m = 1 gives an empty product and `nu = 0`. m = n reaches N = 1 and `nu = 1`. n = 2 gives 0 and 1. All agree with direct calculation.

**Order of drawing.** Drawing M, then P in M, then x and y gives the same distribution as drawing P, x, M, y. I checked the counts exactly for n up to 12.

**The inequality.** `(1-a²)(1-b²) ≤ (1-|ab|)²` because `a²+b² ≥ 2|ab|`. The factor `1-nu` is never negative, so putting in the upper bound for the average of `|psi_A psi_B|` is allowed. Corollary 5 averages over all P ≠ I on n qubits, which is the right average here.

**The constants.** For n = 2m the bracket falls as m grows. It is 6.9959 at m = 3, so 7 holds for all m ≥ 3, and 7/4 makes it empty at m = 2. For Corollary 7 the bracket is 5.9959 at n = 6 and falls, and 6/4 makes it empty at n = 4. Both margins are thin but real.

**Bankston's Proposition 2.** I read Appendix C and the paper it leans on (Brouwer and others, arXiv:1709.09011, Propositions 4.1 and 6.4(iii), whose condition e ≤ 1 holds). The proof is right. The graph has no loops, because the overlap is exactly n/2 < n. For fixed P its edges are exactly the pairs in the half-overlap game, and every pair contains the same number of P, so the order of drawing doesn't matter. The ratio is an absolute value, which is what the argument needs.

**Corollary 8.** The sign depends on P alone and is +1 at P = I. Lemma 6 bounds the size of the correlation, so a sign can't hurt. Adding up over errors is safe even when several give the same pattern on M.

## Numerical checks

Code and output are in `theorem-3/`, written without using the authors' scripts.

- `lemma6_spectrum.py`: the second eigenvalue equals `nu` by brute force for n = 2, 3, 4. Exact fractions from the dual polar scheme give equality for every m and every n from 2 to 40. The half-overlap ratio is exactly `2^(-n/2)` for every even n up to 40.
- `game_values.py`: played the games on 2, 3 and 4 qubits, with rules improved by alternating best replies. The bound with each rule's own consistency was never broken. The same goes for one-error versions on 2 and 3 qubits.
- `exact2.c`: every rule on two qubits, up to symmetry. The exact classical values are 0.9111 at m = 1 and 8/9 for the half-overlap game. The best mean `psi²` is 0.8222, as the paper says.
- These sizes test the argument, not the final bound, which is empty at n ≤ 4 in the boxed form.

| Paper | Mine |
|---|---|
| 39 pairs | 39, with or without the cubic. At 38 the bound is 1.29e-5 |
| 82 pairs at 1% | 82 with the boxed form (3 errors allowed, 99.06% win). With the cubic, 81 is enough |
| 16.8 bits | 16.80 boxed, 16.82 with the cubic, allowing 1 error, winning 87.9% |
| 2.5 bits, CHSH at 1% | 2.51 if X, Y and Z errors are equally likely, 2.39 if all are Y |
| 27 bits, 6.3e-9 | 27.2 and 6.279e-9, but only with the cubic |
| 196 pairs | 98 magic squares, so 196 |
| About 6 and about 11 | 5.88 and 10.81 in the limit. At 60 pairs, 5.3 and 9.8 |
| 0.088 | 0.0875 |
| 2.8 bits, 60 CHSH tests | 2.776 |

The figures quoted from Araújo, Hirsch and Quintino (67,683,296, 577,079 and 113) and from Lau (31/35) match those papers.

The magic-square ceiling is right, though the paper gives no reason. A symmetric mixture of the best classical rules puts at least 8/9 of the quantum weight on every outcome, for every question. Its products do the same for many games, so `(n/2) log(9/8)` holds for any distribution of settings.

## Problems

**1. Placeholder text. Must fix.** "Checks", second bullet, ends with `@@LAST@@`. It is also in the current PDF. Fix: replace it with a sentence saying what was checked in this round, then rebuild.

**2. 6.3e-9 doesn't follow from the bound beside it. Minor.** Abstract, result 1b. `7·2^(-30)` is 6.5e-9, and even the boxed formula gives 6.401e-9. The quoted 6.279e-9 needs the cubic in Lemma 4, which only the figure caption mentions. Fix: write "below `6.6×10^(-9)`", which is still worth 27 bits. Or keep 6.3 and say that it uses the sharper cubic.

**3. Figure caption. Minor.** The script uses the cubic only up to n = 60 and the `sqrt(15)` form after that. The difference is under 0.03 bits. The curve is still a proved floor. Fix: "using the cubic in Lemma 4 up to n = 60 and its simpler form beyond".

**4. Two forms of the same limit. Minor.** The text says the bound says nothing for n ≤ 4, and "Checks" says the proved limit is 1 up to four qubits, 0.73 at five and 0.50 at six. Those use `eps_N`. The cubic gives 0.87, 0.64 and 0.46, and the figure shows a small positive value at n = 4. Fix: "The boxed bound says nothing for n ≤ 4", and in "Checks", "The limit `eps_N` is 1 up to four qubits...".

**5. Noise model. Minor.** "Bad pairs", last paragraph. The CHSH figure of 2.5 assumes X, Y and Z errors are equally likely. The Clifford figure doesn't. Neither place says the errors are independent. 16.8 comes with no method. Fix: "If each pair independently suffers an error with probability 1%, ... 60 pairs still give at least 16.8 bits per run (allowing one bad pair, so quantum players win 88% of the time), against 2.5 for CHSH if the three kinds of error are equally likely." Add "independently" to the 82-pair sentence too.

**6. Agreeing on M as an average. Minor.** Proof of Theorem 3, classical part. `2^(-m) sum s^A s^B` is 0 or 1 only because the product of the two players' signs is multiplicative on M. The separate signs needn't be, since products of Paulis can carry a minus sign. Fix: add "The product `s^A_x s^B_y` is a character of M, since any sign in multiplying Paulis is the same for both players."

**7. "almost nothing". Minor.** The sentence before Lemma 6 is only true when n-m is large. At m = n, sharing M tells them everything. Fix: "says that, when n-m is large, sharing M tells...".

**8. Section reference. Minor.** "They regarded independent settings as the right choice [§IV]". They say so in §IV, but the argument is in §VI-B. Fix: cite both. The claim about less entangled states also rests on their numerical work and is stated there as a conjecture. "Noticed numerically" would be more exact.

**9. The abstract's "This gives the value". Minor.** Van Dam and co-authors' preferred measure uses independent settings, and for that one the paper has only an upper bound. The next sentences do say so, so it isn't misleading. Fix, if wanted: "With correlated settings, this gives the value...".

## Credit and fairness

- **Horodecki and Murta.** Their equation (12) takes the supremum over all distributions of settings. Definition 1 then takes the supremum over local operations and classical communication, then measurements, then the upper limit per copy. The upper bound S is their own Theorem 2 with `E_R = S`. The lower bound is Theorem 9 with no preprocessing. So the value is exactly S for every pure state, including S = 0, if Theorem 9 holds.
- **Van Dam, Gill and Grünwald.** §VI-D does suggest that the oddity "would disappear if one could do joint measurements on several pairs", and describes the limit per copy. The paper reports this fairly.
- **Bankston.** Both quotations are exact. Definition 20 is m = 1 and Definition 15 is the exact half-overlap game. Corollary 2 is the `c^n` bound and Theorem 2 is the `1/4 - c^n` bound. The abstract's constant 7 is for the paper's own variant, and Bankston's exact version gets 6.

## What I didn't check

- Lemma 4 and Corollary 5, beyond the two-qubit maximum. Everything here depends on them.
- Theorems 1, 2, 9, 10, 12 and 13, Lemma 11 and Table 1.
- Whether the independent-settings question is still open, or whether anyone published these results earlier. I made no literature search.
- The general proof of Brouwer's Proposition 6.4, beyond reading its statement. My exact check covers Bankston's use of it up to n = 40.
- The final bound by direct play at sizes where it has content (n ≥ 5).
- Whether Araújo and co-authors' own proofs are right. I only matched the quoted numbers.
