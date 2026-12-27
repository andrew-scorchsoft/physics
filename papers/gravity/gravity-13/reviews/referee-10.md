# Review of the whole of version 8, and what changed in version 9

27 December 2026 · AI review only. No specialist has checked the paper.

Andrew asked whether the paper is correct and credible. Five fresh AI referees took one block of proofs each. They weren't told what anyone else thought, and were asked not to open this folder. The session that ran the review did its own numerical checks and searches as well.

## Verdict

**No referee found an error in any theorem.** They found several places where the text claimed more than the evidence shows. The biggest was about bound states. Version 9 corrects them.

| Part | Verdict | How it was checked |
| --- | --- | --- |
| Theorems 1, 2 and 4, Corollary 3, Propositions B3 and B4 | Correct as far as the referee can tell | Appendices A to C rederived line by line. Separate code for Theorem 1 and the volume rates |
| Theorems 5 to 9 | Correct as far as the referee can tell | Appendices D and E rederived. Separate code for the constants, and for the well at density 1 |
| Theorems 10, 12 and 13, Corollary 11 | Correct as far as the referee can tell | Appendices F to H checked step by step. The identities (G5) and (H5) held in 527 and 435 random cases |
| Theorem 14 | Correct as far as the referee can tell | Appendix I rederived. The certified sums reproduced with separate code. The rounding read line by line |
| Theorem 15 | Correct as far as the referee can tell | Appendix J and the notes behind it rederived. The coefficients found again by a different method |

## What we got wrong, or claimed too strongly

1. **Bound states.** Version 8 said that one simulated well suggests noise breaks up every bound state on a fixed sprinkling. It doesn't suggest that. We had only looked at the mean square. In [6,000 new sprinklings](../../../../explorations/named-problems/final-checks/numerics/well_quantiles.out) the mean reached 11.2 by t = 228, but the median only went from 0.087 to 0.124, and 1% of the sprinklings supplied 64% of the mean. Section 7, open question 2 and [D31](../../../../DIRECTIONS.md#d31) now say so.
2. **Kaneko's main setting.** Section 5 said that our program gives the same signal, but left out our two batches at ε = 0.03 in the larger region. They're now in. They show that three sprinklings can't settle the sign of the six-layer rate.
3. **Kaneko's question.** The paper "bears on" open problem 4. It doesn't separate the three causes in their runs, and now says so.
4. **The √ε formula isn't a bound at the values listed.** For six layers at ε = 0.3 it gives 0.690, where the exact rate with volumes is 0.520.
5. **Table 1.** Separate programs reproduce its pattern, but not its digits. Late values at m = 1.1 differ by a factor of about 2.
6. **Loose limits.** The ceilings in Theorem 14 are about seven times the exact rates with volumes. The proof of Theorem 13 only takes effect at astronomically large times. Both are now stated.

## What we added

[A simulation of the point response](../../../../explorations/named-problems/final-checks/typical-values/point-response/README.md) at four noise levels, which version 8 said it lacked. Typical and RMS responses grow together. But the rate rises about 2.5 times from ε = 0.1 to 0.3, not the 1.73 times that √ε gives. So Theorem 15 doesn't describe the range Kaneko simulated, and the paper now says so.

## Changes to proofs

These are clarifications the referees asked for. No argument changed.

- **B6:** says which constants depend on the source.
- **J.3:** says in what order the constants are chosen.
- **J.5:** lists the letters that change meaning.
- **Theorem 2:** says what its constants depend on.
- **Theorem 15:** the five working notes it needs are now kept [with the paper](../supplement/README.md). Before, they were only on unmerged branches.

