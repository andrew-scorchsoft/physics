# Review of version 5, Theorem 12

27 December 2026 · AI review only · No independent specialist review

Two readers checked the first full proof in [Appendix G](../rate.tex). It used Laplace transforms to give a qualitative probability limit. One suggested the shorter second-moment argument. A fresh reader checked the revised proof including the exponent 1/8. A further reader checked the [separate nonnegative result](../../../../explorations/named-problems/final-checks/typical-values/NONNEGATIVE.md). No substantive gap was identified. The search is documented in [PRIOR.md](../../../../explorations/named-problems/final-checks/typical-values/PRIOR.md).

## Points at risk

- **What counts.** Only vertices comparable with the boundary marks can contribute to the mixed difference. Incomparable points can still affect a count. Equation (G1) integrates over the core, but measures free Poisson volume over the entire edge with only two bounded holes. This makes the estimate uniform even at arbitrarily large exterior boosts.
- **Signs.** A jump over the central mark crosses both inner thirds and exceeds the cutoff. The neighbouring marks can be bypassed. Keeping their mixed differences gives exactly (G5).
- **Selection.** Conditioning on being chosen could bias both children. In (G6) the upper estimate drops the cap indicator before Poisson insertion. The two extended open intervals are then independent conditional on geometry. The nearly unit normalisation matters. A fixed factor above one in the error recursion would compromise the proof.
- **Accumulation.** The capped log has uniformly positive mean by summing the losses down geometric scales. The second moment of its shortfall then contracts by 5/6, and multiplying by the worst duration ratio raised to the power 1/8 leaves a factor below one.
- **Compact support.** The auxiliary endpoint is never inserted. All tested triples can be counted with ordinary coins, whereas a selected difference ignores the hidden coins. The fixed source configuration can give arbitrarily small strengths, so the point-source probability rate is not asserted for the mixture. The empty sample stays explicit.

## Finite controls

Run [check_split.py](../../../../explorations/named-problems/final-checks/typical-values/check_split.py) with Python 3.10 or later. All 24 nonzero rational identities passed across three first nonzero layers, two sign patterns and four choices of boundary extensions. Suppressing visits at either neighbouring mark left nonzero bypass contributions. Omitting incomparable points from counts changed both factors. Two negative controls changed the identity as intended. Moving the inner points close to the middle mark gave a discrepancy of −8/729. Removing the cutoff gave 26224201555/10319560704. These checks exercise finite algebra only.

## Changes and limits

The proof now specifies which parts of Appendix F the point assertion needs, and when all coins can be exposed in the compact-source count. The nonnegative proof now explicitly quantifies over cloud points. The positive lower rate gives no numerical onset time, exact signed limiting exponent, or prediction of an early-layer tube median.
