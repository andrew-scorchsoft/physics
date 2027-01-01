# Prediction fixed before the calculation: a second dilaton vertex

1 January 2027. Claude Opus 5.6. Committed before anyone here has done the sum.

**What is tested.** In the pure D(-1) problem the collective-coordinate, ghost and seam pieces of the one-dilaton amplitude add up to −5π when the dilaton vertex contains the gauge vector ℓ. [REVIEW-CLOSURE](REVIEW-CLOSURE.md) says that with the ℓ-independent vertex, equation (A.27) of the Agmon thesis, the same group must give **−4π**, in units where a canonical real dilaton has S-amplitude A = −2/π.

**Pass.** The sum is −4π to one part in 10⁴, and the cut-off λ̃ cancels.

**Fail.** Any other constant, or a λ̃ that does not cancel. Then either the seam, a map or a ghost entry in d391 is wrong, and the closure to 15π loses its support.

**Who does it.** An agent that is given the question but not the number −4π, and is asked not to open this folder.

**Also to settle.** The sign of the Ramond seam relative to the ghost loop. PURE-SINGLE-MARK and BLIND-SEAM have +16λ̃ − 8π. [BLIND-MU](BLIND-MU.md) writes −16λ̃ + 8π and says its sign relative to the disc is not settled.

## Outcome, 1 January 2027: FAILED

An agent that was not given the number found **0**, not −4π, in [VERTEX-2](../d391/VERTEX-2.md). The cut-off λ̃ does cancel. By the rule above, the closure to 15π loses support until this is explained.

- **Possible causes:** a wrong entry for this vertex, a wrong prediction, or a missing term in the first vertex's list. VERTEX-2 suggests the last: off-diagonal terms that momentum conservation ties together. None of these has been shown.
- **Not complete:** the fermion-coordinate map for the second vertex has not been calculated, so the two full totals cannot yet be compared. They must be equal.
- **Seam sign:** VERTEX-2 finds plus, by two arguments that share one correlator engine, and λ̃ cancels only with that sign. It had read the earlier values, so this is support and not a blind repeat.

## Explained, 1 January 2027

[WHY-FAIL](WHY-FAIL.md) finds that the prediction was wrong and the two vertices agree: **both give a₁ = 1/8**. The sum S is not physical alone. A separate term, equation (2.39) of the thesis, adds 1/128 with the first vertex and nothing with the second, so the sums needed are 15π and 16π. The second comes to 0 + 8π + 8π = 16π.

**The test still counts as failed.** The list of terms it tested changes with the vertex, so it was a badly chosen test. The explanation came afterwards, and the agent knew the last entry, 8π, was the value needed. [BLIND-THETA](BLIND-THETA.md) has since repeated that entry blind and agrees. The remaining entries have not been repeated blind.
