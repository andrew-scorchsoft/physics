# D106 · Does adding qubits make quantum behaviour disappear?

27 December 2026 · [Foundations 04](../../../papers/foundations/foundations-04/noisy-pauli.pdf) · AI-assisted research draft, no specialist review

Andrew asked whether a computer with more entangled qubits eventually behaves classically, and whether the cost of reading useful results could consume its advantage. We tried to disprove a universal size limit, then a limit based on the error rate of one pair. Both fail in the models studied.

**The narrow opportunity.** A Bell experiment asks how well two separated machines could reproduce the observed answers by agreeing a plan beforehand. Changing the test on the same quantum state changes the answer dramatically. Designers can compare the expected evidence obtainable from the entire record with what they keep after counting only wins. Evidence is average log likelihood in bits against one best local strategy using the same question distribution. It measures neither the number of useful output bits nor algorithm speed.

## Three comparisons

* **Keep the state and measurements fixed.** At 5% independent phase flips on 1,000 pairs, recording perfect agreement alone leaves under $2.25\\times10^{-20}$ bits of evidence. The full pattern carries over 211 bits. An exponentially rare perfect run can be a terrible summary.
* **Keep the state fixed and change the measurements.** At 12% independent phase flips on 10,000 pairs, even the entire half-overlap record gives under 0.0183 bits. Parallel CHSH gives at least 1.84 bits. The latter bound allows the classical players to see their entire question strings at once.
* **Keep each individual pair's state fixed and change error correlations.** At 12% a single shared decision to flip every pair or none gives over 4,996 bits on those 10,000 pairs in the original test. Measuring one pair at a time cannot determine which noise source is present from the single-pair law alone.

These are calculations with perfect measurement operations. No device data were used. The probabilities are per pair before the trial, never a claimed gate-error threshold. A laboratory run needs a preparation model, setting-independent noise and a way to enforce separation. Failure to match the bounds would challenge those assumptions or the derivation. We have no new forecast for a particular machine. [P12](../../../PREDICTIONS.md#p12) uses a different treatment of circuit noise.

## Where the result comes from

1. [Full proof](BLIND.md) gives the reduction to disagreement signs, finite bounds, threshold, critical square-root scaling, a matching exponential decay estimate in a range above threshold, and a counterexample to using average entropy for arbitrary errors. It was derived independently from the question.
2. [A referee's score](SCORE.md) retains the optimum to within 2.808 bits for a known noise law. An unknown independent phase-flip rate costs at most another $\\log_2(n+1)$ bits in this guarantee. Time to evaluate it can be large.
3. [Direct CHSH proof](SUBSET.md) gives the stronger comparison used in F04. It avoids the [citation issue](REVIEW.md) in the alternative calculation. [Separate review](REVIEW-CONTROL.md) covers the subset proof and the control bounds.
4. [Numerical checks](NUMERICS.md) include finite crossings and direct matrix tests. Run `python explorations/bell-settings/scale/check_scale.py` from the repository root with NumPy, SciPy and mpmath.
5. [Control and depth](CONTROL.md) inverts F03 at four efficiencies, then combines the program length with a separate model of noise throughout an uncorrected circuit. [Computing and classical behaviour](COMPUTATION.md) examines Wolfram's hypothesis, a fading macroscopic signal, the effect of the environment, and the counterweight from error correction.
6. Searches covered [noisy agreement](PRIOR-PHASE.md), [control](PRIOR-CONTROL.md) and the [finished statements](FINAL-SEARCH.md). The classical entropy transition has precedents. Our candidate contribution is the comparison with every local strategy for this Bell test.

## What remains open

Can an efficient referee retain the collective rate? Can one price setting-dependent circuit faults without treating every bad gate as a failed experiment? The size of the best local correction at high noise remains unresolved. None of these answers alone could settle the cost of a useful quantum algorithm.
