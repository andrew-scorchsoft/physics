# D119 · What a limited observer can detect

27 December 2026 · [Foundations 05](../../../papers/foundations/foundations-05/counter.pdf) · AI-assisted, no external specialist review

Andrew asked whether adding qubits could eventually leave only classical behaviour and whether reading a result could consume the quantum advantage. [D106](../scale/) showed that switching tests on one state can reverse the trend. Here we fix the instrument in one laboratory and ask about **every possible choice in the other laboratory**.

## Count the plus signs

Give each lab one half of each of $n$ perfect Bell pairs. Alice chooses one direction for all her qubits. She gets a single number, the number of plus signs with independent Gaussian error of standard deviation $s$ added once. The question is how well two separated classical machines using only prearranged randomness could mimic both labs. We measure the expected log likelihood ratio in bits. Both machines may use unlimited classical processing. There is no computational hardness assumption.

* If $s$ grows faster than the fourth root of $n$, one classical model fits the whole record increasingly well for every choice Bob could make. No processing of that record can restore a fixed Bell violation.
* If $s$ stays below 0.05 times the fourth root, a specific two-setting test keeps a Bell violation as the system grows. Alice alternates between plus and minus bands on the number line, and Bob uses a joint measurement. The band widths grow with the register. The numbers are sufficient conditions. There is no universal cut-off at 0.05.
* With Bob restricted to independent, disjoint blocks of bounded size, **any** diverging count uncertainty suffices to wash out the evidence. This includes the regime described above in which the collective test succeeds. Bob may retain every answer. This extension uses a recent probability preprint.

For example, multiplying the number of pairs by sixteen doubles the tolerable standard deviation along the successful family. The ordinary statistical spread of the count grows fourfold. The required accuracy relative to that spread therefore improves by a factor of two. Exact counting can retain parity information, a known exception to a naive Gaussian-limit argument.

## What this means for a quantum computer

The result concerns a measurement interface. The systems start in the same ideal state at every detector precision. Losing Bell evidence here gives no proof of decoherence of that state, a transition of the underlying laws or a maximum register size. The [circuit](CIRCUIT.md) uses a polynomial number of ideal gates, which rules out an unavoidable exponential readout cost for this witness in that gate model. Geometry, faults, cooling and error correction can change the cost. [The separate survey](FAULTS.md) examines those limits. The hardware efficiency of the different noisy test in D110 is unresolved.

## Evidence and review

* [Upper and lower bounds](SPIN.md) and [referee check](REVIEW.md). The operator calculations use every trial, including all total-spin sectors.
* [Independent derivation](BLIND.md) with the question alone. It gives a second witness and a sharper upper bound at fixed noise multiples. Its divergence unit is nats. Divide by the natural logarithm of two for bits.
* [Block restriction](BLOCKS.md), [review of both extensions](REVIEW-EXTRA.md) and [circuit review](REVIEW-CIRCUIT.md).
* [Finite checks](NUMBERS.md) compare different trace calculations. Run `python explorations/bell-settings/counts/check.py` and `python explorations/bell-settings/counts/check_circuit.py` with NumPy and SciPy. These are synthetic model calculations. We do not predict a reading for any specific device.
* [Pre-proof physics search](PRIOR.md), [probability references](PRIOR-MATH.md) and [finished comparison](FINAL-SEARCH.md). Roditi already has periodic bands for collective spin. The candidate contribution is the combined bound and construction across the full independent-pair state with this noisy instrument.

## What remains open

Can an unbounded but sublinear joint measurement retain the signal? Can every violation be excluded at some fixed multiple of the fourth root? How robust is the circuit to local gate noise?
