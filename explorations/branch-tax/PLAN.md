# Locked plan: is there a hidden tax on having many quantum branches?

Written and pushed on 26 December 2026 (T11-108), before opening any result file. We'd already read the two papers, which say that their totals agree with their part-by-part errors. So this isn't fully blind: we expect no tax, and the new thing is the size of the limit.

## The idea being tested

Wolfram expects that pulling many threads of history back into one answer costs as much as the quantum speed-up saves. His group gives no formula. We test one simple reading: the cost appears as lost accuracy that ordinary faults don't explain. **A cost in time, or one below our limit, would escape.**

## Data

Public raw results from Quantinuum's H2 machine: `CQCL/random-circuit-sampling` on GitHub, for arXiv:2406.02501. Mirror circuits run forwards and then backwards, so the right answer is known. We use every mirror (MB) set: all sizes at depth 12, and all depths at 40 and 56 qubits. The `Transport_1QRB` sets move the qubits in the same way without linking them, so they measure ordinary memory loss with almost no branching.

## The tests

F is the fraction of shots that return the right answer. N is the number of qubits, and G the number of two-qubit gates, counted from the circuit files.

1. **Does each gate get worse as the machine fills up?** Fit -ln F = a N + G (e0 + e1 (N - 40)/16). Ordinary faults that act on one or two qubits at a time give e1 = 0. A tax that grows with the logarithm of the number of branches gives e1 > 0. **Main result: e1 with its error, and a 95% upper limit.**
2. **Is the total worse than the parts predict?** Compare the fitted error per gate with the separately measured parts (two-qubit gates, memory, readout). Quote the largest unexplained excess per gate at 95%.
3. **Does depth matter more than it should?** Add a term in G squared at 56 qubits. Ordinary independent faults give zero.

Use a binomial likelihood, plus a bootstrap over whole circuits, because circuits differ from each other.

## What would count

- **A hint of a tax:** e1 above zero by more than 3 standard errors, in the likelihood fit and in the bootstrap. Then check dull causes first: more crowding, longer waits, heating.
- **No sign:** otherwise. Report the limit.
- **A useless test:** the 95% limit on the excess per gate is bigger than the measured error per gate itself.
- **The T11-108 claim holds** if the 95% limit on the extra error is below 0.001 per qubit per layer in test 2. One layer has N/2 gates, so that's an excess of 0.002 per gate.

**Planted signal check:** add a fake tax of e1 = 0.0005 to simulated data, and show that the method finds it.

## Who does it

A separate agent that didn't write this plan. Any change to the plan gets written down with its reason.
