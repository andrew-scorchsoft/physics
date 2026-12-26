# Is there a hidden tax on many quantum branches? (T11-108)

**No sign of one at 56 qubits.** Any error the machine's known faults don't explain is below 0.00024 per two-qubit gate (95%). That's 0.00012 per qubit per layer, eight times inside our 0.001 target. Allowing for two faults we found in the bookkeeping, a cautious limit is about 0.0002 per qubit per layer. This doesn't meet the project's bar. No separate referee has checked it.

## Results

| Test | Result | 95% limit | Status |
|---|---|---|---|
| 1A: error per gate growing with size, as planned | 0.000001 ± 0.00005 | 0.00008 | NUMERICAL, but the model fits badly |
| 1B: same, with measured memory error removed | -0.00006 ± 0.00007 | 0.00012 | NUMERICAL |
| 2: excess over the parts, 56 qubits, per gate | -0.00001 ± 0.00015 | 0.00024 | NUMERICAL |
| 3: G-squared term, 56 qubits | (0.7 ± 0.8) × 10⁻⁶ | 2 × 10⁻⁶ | NUMERICAL, weak |

- Tests 1A and 1B are per extra 16 qubits. Limits never go below the zero-excess value.
- At 56 qubits the measured error per gate is 0.00315(10). The parts predict 0.00316(11).
- The planted tax of 0.0005 was found in at least 99.5% of simulated runs.
- Our return rates match the paper's Figure 9(a).
- Cross-entropy, up to 40 qubits, agrees: excess 0.00005 ± 0.00016 per gate.
- T11-108's threshold is met for 40 and 56 qubits. We didn't test the 98-qubit Helios part of the claim.

## What was wrong with the plan

- **Test 1 can't tell a tax from waiting time.** Moving more ions takes longer, so ordinary memory error more than doubles from 16 to 32 qubits. "Ordinary faults give e1 = 0" is FALSE on this machine.
- **1A's zero is a cancellation.** Small sizes give a rise and large sizes a fall. Without the later 40-qubit set, 1A gives a false "hint" at more than 3 standard errors. Removing measured memory error clears it.
- **The nearest component set came after upgrades.** We used benchmarks run alongside the experiment instead. The plan's version gives 0.0003 per gate.

## Dull causes

**Could hide a tax:**
- Memory faults strike several ions at once, so the parts over-predict the loss.
- Single-qubit errors are counted twice in the parts.
- Drift between circuits flattens the decay.

**Could fake one:** longer waits, heating, crowding, leakage, or the later 40-qubit runs.

## What the limit means

- It covers one reading of Wolfram's idea: lost accuracy that grows steadily with qubits, on one machine, up to 56 qubits and depth 24.
- It **can't** prove or disprove P=BQP.
- It **doesn't cover** a cost in time, a sudden breakdown at larger sizes, or a tax too small to see.
- "Number of branches" depends on how you count. The unlinked transport runs also have 2^N branches in the readout basis. If the tax counts those, 1B and test 2 subtract it as memory error. We only limit a tax tied to **entanglement**.
- A tax already in two-qubit benchmarks would be missed too.

## Already known

Slagle (arXiv:2108.02201) proposed this kind of test in 2021: run a circuit and its inverse, then look for extra loss. That idea is KNOWN. It gives no limit per gate. Kalai and colleagues (arXiv:2512.10722) used this dataset, but not its mirror fidelities. Palmer (arXiv:2510.02877) predicts trouble at 200 to 400 qubits, beyond this data. A short search on 26 December 2026 found no earlier limit like this.

Details and data commits are in `LOG.md`.
