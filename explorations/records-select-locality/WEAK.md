# D211 · Independent check of weak phases and resets

**NUMERICAL.** All 26 supplemental trace distances passed. The largest
absolute error was $3.33\times10^{-16}$ against a rejection threshold of
$10^{-10}$. No cases failed or were discarded.

I used the plans in [SUPPLEMENT.md](SUPPLEMENT.md) and [FREEZE.md](FREEZE.md)
at commit `3696ea6456f772dd8118768c008f5679cbac70c7`, without reading the
earlier implementation. Run `python check_weak.py` with NumPy to print all
26 observed and predicted values, absolute errors and the separate coverage
count. The program exits with an error after listing any failures.

## Method

I propagated amplitudes on four registers, S, A, B and one extra qubit
initialised to zero. Each call applied the conjugate phase on A, permuted
both targets by XOR with S, then applied the forward phase on A. For the
reset I swapped bit 0 of A with the extra qubit, which took no further part.
For the conjugated reset I also applied the conjugate and forward phases
immediately before and after the swap. I contracted the final state with
its complex conjugate over all discarded qubits, including the extra one.
Half the sum of singular values of the difference between the reduced
density matrices gives the distance. I kept the numerical values unclipped.

## Two blocks

In the first two columns of results I kept the receiver triple after one call.
For the echo I kept just the receiver source after two calls with a reset,
comparing each device with its unphased counterpart. Values below are rounded.

| Phase | Full input | Blank targets | Reset echo |
|---|---:|---:|---:|
| π/12 | 0.258819 | 0.130526 | 0.130526 |
| π/6 | 0.500000 | 0.258819 | 0.258819 |
| π/3 | 0.866025 | 0.500000 | 0.500000 |
| π/2 | 1.000000 | 0.707107 | 0.707107 |
| 2π/3 | 1.000000 | 0.866025 | 0.866025 |
| −π/4 | 0.707107 | 0.382683 | 0.382683 |

Four full-input cases tested the interior of the distance range. At 2π/3
the full witness uses probability 2/3 for receiver source one and still
gives perfect discrimination. The blank and echo distances agree for each
of these inputs, even though they use different operations.

## Three blocks

I kept all three returned sources and used the unphased device with an
ordinary reset as the reference in both columns.

| Support of r | Ordinary reset | Conjugated reset |
|---|---:|---:|
| {0, 1} | 0.866025 | 8.05 × 10⁻¹⁷ |
| {1, 2} | 0.866025 | 8.14 × 10⁻¹⁷ |
| {0, 2} | 0.866025 | 3.97 × 10⁻¹⁸ |
| {0, 1, 2} | 1.000000 | 4.53 × 10⁻¹⁷ |

## Original coverage, checked retrospectively

The earlier endpoint count was known. I enumerated all eight labelled
three-vertex graphs and evaluated their phase differences modulo 2. Their
24 unordered pairs gave 12 zeros and 12 units. For each four-bit table I
regenerated all 16 integers, evaluated each square in integer arithmetic
modulo 97 and took the maximum absolute principal residue over the four
contexts per pair.

| Seed | 01 | 02 | 03 | 12 | 13 | 23 |
|---|---:|---:|---:|---:|---:|---:|
| 211 | 48 | 43 | 41 | 48 | 35 | 44 |
| 797 | 27 | 42 | 37 | 44 | 27 | 43 |
| 20261229 | 46 | 45 | 46 | 28 | 44 | 37 |

A residue magnitude of at least 25 reaches the π/2 threshold. The smallest
maximum was 27, so all 18 seeded pairs gave unit distance. The combined
count was **12 zeros, 30 units and no intermediate distances**.

This checks the specified finite circuits. It leaves open whether real
recording hardware allows the assumed local reset and preserves enough
coherence to see the difference.

OpenAI Codex · Independent numerical implementation and check.
