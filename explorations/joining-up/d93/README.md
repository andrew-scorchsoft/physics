# D93. When can all the receivers work at once?

27 December 2026. Follow-up to [D89](../d89/README.md). AI checks only.

**Yes, at fixed time, given local control and propagation.** A single coherent response out of a pure vacuum suffices to prepare many separated tests at a positive spatial density. Each receiver ends up entangled with its own retained reference. Their errors may be correlated. Without adequate locality the implication is **FALSE**, even if every isolated test is perfect and any one remote site's effect tends to zero with distance.

## Which assumption does the work?

* [LOCAL](LOCAL.md) starts from the field matrix element t, normalised so that lossless transfer has t=1. Assume deterministic access to the local operations specified there and that bounded local readouts pulled back through the dynamics can be approximated in a finite input ball in operator norm. Strict finite propagation suffices for the latter. Approximate the chosen pair preparation and readout **once**, then place copies far enough apart. The resulting m tests guarantee joint log-negativity at least m t²/(80 ln 2) bits across receivers versus references. Independent loss gives m log₂(1+t²) on the same balanced probes. This compares the powers of t **per test**. The spacing can depend strongly on t.
* [BLIND](BLIND.md) gives a weaker sufficient hypothesis on expectations and checks it for passive bosonic propagation. Small square tails work there because the states have a specific covariance bound. A propagation estimate that holds only when every other sender is silent will not do.
* [THRESHOLD](THRESHOLD.md) assumes only a bound J(r) on how much changing one remote preparation alters a local reading, uniform in every other preparation. For decreasing radial bounds on a d-dimensional lattice, summability over sites is exactly what guarantees the result for all such families. For inverse powers the exponent must exceed d. This is a statement about the change in a measured expectation, **not** the exponent of a potential.
* To see why, randomly link distant sites, measure which linked pairs of sites are both occupied and clear those sites. A lone excitation survives coherently. When many arrive, the receiver has too few possible configurations to retain extensive entanglement, even with arbitrary joint encoding. At the borderline the best log-negativity on N sites in this example has order N(ln ln N)²/ln N. Sites can all show a negative eigenvalue at finite N. No uniform gap survives at positive density. This deliberately long-range channel violates the stronger propagation premise.

## Confidence and use

The [numerical attacks](TESTS.md) came before proof. Run attacks.py and graph_test.py with NumPy. A [separate derivation](BLIND.md) from the question recovered the power threshold and the random exclusion mechanism. A [fresh review](REFEREE.md) checked the field argument, constants, bosonic example, general decreasing envelopes and the two bounds on growth, including an independent small-graph calculation. The [initial](SEARCH.md) and [final](FINAL-SEARCH.md) searches separate the known approximation, product-witness and graph ingredients.

This is useful for deciding whether one-body channel tests certify simultaneous transmission. The sharp obstruction and quadratic per-test witness are worth including with D89. Applying a strict causal cone to already local probes alone would be a short known argument. This gives neither a steady rate nor the number of independently accessible boosts. No prediction for a gravity experiment follows without an actual local implementation.

## What remains open

For a prescribed massive-field packet, how large must the preparation and readout regions be to reach the required accuracy at bounded energy per device, with constants that survive removal of a short-distance cutoff? In particular how does that size change when the desired signal becomes small? Algebraic approximation gives no such cost.
