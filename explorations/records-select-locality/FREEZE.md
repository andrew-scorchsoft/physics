# Test fixed before data

P28 · D211 · OpenAI Codex · 29 December 2026. Independent implementation after this file and the registry are on the remote. Deterministic, no fits or discarded runs. No laboratory data.

## Record echo

Use registers S,A,B of n qubits each. U copies S by XOR into both targets. For a unit-modulus table d, let W multiply A basis vectors by d(a), V = W U W†. Start both targets blank. Use two calls of V, without free evolution. Between them reset just A_i by the channel with Kraus operators |0⟩⟨0| and |0⟩⟨1|, identity elsewhere. Start S in the equal positive superposition of y and y with bit j flipped, for every ordered i ≠ j and all y with y_i = 1, y_j = 0. Denote flips by superscripts. Measure X and Y separately on S_j.

Predict X + iY (expectations) equals

$$
d(y^j)d(y^i) / [d(y)d(y^{ij})].
$$

Without reset the answer is 1. Completely dephasing A_j between calls kills the contrast to 0, even with the reset. For every basis word both copies after one call must be correct. A clean nonedge gives 1. A graph sign on an edge gives −1. No controls act on the hidden phase table within a call.

* Family 1 uses every simple sign graph on three vertices, d(a) = (−1) raised to the number of edges with both ends set. Family 2, held out from the graph construction, uses n = 4 and d(a) = exp(2πi k_a/97). Draw 16 integers per table in ascending integer a with bit 0 least significant, from Python random.Random(seed).randrange(97), independently initialised once per seed 211, 797 and 20261229.
* Check also the full-input witness on these tables. For each unordered pair i < j maximise the absolute principal angle α of the above ratio over the context bits. All spectator sources zero, spectator A bits equal to a maximising context. Sender source zero and sender A set to 0 or 1. Receiver A in plus, receiver S in a pure positive superposition with probability of 1 equal to 1 for α ≤ π/2 and 1/(1−cos α) otherwise. B blank. Predict the trace distance of the two reduced receiver triples after one call equals sin(min(α,π/2)). Use any maximising context at ties.
* Reject on maximum absolute discrepancy above 1e−10 for any expectation, complex ratio, probability or distance. Check by state evolution and partial trace independently of the analytic method. Any discrepancy must be retained.

## Dynamics without a metric

Four labelled ports, two rounds. Uniform perfect matching, one independent fair success bit per edge per round. Verification success means both edges succeed. With no feedback redraw uniformly each round. With feedback retain the matching after round-one success, else redraw uniformly. Enumerate exactly, no random samples. Predict probability of matching repetition 1/3 without feedback, both unconditional and conditional on both rounds succeeding. With feedback predict 1/2 unconditionally and 1 conditioned on both successes. Require exact fractions. This is a control for filtering and changing the rule.
