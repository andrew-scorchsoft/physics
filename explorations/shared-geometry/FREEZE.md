# Two prospective checks

D197, 28 December 2026. Frozen by the lead before running either test. Independent implementations by another agent. Both are synthetic. No parameter fitting or exclusions. The first checks ordinary quantum dynamics. The second is a finite sample bet, stronger than a rate statement.

The [frozen commit](https://github.com/andrew-scorchsoft/physics/commit/926cdfef544df8c1a09171ac2218948894a9b971) called the circuit prediction P24. After #101 merged we changed its ID to P26. Registry cross-references now point to the corresponding result IDs. Its protocol and test criteria are unchanged.

## P26 · Can a scheduled calibration separate two otherwise identical archives?

Open two one-way delay lines to readers A,B. A kept record is a full three-bit word. Independently of the word, draw capture flags in order 00,10,01,11 from

* I, probabilities (1,3,1,3)/8, independent with rates 3/4,1/2.
* II, probabilities (9,3,1,3)/16, correlated. In passive operation double the underlying Poisson intensity everywhere. Keep the same chronology. Discard 00 events completely.

Inject a scheduled test word with the same law of flags in either device, without doubling the number of calibration trials. Distinguish the uniform coherent superposition of eight words from its uniform mixture. Also test every basis word separately. Write each enabled register by bitwise XOR. Release the two records at hop distances (1,3), then (3,1). One edge carries a three-bit register per step. Give the tester T=0,1,2,3 return steps. No other path. Undo all returned copies by XOR at the source. Test the rank-one projector onto the uniform superposition there by a coherent flag with the Lüders update. Rewrite the returned registers from the resulting source, and read all registers only after the flag has been set. Account for fixed local processing outside T. Compare a control that retains an extra perfect copy regardless of flags and never returns it.

Predict a signed flag gap of 7/8 times the probability that no enabled copy is still away. At the early deadline this is 7/64 versus 63/128, at the late deadline 7/8 for both. Word error is 7/32 at the final source and on each returned enabled copy, zero on each unreturned one on basis trials. Extra-copy control has zero gap. Reject on any absolute error over 1e-10 in direct circuit simulation. Also compare a second implementation. A real scheduled test needs trusted sampling, isolation and noise bounds.

## P25 · Can a common order correct a density bias at modest sample size?

Use a Poisson sample of intensity 2048 per unit volume on (i) a unit square with strict coordinatewise order (null coordinates), (ii) the unit time slab with three spatial coordinates on a flat unit torus and strict chronological order using shortest periodic distance. Volumes one. For each point let p=q=0.5+0.34 tanh(6(t-0.5)), with t the mean of the null coordinates in (i), ordinary time in (ii). Draw A and B independently conditional on the point. Discard misses. Randomly permute the union. Toss an independent fair coin per visible point, using the same coin for a match. Use both directions of sample splitting and average the estimates. No coordinates, true count, time, cross-order between exclusive events or retention probabilities in the estimator.

For each half, n visible events, use the opposite half's matched points as anchors. Distance is the count of unequal ternary relations (before, after, neither) to them. For m=2 through min(n,32), make fresh groups of m. Take the first remaining point and its m−1 nearest remaining neighbours, ties by permutation order. Remove them and continue, discarding the last short group. Each complete group contributes zero if it contains any match, otherwise (A-only count)(B-only count)/(m−1). Sum over groups and m, add n and divide by 1024. The comparator uses the entire unsplit union, adding (A-only total)(B-only total)/(1+matches) to its size, then dividing by 2048.

NumPy default_rng, seeds 197000 through 197039 individually for (i), add 1000 for (ii). Draw in order count, N by d coordinates (time first for ii), N A uniforms, N B uniforms, permutation of visible points, independent union uniforms below 0.5. Test mean absolute error across 40 trials in each setting. Predict strictly smaller error than the pooled comparator in both. A tie or loss anywhere fails. Log the error and bias in both settings either way. The truncation at 32 is for this benchmark only.
