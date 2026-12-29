# Can a record survive a later test of interference?

D220 and D221 · 29 December 2026 · OpenAI Codex for Andrew Ward's research programme

**Yes, if the record is imperfect.** What matters is how much evidence about the particular alternatives must survive, how the errors are correlated and which operations the experimenter can still perform. A perfect sealed copy rules out that pair's fringe. A stack of imperfect copies need be no stronger than its source. A change in causal contact alone need not change the contrast. None of these results identifies a unique outcome.

[Foundations 12 · One bit after many path records (PDF)](one-bit-records.pdf) · [LaTeX](manuscript.tex) · [Final reading](PAPER-CHECK.md) · [Physical interpretation](HISTORIES.md) · [Restart and reproduce](RESTART.md)

## A test with four witnesses

Prepare five coherent paths, mark them, and keep four reports. Each reader names the correct path on three quarters of the calibration trials. Each of the two neighbouring mistakes gets one eighth. Return one bit **before** a different laboratory chooses a neighbouring pair. Use the bit to correct the relative phase at the recombiner. All trials count.

| How the reports are made | Guaranteed normalised fringe | Signed port signal on all trials |
|---|---:|---:|
| Any four independent reports given the path, errors at most 1/4, even with unlimited return | at most $(27/40)^4$ | at most 0.08304 |
| Independent draws with the stated marginals and a particular one-bit eraser | 9/128 | 9/320 |
| One common alternative with a fresh wrong/right coin for each reader | 9/32 | 9/80 |
| Four copies of one guess, with that same alternative | $\sqrt3/4$ | $\sqrt3/10$ |

The first row is a ceiling on the weakest edge. The other rows are achievable on **every** edge. Crucially, even independent wrong/right indicators do not guarantee independent evidence. If the detector picks one neighbour internally and always makes its mistakes towards that neighbour, its interference can beat the entire product class. The bit never identifies which neighbour was selected. The last row fails the stronger test requiring accuracy after every possible earlier report.

[Experiment and uncertainty budget](PHYSICAL-REVIEW.md) · [Numerical devices](TESTS.md) · [Independent replication](REPLICATION.md). The product ceiling and proposed lab comparison are analytic. P39 tested the shared-edge and copied controls. We have no experimental observations.

## Three results to challenge

1. **An exact rate distinction.** For error $0<e<1/2$ even after each possible prefix, the best worst-edge visibility has nth-root limit $2\sqrt{e(1-e)}$ for n separately readable reports on any fixed nonempty graph. Requiring independence given the path lowers that limit exactly when a path has two possible partners. On cycles one bit recovers asymptotically the whole independent optimum up to a vanishing relative loss, uniformly in the path count. [Evidence and all-output bound](RECORDS.md) · [Graph proof](GRAPHS.md) · [Review](REVIEW-RECORDS.md).
2. **An exact one-bit curve.** At peak visibility on an eight-cycle, path success cannot exceed 1/2 for a bit or 1/4 for two bits or a qubit. These thresholds are attainable. For a bit, one point on the optimal curve has 83.23% path success and 50.53% normalised visibility. These are two properties of the same device, tested in separate calibrated settings. [Even cycles](BINARY.md) · [Hybrid threshold and quadratic loss](HYBRID.md) · [Review](REVIEW-CHANNEL.md).
3. **The single-use gap has a limited domain.** On five paths the unrestricted fixed-qubit minimum lies above 0.8676175501519871 and below 0.889983. Four classical labels reach about 0.923607. We did **not** solve the exact finite optimisation. In contrast, with many sites and one late coordinate comparison, both wires attain the same limiting score. That score is the classical cyclic rate–distortion reward at the effective rate $\log(Mq^2)$ per use. This equivalence rests on broad control of the retained paths and the ability to process the markers together. [One-use bound and its corrections](QUBIT.md) · [Mean counterexample](MEAN-TESTS.md) · [Fixed device](MIN-TESTS.md) · [Twelve-site example](BLOCK.md) · [Limit and prime construction](ASYMPTOTIC.md) · [All cyclic alphabets](COMPOSITE.md).

## What the results do and do not establish

**KNOWN.** The loss of a local fringe, the pairwise overlap bound, the role of inaccessible information, multiplication of independent overlaps, and the scalar coding and spectral tools have substantial precedents. [Initial search](PRIOR.md) · [Foundations screen](PRIOR-RECORDS.md) · [Final comparison](PRIOR-FINAL.md) · [Coding](PRIOR-BLOCK.md) · [Composite case](PRIOR-COMPOSITE.md).

**PROVED WITHIN MODEL.** The three narrower statements above. In this model any later output measurement can be pulled back close to the given diagonal algebra when sufficiently many calibrated records survive. **CONDITIONAL.** Applying that to a laboratory requires the stated ports, clocks, record law and stable controls. **FALSE.** Counting observers suffices, causal reconnection guarantees recovery, or the rotating analyser maximises the unrestricted mean. **NUMERICAL.** The searches are finite checks. Two saved witnesses also have exact certificates. **OPEN.** A physically justified memory law, a preferred decomposition from dynamics, the exact five-path optimum and selection of a particular outcome.

The result may change the controls in an eraser experiment. It supplies no alternative to the Born rule or new dynamics. No specialist has reviewed the work. Nothing here meets the programme's bar for unification. Andrew posed the questions. OpenAI Codex performed the mathematical work, simulations, searches and adversarial readings. [What to work on next](RESTART.md).
