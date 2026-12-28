# Can the evidence be read efficiently?

D110 · 27 December 2026 · AI-assisted, no specialist review · Checked by one AI referee ([REVIEW.md](REVIEW.md))

[Foundations 04](../../../papers/foundations/foundations-04/) found that a large noisy Bell test on $n$ entangled pairs holds about $n(1/2-h_2(p))$ bits of evidence against every local explanation. Here $p$ is the phase-flip rate per pair. Reading that evidence means summing over every error pattern consistent with what was seen, which can take exponential time. This folder asks whether a referee with an ordinary computer can still get the evidence out.

**Two answers.**

* **For the original test, probably not.** Scoring it is as hard as decoding a random error-correcting code. If the standard "learning parity with noise" assumption from cryptography holds, no fast referee keeps more than about $3\log_2 n$ bits. That holds as long as the referee has no secret shortcut tied to how the questions were chosen.
* **For a slightly different test, yes.** Split the pairs into blocks of about $\log_2 n$ pairs, each with its own independent question, all asked at once. Each block can be scored by brute force. The total cost is polynomial, and the loss is under $2.6/\log_2 n$ bits per pair. The key step is a proof that local models cannot gain much by coordinating answers across blocks.

**What it means.** For this kind of test, evidence held in the data and evidence a computer can extract can differ hugely. The gap comes from how the questions are chosen, not from the physics: blocking the questions closes it at leading order. Joint measurements on about $\log n$ pairs at a time are enough to reach the full rate. The price is slow convergence. At practical sizes the block test keeps most of the evidence only at low noise.

**Status.** Both results are proved. One referee checked them line by line and found no errors. The hardness result rests on a standard cryptographic assumption. We found no earlier example of either result, but both use standard tools. Neither is a breakthrough.

* [Proofs, numbers and open questions](EFFICIENT.md)
* [Referee report](REVIEW.md)
* [Sources](PRIOR.md)

## What remains open

Can a fast referee lose less than $n/\log n$ bits under any question design? Can the per-block constant be improved? See [EFFICIENT.md](EFFICIENT.md) for the full list.
