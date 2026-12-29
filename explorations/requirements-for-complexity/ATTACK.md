# Independent attacks on the simultaneous storage cut

This tests when a designer of a parallel memory can claim a logarithmic cost for delivering every bit reliably. A family below the constant, with every dependency charged and every source of side information accounted for, would kill the claim. I read the freeze, without a proposed proof.

## FALSE if the conditional noise bound holds only one epoch at a time

Take `T = k`, no protected bits and `q = 1/8`. Set
`C = −ln(2√(q(1−q)))`. Choose the least odd positive r with
`(7/16)^r ≤ 1/(100k²)`. This only needs integer arithmetic and gives
`r = ln(10k)/C + O(1)`.

Give each bit its own fixed bank of r copies. Choose independent Bernoulli(q) errors for every position of every bank **once per run**. Reuse those errors every epoch. The messages themselves are fresh independent uniform strings. Even given the entire sequence of messages and every other cell in the same epoch, a cell has probability q or 1−q of being one. Each port takes majority before applying its fresh mask.

A bank gives the wrong majority precisely when its fixed error count S is above r/2. For t = ln((1−q)/q), Markov's inequality gives
`Pr(S ≥ r/2) ≤ E exp(t(S−r/2)) = exp(−Cr) ≤ 1/(10k)`.
Hence the whole run succeeds with probability at least 0.9 by a union bound on **k** banks. Its incidence ratio tends to `1/(2C)`, half the proposed lower bound. Independent error vectors in different epochs would remove this example. The same reuse of erasure patterns breaks the time factor if independence in the freeze is read as spatial only. For erasures take r with `p^r ≤ 1/(10k)` and count the event that no bank is ever entirely erased.

A sufficient repair is to impose the single-cell bounds after conditioning on the past, including previous success or failure, the current message, the protected state, every decoder-visible random seed and all other noisy cells of this epoch. Require the message to be fresh given the past. The noise can still depend on the past. For independent faults specify independent draws across cells and epochs.
