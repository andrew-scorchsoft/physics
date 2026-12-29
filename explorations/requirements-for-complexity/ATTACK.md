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

## FALSE if the decoder has unconditioned side information

Take a single epoch, zero protected bits, and independent public Bernoulli(q) coins U_i. Let the noisy output be `Y_i = X_i XOR U_i`. Given X and the other noisy outputs each single-cell law qualifies. Port i, knowing U_i, decodes perfectly at cost one. The coins carry no message information by themselves. This is why the conditional version needs to include those coins, or require independent decoder randomness. It does not challenge an independent channel with genuinely private faults.

Count all noisy inputs that can influence a port, including inputs to shared subcircuits, flags and any adaptive alternatives. Count protected information by the number of distinguishable states, including address choices, presence flags or timing if they can convey information. Fix the noisy alphabet and address space before the message arrives. An observable choice of occupied locations can itself encode the message. A genuinely independent fresh query mask can simply be fixed and removed from each truth table.

## Attempts under the repaired hypotheses

I found no counterexample to the frozen cut with independent faults across the run or to the conditional variant with both repairs. I used the following independent argument to test the strongest apparent escape routes.

* **Correlated faults in a single neighbourhood.** Fix all public information, protected bits, and the values of heavily shared cells. For a deterministic decision on d remaining bits, consider any two candidate laws for those bits under target 0 and target 1. Even after conditioning on any fixed outside configuration of positive probability, each sequential probability of a one lies in [q,1−q] by averaging the full conditional. The two laws can even use different outside configurations. Given a generated prefix, let u and v be the two candidate probabilities for the next one. Take a fresh BSC(q) reading of the target. On readings 0 and 1, emit a one with respective probabilities `((1−q)u−qv)/(1−2q)` and `((1−q)v−qu)/(1−2q)`. Both lie in [0,1] and generate the required probabilities. Thus d independent readings can simulate the candidate pair. With equal priors their best error is the majority tail with fair ties, by direct likelihood comparison. For at least one target, every admissible law gives that decision error at least this large, or a pair would beat majority. This fixes an unfavourable target independently of all the unobserved cells. The central binomial term alone gives a lower bound `c(q) exp(−Cd)/(d+1)` for a positive constant c(q). For erasures take the target opposite the all-erased decision, with error at least `p^d`.
* **Hub, parity and protected advice.** Write D for C or ln(1/p) as appropriate. Along any subsequence staying a fixed amount below the proposed constant, some fixed ε,δ > 0 give at least (β+δ)k ports of degree at most `(1−ε)ln(kT)/D`, by summing the other degrees. Reveal the cells used by more than `(ln k)²` ports. There are o(k) such cells since T is polynomial. The hub values, even with erasure flags, and the protected word have at most `2^(βk+o(k))` joint possibilities. For each, the unfavourable targets form a fixed string on those low-degree ports. A uniform message matches fewer than ηk of these targets with probability at most `2^(−(β+δ)k) sum_{j≤ηk} binom(k,j)`. Choose η small enough that binary entropy is less than δ/2 and union-bound over all possibilities. This covers even message-dependent choices of the protected word and hub values.
* **Synchronising the remaining errors.** For each nonexceptional message and realised advice, greedily retain ports with disjoint residual inputs among the ηk unfavourable ones. Each selection removes at most `1+O((ln k)³)` candidates. Exposing earlier selected inputs only conditions on cells outside the next neighbourhood. Each next error probability therefore remains at least a constant times `(kT)^(−1+ε)/ln k`. Multiplying conditional success bounds gives per-epoch failure at least a constant times `min(1,(kT)^ε/(T (ln k)^4))`, uniformly on surviving histories. This defeats a fixed positive run-success requirement for growing T. For T = 1 the same product bounds success by an exponentially small exceptional-message fraction plus `exp(−Ω(k^ε/(ln k)^4))`, which tends to zero.

The conditional lower bound concerns every admissible law. Independent repetition attains the leading constant for an available independent channel. A guarantee of achievability against every message-dependent law would be false since unbiased noise independent of the message also qualifies.

## Scope

A designer comparing simultaneous ports can use the distinction between a common failure across time and fresh conditional risk. The count charges a common input once for each port it can influence. It gives no corresponding bound on physical storage, energy, realised probes or distance. It supplies no test of fundamental physics or empirical prediction by itself. A remaining question is what time factor survives if a physical channel refreshes its errors only once per block of epochs.
