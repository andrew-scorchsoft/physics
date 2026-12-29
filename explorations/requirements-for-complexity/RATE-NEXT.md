# D217 candidate route for a prescribed storage rate

**CONJECTURE.** In the fixed-support binary memory model of
[RATE-BLIND.md](RATE-BLIND.md), for each fixed feasible $R>0$ and fixed
noise level, there might be a $\delta(R)>0$ such that $k/m\ge R$ forces
$L\ge (2+\delta(R))k\ln k/C$ asymptotically. This would distinguish the
cost at a specified density from the best common bound over positive
densities, which matters when the designer cannot buy extra cells.

This is a proposal for a separate search and check. No experiment or
refereed argument is recorded here. OpenAI Codex prepared the outline.

## Cheap test that could kill the proposed route

First test the local step on a single sign. Put a binary pattern of length
$n$ on each side of that sign, with an arbitrary distribution on each
side. Require both distributions to have largest atom at most
$\exp(-\eta n)$ for a fixed $\eta>0$. Ask whether almost all independent
opposite pairs can have distance $(1/2+o(1))n$ while both sides have
uniformly tiny error $\exp[-(C/2-o(1))n]$. An example would kill this
local approach without having to construct a whole memory. A useful
test family pairs $(v,v)$ against $(w,-w)$ for independent uniform sign
strings $v,w$. Every cross-distance is exactly $n/2$. Check erasures
separately because the observation can identify the erasure pattern.

## Candidate steps to check

Assume deterministic encoding, independent fair source signs, fixed
supports, joint success bounded below as in the original question, and
one of the two independent noise models there. Suppose the coefficient
two can be approached with $m\le k/R$. Use the good message class and
the short ports from the bound. Write $X$ for the conditioned source,
$Y$ for the encoded signs before noise, and $n=|S_i|$ for a port.

1. **Near equality.** Check that almost every port then has
   $n\sim 2\ln k/C$ and that almost all independent opposite pairs at
   such a port have distance $(1/2+o(1))n$. The proof would need to keep
   track of the ports and messages discarded at each step.

2. **Entropy on both sides.** Try removing cells of degree below
   $\epsilon\ln k$ for a small constant depending on $R$. The pair
   distance condition might force the remaining observations before
   noise to determine most source signs accurately. If so, try charging
   their joint entropy to many short ports. Check that high degree is
   counted among the retained ports themselves.

   In a fixed cell order consider the random information
   $w_j=-\ln P(Y_j\mid Y_{<j})$, evaluated on the actual message.
   Estimate the aggregate imbalance
   $\sum_i |\sum_{j\in S_i}\mathbb E[X_i w_j]|$ using the correlation
   bound in the independent derivation. Check the second moments and
   the change in the chain rule when conditioning on one sign.
   The desired conclusion is linear pattern entropy on **both** sides
   for a positive fraction of ports. Average entropy over the two sides
   alone would be insufficient. Check that deleting high-error messages
   still permits restriction to sets of fixed positive probability
   with exponentially small individual pattern probabilities.

3. **A local test of two distributions.** For opposite patterns $U,V$
   consider an auxiliary observation $Z$ with ordinary noise on equal
   positions. On differing positions use a fair sign for flips or a
   certain erasure for erasures. With $V$ fixed, compare the resulting
   law $W_{U,V}$ with its mixture $Q_V$ over $U$. Try distinguishing one
   pattern from that mixture by estimating its Hamming distance from the
   generating pattern. Candidate coordinate statistics for the generating
   sign are $2Z/(1-2p)-V$ for flips and
   $2V\mathbf 1_{Z\ne *}/(1-q)-V$ for erasures.

   Check whether a small Hamming ball has exponentially small mixture
   mass after allowing for fluctuations of this estimate. What is needed
   is a positive linear lower bound on $\ln(W_{U,V}/Q_V)$ with high
   probability. An expectation bound alone could lose the conclusion on
   the decoder's decision event. The final check would compare $Q_V$
   with the true noisy law for $V$, and repeat with the sides exchanged
   under the very same joint experiment. Both transfers would have to
   preserve vanishing error, with constants uniform over the selected
   ports. Verify all likelihood supports, especially for erasures.

## What remains open

Can a positive storage rate force enough pattern entropy on both sides
of a single sign to make the local test apply? If any step fails, record
whether it refutes the proposed method or the rate conjecture itself.
