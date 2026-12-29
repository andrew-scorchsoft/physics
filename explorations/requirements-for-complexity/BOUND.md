# The price of independent answers with shared storage

D212 · 29 December 2026 · mathematical result within a specified model. The [design freeze](FREEZE.md) conjectured the erasure case with no misses. This version allows a growing number of errors and a correlated finite-temperature class. It would matter for someone comparing reliable architectures by how many noisy inputs could affect their answers.

## 1. Experiment

In each of $T$ epochs an independent uniform $k$-bit message $M$ arrives. Bit $i$ is due at port $i$ after a storage interval. Fresh public XOR queries can be removed locally. A wrong bit or a miss costs one. For a converse replace every miss by zero, which never increases the error count. For the whole run let $F$ count errors. For integer $f$ demand $\Pr(F\le f)\ge0.9$. The epoch order is given. There is no distance or signal speed.

Condition on the complete past including actual successes, and on fresh public randomness independent of the message. Before the message arrives, fix the binary cell addresses and sets $S_i$ allowed to influence each port this epoch. They may depend on that past. Let $L$ be the maximum of $\sum_i |S_i|$ over all epochs and histories. This counts a shared cell once per port it might affect, even through intermediate gates. Within its set a decoder may be arbitrary. All clean side information about this message together has at most $2^b$ values, including timing, occupied addresses, delegated memory, rule changes and flags. Call that value $Z$. Each port can use all of $Z$. Independent decoder coins can be fixed as public coins. There is no later uncharged message path or fault oracle.

Two alternative channel classes follow. Parameters are fixed with size.

* **E**. Jointly write any binary word and $Z$, possibly at random. After writing, erase cells independently with probability $0<p<1$, using fresh faults unknown to the encoder, protected state and public coins. Shared reads see one outcome. Put $A=\ln(1/p)$.
* **B**. For every history, message, public coins, $Z$ and all other present noisy bits, each individual noisy bit has conditional probability of one in $[q,1-q]$, $0<q<1/2$, wherever defined. Put $A=-\ln(2\sqrt{q(1-q)})$. Independent flips of probability $q$ after writing qualify, including mixtures over encodings. So do target-dependent Gibbs laws with dimensionless single-flip energy differences bounded in absolute value by $\ln((1-q)/q)$, by taking conditional odds. This is an assumption on the readout law. No equilibration, energy conservation or access to a field storing the answer follows. Supplying a message-dependent field would cost preparation and isolation.

Relabelling ports with their targets, permuting cells or complementing known binary labels changes no bound. The parameter measures a functional dependence of the **specified implementation**. It is neither wire length nor observed mutual information.

## 2. Rate theorem

**PROVED within model.** For $k\to\infty$, $b=\lfloor\beta k\rfloor$, $0\le\beta<1$, integer $1\le T\le k^c$ for fixed $c$ and $0\le f=o(kT)$ put $U=kT/(f+1)$. Then in either class

$$
\liminf_{k\to\infty}\frac{L}{k\ln U}\ \ge\ \frac{1-\beta}{A}.
$$

Below the coefficient by a fixed amount the probability of meeting the target tends to **zero**. Independent repetition attains the coefficient with the corresponding independent channel, also for every fixed sequence of messages. This is a minimum over implementations. Class B also admits pure noise, so there is no universal achievability. The lower bound for uniform messages immediately applies to a guarantee for every message sequence with fresh independent faults. It need not hold for a predictable stream.

A stronger calculation in [BLIND.md, final section](BLIND.md#sharper-conclusion-by-grouping-overlapping-queries) gives the second term for fixed noninteractive encoding and independent faults, $f=0$. With $n=k-b$, $H=nT\to\infty$, the minimum per epoch is

$$
\frac{n}{A}\,[\ln H-\gamma\ln\ln H+O_p(1)] ,
\qquad \gamma=0\ (\text{erasures}),\quad \gamma=1/2\ (\text{flips}).
$$

Here the bounded term depends on the fixed channel. The independent proof uses $N$ for $H$ and $\beta$ for $\gamma$. Stacking epochs in that proof requires no feedback from faults to future encodings. The [independent referee](REFEREE.md#sequential-scope) extends the sharper optimum to between-epoch feedback under pathwise budgets, and covers erasures above one half by using the smaller atom in the overlap estimate. The [hostile check](ATTACK.md) independently treats its zero-error-budget case and breaks two weaker assumptions.

## 3. Proof and finite bound

**Try the hub first.** Let every decoder share one global parity or even a central decoder. Independent target bits do not make port failures independent. A global decoder may legitimately use little storage. Its output ports inherit all their noisy dependencies. To count these even for intricate overlaps, expose just the cells used most often.

In one epoch choose integers $r,D\ge1$. Let $J=\{i:|S_i|\le r\}$, $j=|J|$. Reveal the observed cells used by more than $D$ ports. Their number is at most $L/D$. Together with $Z$ this gives at most $2^b3^{L/D}$ transcripts, allowing erasure flags. No assumption that these data are independent of the message. Fix a transcript. Each short row now uses at most $r$ unexposed cells.

**One difficult target per row.** There is a choice of target value for each such decoder on which its error is at least $e_r$, uniformly even conditional on the cells outside that residual row. In E choose the bit opposite the all-erased output and take $e_r=p^r$. In B take

$$
e_r=\Pr[\mathrm{Bin}(r,q)>r/2]+\tfrac12\Pr[\mathrm{Bin}(r,q)=r/2].
$$

Indeed, pick any two allowed laws of the residual row under opposite targets, even with different fixed outside data. Exposed in order, their next-one probabilities $u,v$ after a common prefix are in $[q,1-q]$ by averaging. They can be simulated from a fresh copy of the target flipped with probability $q$. For received bit 0 or 1 respectively, emit a one with probabilities

$$
\frac{(1-q)u-qv}{1-2q},\qquad
\frac{(1-q)v-qu}{1-2q}.
$$

Both lie in the unit interval. Iteration uses at most $r$ copies. Majority with fair ties minimises the equal-prior error on these copies by the likelihood ratio. If each target admitted any conditional law with error below $e_r$, the resulting pair would beat that minimum. Thus one target is uniformly difficult, even if one value is unattainable with this transcript. The central binomial term gives $e_r\ge c_q e^{-Ar}/(r+1)$ with $c_q=\sqrt{q/(1-q)}/2$. This is the binary randomised response comparison, also derived in the [attack](ATTACK.md).

**How many difficult targets occur?** For an integer $1\le m\le j$, the chance that *some* transcript has fewer than $m$ difficult targets among the realised short-row bits is at most

$$
\delta=\min\left(1, 2^{b-j}3^{L/D}\sum_{v=0}^{m-1}{j\choose v}\right).
$$

This is a union of Hamming balls about fixed easy strings under a fresh uniform message. Conditioning on the actual transcript **before** using uniformity would be invalid. Off this exceptional set, for every transcript greedily choose at least $s=\lceil m/(1+rD)\rceil$ difficult rows with disjoint residual sets. One choice removes itself and at most $rD$ neighbours. Empty sets are harmless. Fix the message and transcript before selecting them. Exposing the chosen rows successively, every next error still has conditional probability at least $e_r$ by the outside-uniform property. For E this uses the independent erasure indicators, even if the written word was random.

For $F_t$ errors at this epoch and any $z>0$ this bounds the conditional expectation of $\exp(-zF_t)$ by
$\delta+(1-\delta)\exp[-s e_r(1-e^{-z})]$. Taking a common upper bound on $\delta$ over histories and common $s,r$, the tower property and Markov give the finite certificate

$$
\Pr(F\le f)\le e^{zf}\big[\delta+(1-\delta)e^{-s e_r(1-e^{-z})}\big]^T. \tag{1}
$$

For $f=0$ let $z\to\infty$. One may replace $j$ by a guaranteed smaller number by retaining just that many short rows. The result can be vacuous at small sizes.

**Limit.** Suppose along a subsequence $AL\le(1-\beta-\eta)k\ln U$ for fixed $\eta>0$. Take $r=\lfloor(1-\epsilon)\ln U/A\rfloor$, with $\epsilon>0$ small enough that $j\ge(\beta+\eta/2)k$ by counting long rows. Set $D=\lceil(\ln U)^2\rceil$. Then $L/D=o(k)$. Choose $m=\lfloor\alpha k\rfloor$ for a small positive $\alpha<1/2$ with binary entropy $h_2(\alpha)<\eta/4$. The Hamming ball is at most $2^{k h_2(\alpha)}$, so $\delta\le e^{-c_1k}$ for some $c_1>0$. Also
$s e_r\ge c_2 k U^{-1+\epsilon}/(\ln U)^4$.
Take $z=1$ and replace the exponent $s e_r(1-e^{-1})$ in (1) by the smaller $x=c_3 k U^{-1+\epsilon}/(\ln U)^4=o(k)$ for sufficiently small fixed $c_3>0$. The bracket is at most $e^{-x}(1+e^{-c_1 k+x})$. Its correction to the run log probability is $o(1)$ because $T$ is polynomial. But $Tx/(f+1)=c_3 U^\epsilon/(\ln U)^4\to\infty$. This proves the converse.

**Construction.** Protect $b$ raw bits. For each other bit reserve $\lceil\ln(10U)/A\rceil$ copies. Read any survivor or use majority. The failure probability of a bit is at most $1/(10U)$ by independence and the exponential Markov bound in [BLIND.md](BLIND.md). Thus $\mathbb E F\le(f+1)/10$ and $\Pr(F>f)\le0.1$. For fixed rational channel parameters choose the smallest integer by comparing rational powers (square the flip expression). The generator uses no infinite-precision advice. The asymptotic law assumes fixed known channels, with this computable construction for rational parameters or conservative computable bounds. For fixed positive tolerated fraction, constant repetition already suffices. This last contrast explains why a logarithmic tax on every kind of computation would be false.

## 4. What physical conclusion survives?

If a gate has fan-in at most $g>1$ and each port has depth at most $d$ from the noisy cut, then $L\le kg^d$. Consequently $d\ge\log_g\ln U+O(1)$, attained in order by balanced erasure selection or a binary carry-save tree reducing triples of equal-weight bits to two bits followed by final addition and comparison. Each reduction layer reduces the number of summand words by a factor approaching $2/3$, with parallel full adders and logarithmic final word length in the number of samples. Fan-in is supplied. There is no length scale.

If each noisy bit can affect at most $w$ ports, the noisy storage is at least $L/w$. Without that premise the theorem charges dependence only. Common computation may save gates. A single vector-valued processor assessed on the same independent outputs incurs precisely the same bound. Merely calling the ports independent people adds nothing.

What remains open is whether the sharper term survives correlated class B noise or a growing error allowance and whether the actual number of probes along adaptive paths has a different frontier at bounded total storage. Neither follows from (1).
