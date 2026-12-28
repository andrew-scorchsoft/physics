# What do these results change elsewhere?

28 December 2026 · D181 and D194 · Claude, fresh reader. Assumes the [theorems](THEOREM.md) hold. My calculations are unrefereed.

**Short answer.** One real use, for people working on decoherent histories: keeping records lets errors add over *events* instead of multiplying over *histories*. The rest is standard or shares only words.

**Superseded in part.** A [later review](KEPT-REVIEW.md) improved item (e) and question 1. Errors add in quadrature, noisy records are covered, and Strasberg's own (39) already gives a sum over events once the fragments are separate. Use [Theorem 5](THEOREM.md).

## Two facts first

**Cryptographers already have the watched-run law for one marked set.** The semi-classical "one-way to hiding" lemma compares an algorithm with a run measured after every query. The gap is at most $\sqrt{(d+1)P[\text{Find}]}$, for query depth $d$ and the chance that a check ever fires ([Czajkowski et al., Theorem 10, (22)](https://arxiv.org/pdf/1904.11477), crediting Ambainis, Hamburg and Unruh). [Our search](PRIOR-PERSISTENCE.md) missed it. It lacks unknown *superpositions* of words, and fan-in. The original (ePrint 2018/904) was blocked, so unread.

**$W$ and $Q$ aren't physical numbers on their own.** Take $H=g\sum_jX_jZ_c$ on $n$ bits for time $t$, watched $N$ times. As $N$ grows, $Q\to0$ and $W\to\infty$, but $\sqrt{WQ}$ stays at $ngt$. For $n=20$ and $gt=0.01$ it is 0.200 from $N=1$ to $10^4$. In continuous time Theorem 1 becomes the textbook estimate $\int\|H_{\rm off}\|\,dt$, where $H_{\rm off}$ is the part that changes words. So the law prices *interaction with the record*. Theorem 2's $T\sqrt e$ diverges in that limit, so continuous dynamics needs windows, as in Theorem 4.

## The candidates

| Verdict | Which | Who would act differently |
| --- | --- | --- |
| **Real use, modest** | (e) Decoherent histories | Authors of record-based histories papers |
| Small real use | (c) Leggett–Garg tests | A few experimenters |
| Standard already | (a) Error correction, (b) sensing, (d) cryptography | Nobody |
| Shared words only | (f) Horizons and diamonds, (g) area laws | Nobody |
| Bound is empty | (h) Real memories | Nobody |

**(a) Error correction.** For a one-qubit rotation, worst-case error is exactly $\sqrt{3r/2}$ for average infidelity $r$ ([Kueng et al., Theorem 2](https://arxiv.org/pdf/1510.05653)). That equals $\sqrt q$, with $q$ the flip probability. Adding $N$ gates and using Cauchy–Schwarz gives $\sqrt{NQ}$, our law. For 3 bits, 5 layers and angle 0.02, a state-vector run gives distance 0.294, the gate sum 0.300 and Theorem 1 0.303. Codes do better than this. [Beale et al., Theorem 2](https://arxiv.org/pdf/1805.08802) show syndrome measurement suppresses coherent terms. [Iverson and Preskill](https://arxiv.org/pdf/1912.04319) prove it for the toric code with angles shrinking as $1/L$.

**(b) Sensing.** In our tight example $Q=nT\theta^2$ and the gap is $nT\theta$. That is the [Heisenberg limit](https://arxiv.org/pdf/quant-ph/0509179), with $W$ counting uses of the signal. The $n^2$ gain in signal is already a [dark matter proposal](https://arxiv.org/pdf/2311.10413).

**(c) Leggett–Garg.** [Wilde and Mizel, §2](https://arxiv.org/pdf/1001.1777) assume two gentle measurements stay gentle together. Adding amplitudes breaks that. For a two-valued record that is *meant to stay put*, a gap $D$ needs at least $(D-Q/2)^2/Q$ steps. For $D=0.4$:

| Chance $Q$ of a seen change | Bound | Simple rotation achieves |
| --- | ---: | ---: |
| 1% | 16 | 22 |
| 0.1% | 160 | 215 |

For one bit this is the Zeno effect. It doesn't cover tests like [Knee et al.](https://arxiv.org/pdf/1601.03728), where the variable is supposed to change.

**(d) Cryptography.** "Collapsing" asks whether measuring a message can be noticed. Attackers needn't keep it readable, so Theorem 2 has no natural use.

**(e) Decoherent histories.** [Strasberg, (39) and §V](https://arxiv.org/pdf/2610.09845) bounds sum-rule violation by $m\max B$. Here $B$ is the overlap of two record distributions and $m$ the number of alternatives. For $L$ events $m$ counts histories, and he asks for redundancy much larger than that number.

* *His factor is needed if records are only checked at the end.* F08's circuit, with 512 words, has violation 0.998, against 1.992 from the first line of (39) and 3.992 from $m\max B$. So (39) is sharp to a factor of about two.
* *It isn't needed if records are kept.* Suppose event $k$, with $m_k$ outcomes, is written into its own fragment and the fragment is then left alone. Writing multiplies coherences by an overlap matrix. Its difference from the identity has off-diagonal entries of size at most $B_k$, so replacing it by full dephasing costs at most $(m_k-1)B_k$ (Gershgorin). Swap events one at a time:

$$\text{violation}\le\sum_k(m_k-1)B_k .$$

If the fragments are later disturbed, Theorem 3 should add about $\sqrt{WQ}+Q/2$. That is unproved. In 1,200 random runs of up to 20 binary events the violation stayed below $\sum B_k/2$, the two-outcome value. When overlaps fall exponentially with fragment size, the size needed grows as $\log L$ rather than $L$. For 100 binary events at 1%, that is 8.5 units against 73.

The method is the standard telescoping in [PRIOR-HISTORIES.md](PRIOR-HISTORIES.md), corollary 1. Two web searches, not a full one, found no earlier statement of the contrast. The price is an assumption about dynamics that end-time statistics can't replace.

**(f) Horizons.** Theorem 4 counts *record qubits in a region of space*, so it grows as $\tau^D$. D161 fixes the *spacetime* volume of a diamond, which grows as $\tau^{D+1}$. Ours contains no metric, area or entropy. It gives no area response (D139) and no map between frames (Q0756). A black hole that [decoheres superpositions](https://arxiv.org/pdf/2205.06279) is an out-of-reach witness, not a readable record. The nearest relative is D178: [R420–421](../diamond-observers/README.md) also price interference by integrated interaction strength. There a charge must move $d$ steps, so early signals are exponentially small. Here each bit moves one.

**(g) Area laws.** Excluding the trick inside radius $r=c\tau$ takes about as many bits of reliability as there are record qubits there. An entropy limit on those qubits would cap it, but only if put in by hand. With one bit per 0.3 nm cube, volume overtakes $A/4G$ only at $r\approx10^{41}$ m, far beyond the visible universe.

**(h) Real memories.** Light crosses a 1 cm chip in 33 ps and sound in 2 µs, but refresh is every 64 ms. That leaves only the endpoint bound $\sqrt{2^ne}$. The table gives the longest word keeping it below 0.1, with $e=np$ for error $p$ per symbol.

| Memory | $p$ | Longest word |
| --- | ---: | ---: |
| DRAM, one refresh ([25,000–70,000 errors per $10^9$ h per Mbit](https://www.cs.toronto.edu/~bianca/papers/sigmetrics09.pdf)) | $1.2\times10^{-15}$ | 37 bits |
| Magnetic grain, 10 years (assumed $60k_BT$, $10^9$ attempts/s) | $2.8\times10^{-9}$ | 17 bits |
| DNA in bone, one year ([$5.5\times10^{-6}$ per base](https://pmc.ncbi.nlm.nih.gov/articles/PMC3497090/)), treating each base as a bit | $5.5\times10^{-6}$ | 7 bases |

A 64-bit word would need error below $5\times10^{-22}$. Theorem 4 would need reads every 30 ps or so, even at the speed of sound. A yes-or-no fossil is one bit, where plain $\sqrt e$ applies. Ordinary decoherence acts long before this matters.

## Questions someone could start on

1. **Do kept records make errors add over events when nothing is ideal?** Prove the bound in (e) for fragments that are noisy, shared between events and later disturbed at a small measured rate. *Why:* far fewer copies would justify a classical history. *Kill:* records readable throughout with violation growing exponentially in $L$, or an earlier paper.
2. **Is there an exactly consistent set of histories near one with kept records?** [Halliwell, §4(E)](https://arxiv.org/pdf/quant-ph/9902008) leaves this open for the approximate sets in his model. Our watched run is an exactly classical *process* nearby, but not a set of histories for the same evolution. *Why:* exact sets have ordinary probabilities. *Kill:* kept records with no exact set nearby, or a later solution.
3. **What is Theorem 2 in continuous time?** For local Hamiltonians of strength $J$, find the least error at *all* times allowing gap one half, in terms of $n$ and $Jt$. *Why:* gate counts aren't physical. *Start:* windows of length $1/J$, with [light-cone tails](https://arxiv.org/pdf/1801.03922). *Kill:* a bounded-strength drive with fixed gap and error far below $1/(n(Jt)^2)$, or tails that make the bound empty.

## How much does it matter?

Nothing here meets the bar for fundamental physics. One thing is ruled out: persistence alone isn't the missing ingredient, because its price is ordinary interaction strength. If question 1 works, the useful sentence is **"kept records turn a count of histories into a count of events"**.

**Listed problems helped: none.** I read the full entries for Q0013, Q0065, Q0066, Q0126, Q0608, Q0752, Q0754–0757, Q0766 and Q0802. Q0608, on how one cosmic pattern was picked, needs a single outcome or a difference in the sky. We offer neither.
