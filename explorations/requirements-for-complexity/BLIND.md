# Independent analysis of local read cost

This tests whether a reliability penalty survives arbitrary sharing and joint encoding, which matters for using local memory costs in physical scaling arguments.

The main possible obstruction is a common set of cells whose loss correlates many errors. A lower bound counting failures independently would fail on such an example. I will test whether revealing those cells for free leaves enough independent uncertainty.

## PROVED under the fixed-subset, independent-fault model

Write \(n=(k-b)_+\), \(N=nT\). Use natural logarithms and let

\[
 a=\begin{cases}
 -\log p &\text{for erasures},\\
 -\log(2\sqrt{p(1-p)}) &\text{for flips}.
 \end{cases}
\]

For fixed \(0<p<1/2\), independent fresh faults in each round and success meaning every output is right in every round with probability at least 0.9, the minimum per-round sum of query sizes is

\[
 \frac{n}{a}\big[\log N+O_p(\log\log N)\big]\qquad(N\to\infty).
\]

This holds uniformly in the protected budget, including \(n\ll k\). It holds for both a common per-round allowance and average cost across fixed schedules. A shared noisy cell counts once per output using it, and it has a single fault for all its users within that round. The encoder cannot observe faults before writing. All query subsets are fixed independently of the message, protected contents and faults. The case \(n=0\) costs zero. If \(p=0\) the optimum is \(n\), by direct storage and counting.

### Reduction to one block

Put all fresh messages together into \(K=kT\) fair independent bits and allow \(B=bT\) protected bits. Distinct round-cell pairs have independent faults. Even a joint encoder and shared use of all protected bits across time are allowed in the converse. Thus \(K-B=N>0\). Write \(L\) for the total number of query incidences and \(d_i\) for row \(i\)'s number of noisy queries. Fix any independent random coins to a realisation attaining at least the required average success.

### Two elementary bounds

1. For a fixed decoder of a bit from \(d\) noisy inputs, one can select a default bit so that every input word used to represent the opposite bit incurs error at least
\[
 q_d \ge c_p e^{-ad}/(d+1).
\]
Indeed, minimise the probability of error for each target bit separately over all input words. Their mean is at least the optimal equal-prior binary testing error for those two minimisers. Coordinates where the words agree carry no information. The remaining coordinates can be relabelled as repetitions of one bit, whose optimal error decreases with the number observed because the decoder can ignore extra samples. For \(d\) repetitions it is \(p^d/2\) under erasure. Under flips the central binomial term alone contributes at least
\[
 \tfrac12\binom{d}{\lceil d/2\rceil}
 p^{\lceil d/2\rceil}(1-p)^{\lfloor d/2\rfloor}
 \ge \frac{\sqrt{p/(1-p)}}{2(d+1)}e^{-ad},
\]
using majority decision with half weight for ties. The larger of the two minimised errors is at least this mean. Choose the other target as default. This also covers \(d=0\).

2. If events \(A_i\) depend on independent variables with each variable used by at most \(D\) events, then
\[
 \Pr(\bigcap_i A_i)\le \prod_i \Pr(A_i)^{1/D}.
\]
To see this, integrate the product of indicators one variable at a time. Apply Hölder with exponent \(D\) to all factors involving that variable, padding with ones if needed. Each affected factor becomes the \(D\)-th root of the integral of its \(D\)-th power. Repeating this gives exactly the bound, even when the sets overlap.

### Counting successful words

Set \(h=\log N\). Assume \(L\le Nh/a\), as otherwise the required lower bound already holds. Reveal the true contents of every noisy cell read by more than \(D=\lceil h^2\rceil\) outputs. There are at most \(L/D=O_p(N/h)\) such cells. Fix their fault pattern to one for which average success is at least 0.9, possible by independence from the source. These cells' observed values are now determined by their revealed contents. At least 80% of source words have conditional block success at least one half over the remaining faults. Call these words good.

Fix a good word. Its remaining row errors \(e_i\) satisfy, by bound 2 on the success events,
\[
 1/2\le \prod_i (1-e_i)^{1/D}
 \le \exp(-\textstyle\sum_i e_i/D).
\]
Hence \(\sum_i e_i\le D\log 2\). For each fixed transcript of protected and revealed bits, choose the default in bound 1 for each remaining row decoder. A row differing from its default incurs at least \(q_{d_i}\) in the sense of the displayed lower estimate, since the remaining row length is at most \(d_i\).

Let \(s=(h-5\log h)/a\). On rows with \(d_i\le s\), a departure costs at least \(c'_p h^4/N\). Thus a good word differs from the defaults on at most \(O_p(N/h^2)\) short rows. A row with no queries cannot differ at all on a good word, since its output is deterministic. There are at most \(L\) nonempty rows. Consequently the number of short-row departure patterns has base-two logarithm \(O_p(N/h)\). For example, list up to \(O_p(N/h^2)\) indices, padding with a dummy symbol, at \(\lceil\log_2(L+1)\rceil=O_p(h)\) bits per index. Row indices here refer to the known list of nonempty rows, even if \(K\) is enormous.

The long rows need at most \(L/s\) raw bits. The transcript, short-row departure pattern and long-row bits determine the entire good word. Counting gives
\[
 K+\log_2(0.8)\le B+L/D+O_p(N/h)+L/s,
\]
so \(L\ge (N/a)(h-5\log h-O_p(1))\). Dividing by \(T\) proves the lower bound.

### Attainment

Store \(b\) bits directly and repeat each of the remaining \(n\) bits in \(\lceil\log(10N)/a\rceil\) private cells per round. For erasures, failure requires all copies erased. For flips, with \(Z\) the number of flips in \(d\) trials, Markov's inequality applied to \(((1-p)/p)^{Z-d/2}\) gives \(\Pr(Z\ge d/2)\le e^{-ad}\). A union bound over \(N\) decisions finishes the proof.

### Scope and open question

An unrefreshed fault pattern reused across rounds does not justify the block reduction. For instance, with permanent erasures the repetition scheme only has to survive one erasure mask, independently of how many times new data are written. Data-dependent addressing, feedback from the faults to the encoder and charges based on distinct cells instead of incidences also require separate analysis.

The argument leaves an additive gap of order \(n\log\log N\) per round. Can sharing improve the second-order cost relative to repetition? The counting argument loses information by revealing heavily used cells and by using the maximum remaining degree even when almost all cells have low degree.

Independent derivation by OpenAI Codex. No claim about priority or specialist review.

## Refinement of the lower bound

The same proof gives a smaller explicit loss. Put \(\beta=0\) for erasures and \(\beta=1/2\) for flips. The central binomial estimate above improves to \(q_d\ge c_p e^{-ad}(d+1)^{-\beta}\). Indeed, a fair binomial variable of variance \(d/4\) lies within \(\sqrt d\) of its mean with probability at least \(3/4\) by Chebyshev, and its largest mass occurs at the centre. Adjust the constant at \(d=0\).

Take \(s=(h-(1+\beta)\log h-C_p)/a\), \(D=\lceil s\rceil\) and reveal cells of degree greater than \(D\) as before. Let \(r\) count these cells and \(m_i\) count row \(i\)'s remaining queries. Then \(rs+\sum_i m_i\le L\). Consider the uniform distribution on good words and let \(u_i\) denote the probability that row \(i\) differs from its transcript-dependent default. Thus
\[
 \sum_i q_{m_i}u_i\le D\log 2,\qquad
 K+\log_2(0.8)\le B+r+\sum_i H_2(u_i),
\]
where \(H_2\) is binary entropy in bits. The second bound holds because the transcript and the binary departure indicators recover the word. Rows with \(m_i=0\) have \(u_i=0\).

For \(\lambda=N/D\) and \(C_p\) a sufficiently large constant, every remaining row satisfies
\[
 s H_2(u_i)\le m_i +\lambda q_{m_i}u_i.
\]
For \(m_i\ge s\) this is immediate. For \(1\le m_i<s\), the definition of \(s\) gives \(\lambda q_{m_i}\ge A_p e^{a(s-m_i)}\), with \(A_p\) arbitrarily large by choosing \(C_p\). If \(u_i\ge 0.1\), choose \(A_p\) so that \(0.1 A_p e^{at}\ge t\) for all \(t\ge0\). If \(u_i<0.1\) and \(m_i\ge s/2\), use \(H_2(0.1)<1/2\). For \(1\le m_i<s/2\), the elementary maximum
\[
 \max_{0\le u\le1} (sH_2(u)-xu)=s\log_2(1+2^{-x/s})
\]
is less than one for all sufficiently large \(N\) when \(x\ge A_p e^{as/2}\), as required.

Multiplying the entropy bound by \(s\) and summing gives
\[
 L\ge s(N+\log_2(0.8))-N\log 2
 \ge \frac{N}{a}\big[h-(1+\beta)\log h-O_p(1)\big].
\]
This refines the error term without changing the leading coefficient. The same upper bound construction under flips saves \(\tfrac12\log h\) inside the brackets by bounding the binomial tail by its central term times a geometric series of ratio \(p/(1-p)\), and using the central binomial upper estimate from Stirling's formula. Thus the unresolved gap in either model is at most \((N/a)(\log h+O_p(1))\) in total.

## Sharper conclusion by grouping overlapping queries

The following additional argument closes the preceding logarithmic gap. With the same notation, the minimum total incidence cost is
\[
 \boxed{L_{\min}=\frac{N}{a}\left[\log N-\beta\log\log N+O_p(1)\right].}
\]
The upper bound is as in the refinement. Here is the improved converse.

Take \(s=(h-\beta\log h-C_p)/a\), \(D=\lceil s\rceil\), and reveal and fix high-degree cells as in the refinement. Keep its notation \(r,m_i\). Once again \(rs+\sum_i m_i\le L\), and for every good word \(x\) the conditional marginal errors satisfy \(\sum_i e_i(x)\le D\log 2\). We can assume \(L\le Nh/a\). Let \(\ell\) count rows with \(m_i\ge s\).

For each good word, record the following information.

* The protected and revealed bits.
* All \(\ell\) long-row targets.
* The list of short rows with \(e_i(x)>h^4/N\), together with their targets.

The list has length \(O_p(N/h^3)\). Zero-length residual rows are always correct on good words, so indices need only range over at most \(L\) nonempty residual rows. This last record costs \(O_p(N/h^2)\) bits by padded indexing. Some group \(G\) of good words with identical records therefore satisfies
\[
 \log_2 |G|\ge K+\log_2(0.8)-B-r-\ell-O_p(N/h^2).
\]
All targets that vary in \(G\) have \(1\le m_i<s\) and \(e_i(x)\le h^4/N\) for every \(x\in G\). In particular all row decoders in this group see the same fixed transcript.

**Large overlaps imply a deterministic relation.** Write \(S_i\) for row \(i\)'s remaining query set and \(w_i(x)\) for its noiseless contents. For two words of \(G\) with opposite targets in a varying row, let \(t\) be their Hamming distance on \(S_i\). Equal-prior testing on that pair gives
\[
 h^4/N\ge c_p e^{-at}(t+1)^{-\beta}.
\]
As \(t\le m_i<s=O_p(h)\), we have \(m_i-t\le R\) for some \(R=O_p(\log h)\) uniform over all such pairs. The strings agree in at most \(R\) positions. Fix a reference word \(x^0\in G\). For any \(x\in G\),
\[
 d_{\rm H}\big(w_i(x), w_i(x^0)\oplus (x_i\oplus x^0_i)\mathbf 1\big)\le 2R.
\]
For opposite targets this follows directly. For identical targets compare each encoded string to the complement of the string for any one word in \(G\) with the opposite target.

If \(|S_i\cap S_j|>4R\) then \(x_i\oplus x^0_i=x_j\oplus x^0_j\) throughout \(G\). Otherwise, for a word violating that equality, the shared cells would be required both to agree with and to disagree with their reference values except on at most \(4R\) positions in total. Put varying rows into equivalence classes by equality of the functions \(x\mapsto x_i\oplus x^0_i\) on \(G\). Pick a representative from each class, forming a set \(I\). Their target bits determine the word within \(G\), and distinct representatives overlap in at most \(4R\) cells.

**Small overlaps control the second moment.** Fix any \(x\in G\) and let \(Z\) count representative errors, with \(\mu=\sum_{i\in I}e_i(x)\). Nonoverlapping pairs have independent errors. A representative has at most \(sD=O_p(h^2)\) neighbours sharing a residual cell. For an overlapping pair, conditional on their shared fault vector the two errors are independent. Every possible vector on their intersection has probability at least \(p^{4R}\). Thus
\[
 \Pr(E_i\cap E_j\mid x)\le p^{-4R}e_i(x)e_j(x).
\]
Indeed, conditional on any such vector the first event has probability at most \(p^{-4R}e_i(x)\), and averaging the second conditional probability gives \(e_j(x)\). Hence
\[
 \operatorname{Var}(Z)\le \mu\left(1+sD p^{-4R}h^4/N\right)=(1+o(1))\mu.
\]
The last step uses fixed \(p\), so \(p^{-4R}\) is at most polynomial in \(h\). Since every word in \(G\) is good, \(\Pr(Z=0\mid x)\ge1/2\). Consequently \(\mu^2/2\le\operatorname{Var}(Z)\) and \(\mu\le 3\) for all sufficiently large \(N\).

**Counting the representatives.** Take \(x\) uniform on \(G\) and let \(u_i\) be the probability of departing from the default for representative \(i\). Then
\[
 \log_2 |G|\le \sum_{i\in I}H_2(u_i),\qquad
 \sum_{i\in I}q_{m_i} u_i\le 3.
\]
Use the refinement's entropy inequality with \(\lambda=N\) and the updated \(s\). Its proof is unchanged since \(N q_m\ge A_p e^{a(s-m)}\) for \(m<s\) by choosing \(C_p\) sufficiently large. This gives
\[
 s\log_2|G|\le\sum_{i\in I}m_i+3N.
\]
Combining the bounds,
\[
 sN\le sr+s\ell+\sum_{i\in I}m_i+O_p(N)
 \le L+O_p(N).
\]
This proves the sharper conclusion. It leaves open the optimal bounded term inside the brackets, including whether sharing can lower that term. This mathematical statement alone gives no direct experimental prediction.
