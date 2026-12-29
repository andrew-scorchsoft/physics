# When is the causal order that record keepers infer stable?

29 December 2026 · Claude for Andrew Ward · extends Theorem 3 of [TRADEOFF-BLIND](TRADEOFF-BLIND.md) and section 1 of [ORDER](ORDER.md) · checks in [`stability.py`](stability.py), about 15 seconds. No literature search was done, so nothing is claimed as new. No second reader has checked the proofs.

**Verdict.** For comparable amplitudes there is a linear bound with no dimension in it: $G\le D_{\rm rec}+C\delta$, with $C=4$ for a flat packet. For arbitrary amplitudes that is **FALSE**, even with the worst-slot error. The right function is $\sqrt{\delta\log M}$, up to constants. Separable tests that attain it exist, so with very uneven amplitudes on a large record the inference has no dimension-free stability at all.

PROVED means the argument is written here. NUMERICAL means a search or a solver only.

**How this fits [THEOREM.md](THEOREM.md).** That theorem, written in parallel, gives $G\le D_{\rm rec}+4\delta(1-\delta)$ for **every** amplitude pattern, by shifting each row by its own secret amount on every run. There is no conflict. The counterexamples here have fixed labels, known to the coalition, and a blind transcript instead of shifts. They work by letting light slots drift to known heavy ones. A secret shift hides which label is heavy and removes that option. So the shifts do more than replace blindness: for uneven packets they turn $\sqrt{\delta\log M}$ into $4\delta$. For a flat packet the two conditions give the same bound at small error.

Throughout, a branch $m$ includes every message **and all shared randomness**, as [REVIEW](REVIEW.md) requires.

> **Corrections, 29 December 2026.** [A separate referee](round2/REVIEW3.md) redid Theorems A and C and the star example, and read Theorem B. They stand with these changes:
> * Take $\kappa$ only over slots with non-zero weight. With a reference, a flat packet gives $4(\delta_0+\delta_1)$, not $4\delta$. The same change applies to section 4.
> * In the star example Bob must first undo the reported phases on his own row. As worded below, his measurement is not complete.
> * In Theorem C the key must include every classical variable that correlates the shares.
> * $\delta$ here is the mean of the two holders' errors. MESSAGES uses the worse one.

## Setting

Code vectors $|i\rangle_S|i\rangle_1\cdots|i\rangle_n$, $i=1..M$. Setting $x$ leaves $\rho_x$, with address law $p^x_i$. A reference or uncorrelated extra data may be present, held by S. Purify: $\psi_x=\sum_i\sqrt{p^x_i}\,|i_L\rangle|r^x_i\rangle$. $D_{\rm rec}$ is the trace distance of the address-dephased states and $D_{\rm full}$ that of the full ones. Without a reference, $D_{\rm rec}$ is what any one keeper sees alone.

Two keepers A and B keep their own records. Everything else merges with S. Branch $m$ of a separable instrument sends $|i_L\rangle|r_i\rangle$ to a product vector $V^m_i$ with $\|V^m_i\|^2=q_m(i)=p(m|i)$. $e_m(i)$ is the mean probability that an audit of A or B then misreads $i$. The error is

$$\delta_x=\sum_{i}p^x_i\sum_m q_m(i)e_m(i),$$

the error on named slots drawn from the **actual** law. $\delta_{\rm wc}$ is the worst slot and $\delta_{\rm unif}$ the uniform slot average.

**The right blindness condition.** For every transcript $m$ there is a set $B_m$ of addresses with $p(m|i)=0$ outside $B_m$, and $p(m|i)/p(m|k)\le R^2$ for $i,k\in B_m$ (blind inside a block that may be read openly). Exact blindness, $p(m|i)$ independent of $i$, is too strong when the diagonals differ: then the transcript cannot see the address law, and the $D_{\rm rec}$ term is absent. The block version allows it. Publicly reading the block $\{i:p^0_i>p^1_i\}$ reaches $D_{\rm rec}$ (no reference) with $R=1$ and no error. Without a bound on $R$ the result fails (Theorem 5 of TRADEOFF-BLIND, where $R$ is at least of order $M$).

## 1. Message-only comparison, two original records

**Theorem A (PROVED). Comparable amplitudes.** Let $\kappa$ be the largest value of $\sqrt{p^x_iq_m(i)/p^x_kq_m(k)}$ for $i,k\in B_m$. Then
$$\boxed{G\le D_{\rm rec}+2(1+\kappa)(\delta_0+\delta_1)}$$
and, when the two address laws agree and there is no reference, $G\le2(1+\kappa)\,\delta$. A flat packet with a blind transcript has $\kappa=1$ and $C=4$, for any flat-diagonal pair: mixed, any rank, any phases. In terms of the worst slot, $G\le D_{\rm rec}+2(1+\kappa)(1+D_{\rm rec})\delta_{\rm wc}$ without a reference.

*Proof.* Let $X_m$ be the probability of $m$ on $\psi$ and $r_m=\sum_ip_iq_m(i)$ its value on the dephased state. Test the output against $T=\sum_k\sqrt{p_k}\,c_k|kk\rangle\otimes(\text{matching states})$, $c_k^2=q_m(k)(1-e_{Ak})(1-e_{Bk})$. Use $\|V\|^2\ge2{\rm Re}\langle T,V\rangle-\|T\|^2$. The unwanted overlaps need **both** latches to misread $i$ as the same $k$. Cauchy-Schwarz over $k$ gives $\sum_{k\ne i}|\alpha_{ki}\beta_{ki}|\le\sqrt{e_{Ai}e_{Bi}}\le e_i$. The weights $\sqrt{p_kq_k\,p_iq_i}\le\kappa\,p_iq_i$ give
$$X_m\ge r_m-2(1+\kappa)\sum_ip_iq_m(i)e_m(i).$$
Both $X$ and $r$ sum to 1, so total excess equals total deficit. For the best guess set $Q$, $G\le D_{\rm rec}+{\rm def}_0(Q^c)+{\rm def}_1(Q)$. With equal laws the two deficits use disjoint branches, so they add to one $\delta$. ∎

*The constant.* It is attained at $\kappa=1$ (swap protocol, small $\delta$) and asymptotically as $\kappa\to\infty$ (star packet below, separable, ratio $2\kappa$ as the drift goes to zero). For two slots the exact small-error ratio is $2(\kappa+1/\kappa)$. The best constant at intermediate $\kappa$ and $M>2$ is OPEN.

**Theorem B (PROVED). Arbitrary amplitudes.** Sort the addresses into $L_x$ classes, with weights $p^x_i$ in one class differing by at most a factor 2. Then
$$\boxed{G\le D_{\rm rec}+\sum_x\Big[S_x+2\sqrt{(L_x-1)S_x}\Big],\qquad S_x=2(1+\sqrt2R)\,\delta_x}$$
Dropping addresses of total weight at most $\delta_x$ costs at most $\sqrt{\delta_x}+\delta_x$ per setting and leaves $L_x\le2+\log_2(M/\delta_x)$. Hence $G\le D_{\rm rec}+O\big(R^{1/2}\sqrt{\delta\log(M/\delta)}\big)$, up to the linear term.

*Proof.* Let $R_k$ project both latches on reading $k$, $g^m_k=R_kV^m_k$, and $w^{m,l}_k=\sum_{i\in l,\,i\ne k}\sqrt{p_i}R_kV^m_i$ for class $l$. Give each class an independent sign and average $1=\sum_m\|\cdot\|^2\ge\sum_{mk}\|\cdot\|^2$ over the signs. Cross terms between classes vanish:
$$1\ge(1-2\delta)+\sum_{m,k,l}\|w^{m,l}_k\|^2-2\sqrt2R\,\delta,$$
so the squared drifts sum to at most $S$. Now remove the signs. The deficit of $X_m$ has diagonal errors ($2\delta$ in all); cross terms with $k$ in the same or a lighter class (at most $2\sqrt2R\delta$); and drift into heavier classes. The last is at most $2(\sum p_k\|g_k\|^2)^{1/2}\big((L-1)S\big)^{1/2}$ by Cauchy-Schwarz. ∎

**The linear bound fails (PROVED, LOCC).** Star packet: slot 0 has weight $\frac12$, the other $N$ slots share the rest, and the influence is a sign on slot 0. S measures in the Fourier basis. Alice uses $v_0=|0\rangle$, $v_i=\sqrt{1-e}\,|i\rangle+s_i\sqrt e\,|0\rangle$ with her random signs as outcomes, and reports them. Bob, who now knows every phase, does the same coherently with strength $e'=1/(N-1)$ and outcome $\pm$, with probability $\frac12$. His other outcome is $\sqrt{1+t}\,(1-J/N)$ plus a small multiple of $J/N$, with $t=e'$. It restores completeness at cost $1/N$. Every transcript is exactly address-blind, and
$$G=\tfrac12\sqrt{\tfrac{N}{N-1}\,e},\qquad\delta_{\rm wc}\le\tfrac e2+\tfrac1{2(N-1)}.$$
At $e=4/N$, $G/\delta_{\rm wc}\approx0.4\sqrt N$ (4.0 at $N=100$, 8.0 at $N=400$). As $N\to\infty$, $G\to\sqrt{\delta_{\rm wc}/2}$. So for messages alone no linear dimension-free constant exists.

**The logarithm is real (PROVED, separable).** Take slot 0 with weight $\frac12$ and $L$ shells of equal total weight $1/2L$, with $N_l=N_14^{l-1}$ slots. There is a complete separable instrument, exactly address-blind, with
$$G=\sqrt{\xi/32},\qquad\delta_{\rm wc}=O(\xi/L)\qquad(0<\xi\le1,\ N_1=64L/\xi).$$

| Shells | $\log_2M$ | $G$ | $\delta_{\rm wc}$ | $G/\sqrt{\delta_{\rm wc}\log_2M}$ |
|---:|---:|---:|---:|---:|
| 8 | 23 | 0.177 | 0.0269 | 0.222 |
| 64 | 138 | 0.177 | 0.0044 | 0.226 |
| 512 | 1037 | 0.177 | 0.00058 | 0.229 |
| 8192 | 16401 | 0.177 | 0.000036 | 0.229 |

So $G\le D_{\rm rec}+f(\delta)$ with $f(\delta)\to0$ independent of $M$ is **FALSE** for separable tests. Theorem B has the right form up to constants for $M^{-c}\lesssim\delta\lesssim1/\log M$ with a small fixed $c$. Whether LOCC can attain the logarithm is OPEN.

*Construction.* A family of product branches with unit local vectors is a complete instrument as soon as its code-space matrices average to the identity. Random local phases with product 1 remove everything off the code space except diagonal terms, and those are already 1. Use three kinds of branch.
1. Probability ½: each slot of shell $l$ drifts to 0 on both latches with $e_l=x/\sqrt{N_l}$, S's sign on slot 0 random, $x^2=\xi/8L$. The gap is $\frac12x\sqrt L$. It leaves the same positive term $x^2/\sqrt{N_iN_j}$ between all light slots.
2. Probability ¼: random shells are targets with sign $-$, the rest are sources with sign $+$. A source slot drifts to a random slot of a heavier target shell $k$ with coherence $y_k$, where $y_k=4t+\frac12\sum_{j<k}y_j^2$, $t=\xi/4L$. This cancels the positive term exactly between shells. A coherence $y$ costs an error of only $y\sqrt{N_k/N_l}$, so the costs form a geometric series, $O(t)$ per slot.
3. Probability ¼: swaps inside each shell cancel what is left there, at error $O(t)$. ∎

**Which average?**

| Error used | Verdict |
|---|---|
| Uniform named slots, flat packets | True, $C=4$. |
| Uniform named slots, general | FALSE by a factor $M/2$. Put the packet on two slots: $G=4x(1-x)$ at $\delta_{\rm unif}=2x/M$. |
| Actual law, constant independent of $\kappa$ | FALSE already at $M=2$: ratio $2(\kappa+1/\kappa)$. |
| Worst slot, $M=2$ | True, $G\le4\delta_{\rm wc}(1-\delta_{\rm wc})$ (Theorem 4 of TRADEOFF-BLIND). |
| Worst slot, $M\ge3$, absolute linear constant | FALSE, by the star: ratio of order $\sqrt M$. |
| Actual law, with $\kappa$ or with $\sqrt{L\delta}$ | True: Theorems A and B. |

**Imperfect rows (PROVED).** The proofs use only the normalised outputs $v_i$ and the audit, not that the rows started orthogonal. If S (or any one party) holds a perfect address, both theorems hold as stated with $\delta$ the **total** audit error, including the misreading caused by the overlap $v$. An untouched pair already has $\delta_v>0$, and its leak $v^2$ is covered.

**NUMERICAL attack.** 6,000 random branches and direct minimisation never broke the inequality in Theorem A. Optimised *complete* instruments (column generation over product branches, real vectors) gave best ratios $G/\delta$ of about 3.8, 4.3, 4.47 and 5.76 (flat $M=4$, star $N=3$, star $N=5$, weights 0.7/0.2/0.1) against bounds 4, 5.46, 6.47 and 7.29. The search tests ratios on a grid, so it is not a claim of optimality.

## 2. A joint quantum operation

**What suffices (PROVED).** Let $\Pi$ project on the positive part of $\rho_0-\rho_1$ inside the code space and $\pi_k=\langle k|\Pi|k\rangle$. The test $\{\Pi,1-\Pi\}$ has gap $D_{\rm full}$ and address error exactly $2\pi_k(1-\pi_k)$ on slot $k$. With $r=\min({\rm rank}\,\Pi,M-{\rm rank}\,\Pi)$,
$$\delta_{\rm unif}\le\tfrac{2r}M\Big(1-\tfrac rM\Big).$$
The worst slot is cheap when $\max_k\min(\pi_k,1-\pi_k)\to0$. That is sufficient, not necessary: for the star, $|0\rangle(\langle0|\pm\langle f|)/\sqrt2$ and $1-|0\rangle\langle0|-|f\rangle\langle f|$, with $f$ the flat vector on the other slots, give $G=1$ at worst-slot error $2/N-1/N^2$, although $\pi_0=\frac12$.

**What is necessary (PROVED, any instrument, one keeper).** With $A_x=\sum_i\sqrt{p^x_ie_i}$,
$$G\le D_{\rm rec}+\sum_x\big[A_x+\tfrac12A_x^2+\tfrac12\delta_x\big],\qquad A_x\le\sqrt{M\delta_{\rm unif}},\quad A_x\le\sqrt{K_x\delta_{\rm wc}},\ K_x=\Big(\sum_i\sqrt{p^x_i}\Big)^2.$$
*Proof.* Split the output by reading: right part $\mathcal G\psi$, wrong part $\mathcal W\psi$, $\|\mathcal W\psi\|\le A$. Then $X-r=2{\rm Re}\langle\mathcal G\psi,\mathcal W\psi\rangle_m+\|\mathcal W\psi\|_m^2-\sum_ip_i\|\mathcal W_i\|_m^2$. ∎

So a gap above $D_{\rm rec}$ always costs at least order $(G-D_{\rm rec})^2/M$, and vanishing worst-slot error needs $K_x\to\infty$ for at least one setting. That is not enough by itself to reach $D_{\rm full}$: any part of the influence carried between a few heavy slots keeps a fixed price.

**The rank matters (PROVED).** Mix $r$ flat sign tests on separate blocks of size $M/r$. By Theorem 1 in each block, and concavity, $\delta_{\rm unif}\ge\delta_{\rm co}(G;M/r)$, about $1.17\,r/M$ at $G=1$. So $r\ll M$ is needed in that family and $2r/M$ has the right order. In general $r\ll M$ is sufficient only.

## 3. Where the two-original condition is essential

* **One original kept: the bound fails (PROVED).** For a flat balanced sign, S and all keepers but one measure in the Fourier basis and report. The last keeper applies Theorem 1 to its own latch. $G=1$ at $\delta=1.17/M$, blind transcript, nothing repaired.
* **Records rebuilt: it fails for any $n$ (PROVED).** Same test, then broadcast $k$ and rewrite. The transcript is not blind.
* **Hidden keys rebuild too (PROVED).** If the parties share a secret uniform $s$, S can announce $k+s$ modulo $M$. The *public* transcript is exactly address-blind, yet every key holder repairs its record. **Blindness must hold given the key.** ORDER's retained correlations are therefore dangerous twice: they can hide $x$, and they can hide a repair.
* **Shared entanglement** replaces the bound by one that weakens as the Schmidt rank grows (TRADEOFF-BLIND Q4).

## 4. What it says about causal order

Let $n$ count every comparing party, S included. Besides its address copy, party $j$ keeps a share. The shares are separable, and for each value of a classical key they are uncorrelated with the packet. $D_j$ is what party $j$ sees alone, $\tau$ the change in the address law, and $c_x$ the mean trace distance of the shares from a product, given the address and $x$.

**Theorem C (PROVED from Theorems A and B and ORDER 1c).** For a separable comparison that is block-blind given the key and keeps two originals,
$$\boxed{G\le\sum_jD_j+(n-1)\tau+(c_0+c_1)+F(\delta),}$$
where $F=2(1+\kappa)(\delta_0+\delta_1)$ for comparable amplitudes and the bracket of Theorem B otherwise, averaged over the key. Since $\tau\le D_j$, the first two terms are at most $(2n-1)\max_jD_j$.

*Proof.* For each key value the state is a packet with local ancillas, so section 1 applies. The bounds are linear or concave in $\delta$, so averaging is safe. What is left is the dephased joint state, which ORDER 1c bounds.

**Each term is needed.** Leaks: independent flags add. The $\tau$ term: slightly shifted common events reach ratio $2n-1$ with $\delta=c=0$. Correlation: parity shares with probability $\lambda$ have $D_j=\delta=0$, $G=\lambda=c_0+c_1$. Damage: the swap protocol has $D_j=c=0$, $G=4\delta(1-\delta)$.

**Agreement on edges (PROVED).** Fix thresholds $a<b$ and suppose, for each declared intervention, that every party has $D_j\le a$ or some party has $D_j\ge b$. If
$$(2n-1)a+c_0+c_1+F(\delta)<b,$$
then record-preserving message comparison finds a robust influence of $x$ on the group exactly when some single party already sees one. Meeting adds no edge and removes none. "They agree about causal order" means only this: the same thresholded relation from declared interventions to sealed systems, for one preparation, one class of comparison and one error budget. It does not say the edges are transitive or acyclic.

**When that agreement is wrong.** Whenever $D_{\rm full}\ge b$ while every $D_j\le a$. The flat sign has $D_{\rm full}=1$ and all $D_j=0$, so everyone agrees on "no influence" and is mistaken. In ORDER's models P and Q such observers agree on the same empty relation, although the complete coalition finds opposite directions. Stability of the inferred order is therefore not evidence that it is the underlying order. It measures how expensive the evidence against it is.

**When even the agreement is fragile.** For a flat bank the condition is $4\delta<b-\ldots$, whatever $M$ is. For amplitudes spread over many scales it becomes about $\delta\log M\ll b^2$. On a large enough record, separable tests can reveal a new edge while damaging every address with vanishing probability.

## Failure table

| Tried | Status |
|---|---|
| $G\le D_{\rm rec}+C\delta$, universal $C$, blind transcript, no secret shifts, any of the three averages | FALSE |
| $G\le D_{\rm rec}+f(\delta)$, $f\to0$ independent of $M$, same setting | FALSE for separable tests; OPEN for LOCC |
| Exactly blind transcript when the diagonals differ | True but misses $D_{\rm rec}$; use blocks |
| Public transcript blind is enough with keys present | FALSE |
| Low rank is necessary for a cheap joint test | Not shown; only for the block family |
| $\pi_k\to0$ on every slot is necessary for a cheap worst-slot joint test | FALSE, by the star |

## Left open

1. Can LOCC reach $\sqrt{\delta\log M}$, or is $\sqrt\delta$ its limit? If the latter, LOCC and separable tests differ without bound here too.
2. The exponent with three or more kept originals. The construction above uses two. More keepers make each drift dearer, but no bound that improves with $n$ is proved for uneven packets.
3. Which physical recording dynamics give a bounded number of weight classes? A flat bank does. That is a condition on the preparation, not on the contacts.
