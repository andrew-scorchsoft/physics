# Hostile review of Theorem 5 (kept, imperfect records)

28 December 2026 · Claude, fresh referee. I derived a bound before reading the proof. Checks: [kept_review.py](kept_review.py), 50 seconds. Nobody has refereed my additions. No specialist has checked anything.

**Verdict.** The displayed bound is right. It isn't sharp: errors add **in quadrature**, not linearly, so $\sum_k(m_k-1)B_k$ becomes $\sqrt{\sum_k(m_k-1)B_k^2}$. Rewrite the paragraph after the proof. "Errors add over events" follows in a line from Strasberg's (39), so it can't be the headline.

## The stated proof

| Attack | Outcome |
| --- | --- |
| Polar form with singular $G$, Gershgorin | Hold. The partial isometry extends because $\dim F_k\ge m_k$. |
| "An isometry followed by $A-O$" | Holds. But it throws away the orthogonality of the $\Pi_i$. |
| One event at a time, later steps acting on earlier fragments | Holds. Both circuits share the gates. |
| Projectors of later events acting on earlier fragments | Holds, but $V_k$ can then change old entries. Count it in $W$. $Q$ need not be 0. |
| $Q$ defined for the ideal circuit | Properly defined, but **not what an experimenter sees**. Fix 2. |
| "Twice the bound" | **Unclear.** Fix 3. |
| $\log L$ copies | Right, and needed. The coefficient halves. Fix 4. |

## Fix 1. A stronger theorem, with mixed records

**Setting.** Event $k$ writes a state $\sigma^{(k)}_i$, pure or mixed, into fresh $F_k$. Purify it as $\xi^{(k)}_i$. Let $R^{(k)}_j$ be the projectors of *any* chosen reading of $F_k$ (add an ancilla for a general measurement). Let $\varepsilon_k$ be the largest chance, over outcomes $i$, that a freshly written record is misread. The ideal circuit writes $e_i=R_i\xi_i/\lVert R_i\xi_i\rVert$ instead.

**Claim (PROVED below).** Let $Q$ be the change rate seen when the **real** run is watched with these readings, and $W$ its fan-in, counting each $V_k$. Then the real unwatched run and the ideal watched run differ by at most

$$\sqrt{\textstyle\sum_k\varepsilon_k}+\sqrt{WQ}+Q/2 .$$

*Proof.* Let $\phi,\tilde\phi$ be the real and ideal vectors before event $k$. Since $\Pi_i\Pi_j=0$ for $i\ne j$, and $\langle\xi_i|e_i\rangle=\sqrt{1-\varepsilon_{k,i}}$,
$$\langle V_k\phi|\tilde V_k\tilde\phi\rangle=\langle\phi|D_k|\tilde\phi\rangle,\qquad D_k=\sum_i\sqrt{1-\varepsilon_{k,i}}\,\Pi_i .$$
As $\lVert1-D_k\rVert\le s_k:=1-\sqrt{1-\varepsilon_k}$, the real part of the overlap drops by at most $s_k$. Other gates preserve it. So it ends at least $1-s$, with $s=\sum s_k$. If $s\le1$ the trace distance is at most $\sqrt{2s-s^2}\le\sqrt{2s-\sum s_k^2}=\sqrt{\sum\varepsilon_k}$. If $s>1$ then $\sum\varepsilon_k>1$, which is trivial. Copying readings to a log is unitary, so this also compares the two *watched* runs. Theorem 3 holds for any writing step, so apply it to the real circuit. ∎

**Pure records with overlaps at most $B_k$.** Read in the polar basis. Then $\langle\xi_i|e_i\rangle=(\sqrt G)_{ii}$, and
$2-2(\sqrt G)_{ii}=[(\sqrt G-1)^2]_{ii}\le[(G-1)^2]_{ii}\le(m-1)B^2$.
So $\varepsilon_k\le(m_k-1)B_k^2$.

In 150 random circuits, with later disturbance and projectors reaching into old fragments, the total stayed below the bound (largest ratio 0.9994).

**Is it sharp?** For two outcomes and undisturbed fragments the pure-state distance is *exactly* $\sqrt{1-c^{2L}}$, with $c^2=\tfrac12(1+\sqrt{1-B^2})$. That is about $\tfrac12\sqrt L\,B$, your 1/2 at $L=1$. For larger $L$ your bound loses a factor $\sqrt L$. **Worst case:** $L$ fresh qubits in $|+\rangle$, each recorded with overlap $B$ in its $Z$ basis, then all read in $X$. The violation is $0.40\sqrt L\,B$ for large $L$. So $\sqrt L$ can't be improved, and for two outcomes and small $B$ the best constant is between 0.40 and 0.50.

## Fix 2. Which $Q$

Use the claim above, where $Q$ is measured on the real device. The ideal $Q$ differs from it by at most the writing term.

## Fix 3. The sum-rule sentence

Not *looking* at an untouched fragment changes nothing else, exactly, by no-signalling. Not *writing* the record can change everything, and the theorem says nothing about it. The real content compares the run with one where a perfect measurement of event $k$ is inserted and its answer ignored. Say:

> Inserting perfect measurements of any of the events at the time they happen, and ignoring the answers, changes the statistics of everything outside the untouched fragments (and their lost purifying parts) by at most $\sqrt{\sum_k(m_k-1)B_k^2}$. Here $B_k$ is the largest root fidelity between record states. If the fragments are read too, in the chosen readings, allow twice $\sqrt{\sum\varepsilon_k}$.

*Proof of the first part.* Map $e_j\mapsto\xi_j\otimes|j\rangle$. This isometry on the fragment sends $\xi_i$ to a state with overlap $(\sqrt G)_{ii}$ with $\xi_i\otimes|i\rangle$. Continue as above. Purification overlaps never exceed fidelity. ∎

**The reading matters.** The polar basis for $N$ copies is a joint measurement on all of them, and a bad reading can act as a quantum eraser. Fix 1 allows local readings: use their misreading rate.

## Fix 4. Copies

$N\ge\big[\tfrac12\ln(L(m-1))+\ln(1/\delta)\big]/\ln(1/b)$. The worst case above shows $\tfrac12\ln L$ is needed.

## Fix 5. Strasberg

I opened [v2](https://arxiv.org/pdf/2610.09845), §V.A.4 and §V.B.

* You quote (39) correctly. $N\gg$ number of histories is there too, but as part of his *definition* of redundancy, not what (39) demands. For $m^L$ histories it needs $N\sim L\ln m/\ln(1/b)$. **The gain is from $L$ to $\log L$, not from exponential to $\log L$.**
* **His (39) already gives an additive bound.** If fragments are separate and left alone, record distributions multiply, so overlaps are products. Then $\tfrac12\sum_{x\ne x'}\sqrt{p_xp_{x'}}\prod B$ is at most half the largest row sum:
$$\tfrac12\Big[\prod_k\big(1+(m_k-1)B_k\big)-1\Big]\approx\tfrac12\sum_k(m_k-1)B_k .$$
This is half your term and covers mixed records. He doesn't write it.
* F08 is a fair example. With $d$ words read once at the end, the violation is $1-1/d$ and the overlap is $\tfrac4d(1-\tfrac1d)$. The first form of (39) gives $2(1-1/d)^2$. So a factor proportional to $d$ is needed, and (39) is sharp within 2.

## Prior art

**KNOWN**

* *The picture.* [Brun](https://arxiv.org/pdf/quant-ph/9710021), end of §II: $H_{sys}\otimes H_1\otimes\cdots\otimes H_N$, each part touched once and left alone, gives exact decoherence. [Riedel, Zurek and Zwolak](https://arxiv.org/pdf/1312.0331), §V, (74)–(76): imperfect records of several events in separate sub-environments, fidelity exponential in their size. "The same conclusions hold" for many events, with no total bound.
* *The quadrature tool.* [Huang et al.](https://arxiv.org/pdf/2511.10832), Theorem 19, (6.25), bound adaptive discrimination of $n$ channel uses by $\lVert I-\Re M_W\rVert$, $M_W=V_1^\dagger W V_2$. Our $D_k$ is their $M_W$. It is Hermitian, hence $\sqrt n$. They credit the parallel version to Yuan and Fung (2017). It descends from [Demkowicz-Dobrzański and Maccone](https://arxiv.org/pdf/1407.2934).
* *The same shape.* Gentle sequential measurement, $\sqrt{\sum\varepsilon}$: [Gao](https://arxiv.org/pdf/1410.5688), Theorem 1, and [O'Donnell and Venkateswaran](https://arxiv.org/pdf/2103.07827), Theorem 1.2.

**Follows in a line.** The linear bound. The quadrature version is a short application of the tools above.

**We found no earlier example of** the statement itself: a sum-rule or whole-experiment bound for histories with separately kept imperfect records, growing as $\sqrt{\sum\varepsilon_k}$, with $\tfrac12\ln L$ copies necessary and sufficient.

**Nearby, without it.** [McElwaine](https://arxiv.org/pdf/quant-ph/9506034) (2.6), history count. [Strasberg et al.](https://arxiv.org/pdf/2601.19703), pseudo-random histories. [Arefyeva and Polyakov](https://arxiv.org/pdf/2509.00845), §II.2, a "tape recorder" environment, no such bound. [Zenodo 25516178](https://zenodo.org/records/25516178) (22 December), entry-by-entry decoherence in a gas. [Zenodo 21776944](https://zenodo.org/records/21776944), energy limits on records.

**Searched** on 28 December 2026: web, arXiv listings (September to December), Zenodo, GitHub. Terms: histories, records, Darwinism, collision models, process tensors, Schur multipliers, channel discrimination. **Not opened:** Dowker and Halliwell 1992, Finkelstein 1993, Yuan and Fung 2017. Imperfect-detection trajectory papers got only a light search.

## How much it matters

Modest: useful to authors of record-based histories papers. It doesn't meet the project's bar.
