# Do reliable records make a whole process classical? What is already proved

28 December 2026 · D181 and D194 · Claude, literature search. Papers were opened as PDF text. Places are those of the linked versions. Lines marked *ours* are short arithmetic that nobody has refereed.

**Short answer.** With perfect records, yes, and it is textbook. With approximate records, small interference between each *pair* of histories is known not to be enough. Bounds that avoid counting histories exist for neighbouring problems and use the same tools. We found no earlier example of a theorem that assumes only a small record error at each step and concludes that every record-keeping experiment is nearly classical.

## 1. Perfect records and exact decoherence

| Source | What it proves | Where it stops |
| --- | --- | --- |
| [Gell-Mann and Hartle 1993](https://arxiv.org/pdf/gr-qc/9210010), (4.8)–(4.12) | For a pure state, exact medium decoherence holds if and only if orthogonal record projectors exist. | Pure state, exact. The records need not be accessible. |
| [Strong decoherence](https://arxiv.org/pdf/gr-qc/9509054), (3.1)–(3.2), (3.15) | The same equivalence. Nested records express "permanence of the past". | Exact. |
| [Halliwell 1999](https://arxiv.org/pdf/quant-ph/9902008), (1.4)–(1.7), §2(A), §4(E) | Clear two-way proof. Mixed states have imperfect records. | §4(E) says finding an exactly decoherent set near an approximate one "remains open". |
| [Ormrod et al. 2026](https://arxiv.org/pdf/2605.07090), Theorem 6.1 | In any unitary circuit, ideal decoherence and its time reverse pick out one consistent set of histories. No state is assumed. | §9: only ideal decoherence, finite dimensions. |

## 2 and 3. Approximate records, and tiny terms that add up

* **[McElwaine](https://arxiv.org/pdf/quant-ph/9506034).** The bound $\lvert D_{\alpha\beta}\rvert\le\epsilon$ is "not sufficient for any ε" (2.4). His safe version divides by $n(n-1)$ for $n$ histories (2.6). With normalised overlaps, $\epsilon=\delta/2d$ is enough in dimension $d$ (3.28). That replaces the history count by the Hilbert-space dimension.
* **His worked example, Appendix E, Theorem 6.** One qubit, watched along a slowly turning axis, has off-diagonal terms below $\theta^2/n^2$ and sum-rule violation of order $e^{2\theta}$. *Ours:* with 12 steps and $\theta=3$, enumeration gives a largest term of 0.031 and a violation of 16.5.
* **[Strasberg, Schindler, Wang and Winter 2026](https://arxiv.org/pdf/2601.19703), §IV.A (9), §IV.B (18)–(19).** The closest warning. Pairwise decoherence can become perfect while the square-root measurement still names the history with probability only $(8/3\pi)^2\approx0.72$. This is for as many random histories as the effective dimension. "Discrimination errors can accumulate." Random-state model.
* **[Strasberg 2026](https://arxiv.org/pdf/2610.09845), §V.** The closest paper on records. Overlap $B$ of the record distributions bounds sum-rule violation by $\tfrac12\sum_{x\ne x'}\sqrt{p_xp_{x'}}\,B\le m\max B$ for $m$ alternatives (39). For several events he proves that each *pair* of histories decoheres (51), and says the other results carry over. The explicit factor $m$ would then be the number of histories, and redundancy is required to be "much larger than the number of possible histories". One initial state, records read at the end.
* [Dowker and Kent](https://arxiv.org/pdf/gr-qc/9412067), near (4.1), conjecture an exactly consistent set nearby, with a tolerance that depends on the number of histories. [Scherer and Soklakov](https://arxiv.org/pdf/quant-ph/0412024), (8), divide by that number.
* [Riedel, Zurek and Zwolak](https://arxiv.org/pdf/1312.0331), (31), quote sum rules to order ε for "almost every" coarse-graining. Approximate partial-trace consistency (47) is a definition, not a bound. [Riedel's branch theorem](https://arxiv.org/pdf/1608.05377) needs exact records and defers "imperfect records".
* [Gu, November 2026](https://arxiv.org/pdf/2611.33888), Theorem 2 (8). All pairs decohere with high probability at random times. The bound contains the number of pairs and says it must be tracked for long histories.
* [Reardon, Zenodo 2026](https://zenodo.org/records/21777079), §2.4 (14)–(17). Controls the gap between actual and classical outcome distributions, by *assuming* consistency after refining by the readout. It does not derive that from record accuracy.

## 4. Several times

| Source | Result | Limit |
| --- | --- | --- |
| [Clemente and Kofler](https://arxiv.org/pdf/1501.07517), (17) | A set of no-signalling-in-time conditions, with the arrow of time, is equivalent to one joint distribution for three times. | Exact |
| [Smirne et al.](https://arxiv.org/pdf/1709.05267), Theorem 2 | For Markovian statistics, classical if and only if the dynamics never generates and then detects coherence. [Sakuldee et al.](https://arxiv.org/pdf/2204.11698), Theorems 2–3, give commutation conditions. | Exact |
| [Strasberg and Díaz](https://arxiv.org/pdf/1905.03018), Theorems III.1–2 | Classical statistics imply that dephasing at earlier times is invisible. The converse needs Markovian, invertible dynamics. | Exact |
| [Milz et al.](https://arxiv.org/pdf/1907.05807), Theorems 2–4, (55)–(57) | Classical if and only if dephasing and doing nothing are indistinguishable to basis measurements, with memory allowed. Defines a distance to the nearest classical process. | Theorems exact. The distance is a linear programme, not bounded by record quality. Tests are basis readings only. |
| [Halliwell 2016](https://arxiv.org/pdf/1604.01659), §5 and Appendix B | Records let one final measurement replace a non-invasive sequence in Leggett–Garg tests. | Exact |
| [Szańkowski and Cywiński](https://arxiv.org/pdf/2304.07110) | Conditions under which measured trajectories also act as classical noise on another system. | Not derived from records |
| [Strasberg et al. 2023](https://arxiv.org/pdf/2209.07977), §III | Slow, coarse observables: interference scales as $D^{-\alpha}$. | Three times. The authors say it is not a rigorous theorem and that $n$ steps need "a separate, technically demanding argument". |
| [Strasberg, Reinhard and Schindler](https://arxiv.org/pdf/2304.10258), [Wang and Strasberg](https://arxiv.org/pdf/2406.15577) | Numerics, up to five times in the first. | The second says its scaling fails once histories number about $D$. |
| [Dowling et al.](https://arxiv.org/pdf/2112.01099), Result 1 (27)–(29) | Distance between a process and its equilibrated version. | Carries the total outcome count and needs few times. Not about records. |

## 5. Quantum Darwinism

[Brandão, Piani and Horodecki](https://arxiv.org/pdf/1310.8640), Theorem 2 and Proposition 3, and [Qi and Ranard](https://arxiv.org/pdf/2001.01507), Theorem 1, bound **one channel** in diamond norm. Proposition 3 gives agreement between $t$ observers with error $6t\delta^{1/4}$. Their input dimension enters as $d^6$, which is useless for a whole history. [Le and Olaya-Castro](https://arxiv.org/pdf/1803.08936) and [Gu, November 2026](https://arxiv.org/pdf/2611.05955), Theorem 2, concern states at one time. Gu's bound, disturbance plus twice disagreement, has no dimension factor, but he warns that "nondisturbance at one instant does not establish nondisturbance in a multitime experiment". [Korbicz's review](https://arxiv.org/pdf/2007.04276) contains no multi-time treatment that a text search could find.

## 6. Whole-channel statements and the tools

* **[Renes, Scholz and Huber](https://arxiv.org/pdf/1612.02051), §5.1, Corollary 1 and the example after it.** The nearest result to a "readable label means dephased" theorem. If a channel lets one observable be measured accurately, *judged on all inputs*, its complement is nearly blind to the conjugate basis, with no dimension factor. If accuracy is only calibrated on basis states, "there must be a factor of $d$". This is F08's lesson, in print.
* [Kretschmann, Schlingemann and Werner](https://arxiv.org/pdf/quant-ph/0605009), Theorems 1 and 3. Dimension-free continuity and information–disturbance bounds.
* [Gao](https://arxiv.org/pdf/1410.5688), Theorem 1. Projective checks that each pass with error $\varepsilon_i$ on **one given state** disturb it by at most $2\sqrt{\sum\varepsilon_i}$ in trace norm. No count of outcomes.
* [Gutoski](https://arxiv.org/pdf/1008.4636), Definition 1 and Proposition 2. The norm for telling multi-round processes apart with adaptive tests.
* **[Stahlke](https://arxiv.org/pdf/1305.2186), (49), Definition 5 and §VI.D (88).** For basis histories at every gate, the *absolute* sum $\sum\lvert D(j;k)\rvert$ is at most the product of each gate's "interference producing capacity". **So a bound without a history count is in print.** It is worst case, multiplies over gates and does not mention records.
* **[Lin and Lin](https://arxiv.org/pdf/1410.0932), Theorem 24 (A.10).** Cauchy–Schwarz over steps, giving $\sqrt{\epsilon TN}$ from total "explosion" probability $\epsilon$. This is close in form to $\sqrt{WQ}$ in [Theorem 1 here](THEOREM.md).

## Verdict

**KNOWN.** Exact records if and only if exact decoherence. Exact multi-time equivalences. Pairwise smallness can fail badly. Basis calibration costs a factor of the dimension.

**Corollaries of known results** (*ours*, unrefereed).

1. If inserting a dephasing step at time $k$ changes the channel, with its memory, by at most $\delta_k$ in diamond norm, the whole adaptive process changes by at most $\sum\delta_k$. Swap one step at a time and use the triangle inequality. The history count never appears.
2. If a step may corrupt an old entry with probability at most $\varepsilon$ on *every* input in each of $d$ record sectors, and the records are read at the end, Cauchy–Schwarz gives $\delta_k=O(\sqrt{d\varepsilon})$. Here $d$ counts sectors that can interfere in that step. Over $L$ steps the error is $O(L\sqrt{d\varepsilon})$.
3. Stahlke's product, applied to gates that nearly preserve the label, gives a similar exponential-form bound.

So "the error need not grow with the number of histories" should not be the headline.

**Precise gap.** We found no earlier example of:

* a bound in terms of the *observed* probability that a stored entry ever changes, rather than a worst-case channel distance;
* fan-in per gate in place of record dimension, with matching circuits showing how error, record size and number of steps trade off;
* the same for records written adaptively, or readable but never read.

A referee should compare Theorem 1 with Stahlke and with Lin and Lin before anything is claimed.

## Search record

arXiv listings and full text, the web, Zenodo's public search and GitHub, on 28 December 2026, with a separate pass for mid-October to December 2026. Terms: approximate decoherence or consistency, records, redundant records, objective past, Kolmogorov consistency, process tensor, comb, diamond norm, macrorealism, clumsiness, quantum Darwinism with histories, information–disturbance, pinching, union bound, path interference, interaction-free queries. Indexing of recent work is patchy.

**Not opened:** Dowker and Halliwell 1992 (taken from McElwaine's account), Griffiths 1984, Omnès 1988, Finkelstein 1993, the published version of any preprint, and full texts of three Zenodo leads ([21776944](https://zenodo.org/records/21776944), [23840694](https://zenodo.org/records/23840694), [23280908](https://zenodo.org/records/23280908), descriptions only). Brun's papers and Feng et al. were not checked. Riedel's announced companion paper on Darwinism and histories was [never published](https://arxiv.org/pdf/2610.09845), according to Strasberg §I.
