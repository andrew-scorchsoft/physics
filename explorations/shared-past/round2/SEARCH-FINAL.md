# Last search on the message-only floor and the dated-event result

29 December 2026 · Claude, separate literature search, nothing derived · about Theorem A of [LOWER.md](LOWER.md) and the statement in [DATED.md](DATED.md) · builds on [SEARCH-MESSAGES](SEARCH-MESSAGES.md) and [SEARCH-CLOCKS](SEARCH-CLOCKS.md) · no specialist has checked it.

"Opened" means I downloaded the text and read the theorem quoted and its scope. Zenodo and SSRN items are preprints.

## Verdict

| Result | Verdict |
|---|---|
| **A.** Error at least $cM^{-2/3}$ by messages, any number of rounds, against $2.24/M$ for separable instruments | **No earlier example found** of this task or this bound. **But much larger LOCC–separable gaps, uniform in rounds, are published**, one of them in a task that must not disturb the state. The method's parts are known |
| **B.** Dating to a fraction $f$ opens a certain test at average error about $2.34f$, and at least about $0.12f$ is needed | **No earlier example found** of the two-sided price. **Not surprising in kind:** aligning frames is known to lift the lock, and reading an offset without reading the codeword is known coding theory |

Neither is a breakthrough. A is a modest result for LOCC specialists. B is a quantitative lemma.

## A. What changes since the last search

### 1. A far bigger separation came out nine days ago

[Dong, Zenodo 25434370](https://zenodo.org/records/25434370), version 2, 20 December 2026. Opened in full. It was listed but not opened last time.

* **Theorem 1.** A mixture of Bell pairs sits on five (or four) rectangles in a 5×5 grid. A separable channel recovers the pair **perfectly** from one copy. For $n$ copies, every LOCC protocol that aims at close to one pair per copy has overlap at most $2^{-cn}$ with the target.
* The proof (Theorem 2) allows helper entanglement that is charged for. It holds "without any uniform cap on the number of rounds".
* The separable channel works because, in the paper's words, "measuring the corresponding product projectors identifies the subspaces and preserves the ebit". So this is a separable non-disturbing measurement that LOCC can't imitate.

**What it means for us.** In Dong's task the separable error is 0 and the LOCC error tends to 1. Ours has both going to 0, and a proved difference of at most about $5\times10^{-11}$. So don't present Theorem A as "a polynomial separation between LOCC and separable operations in disturbance" without saying exactly which task. **Dong doesn't imply Theorem A:** the target there is a many-valued shared state, not two pure states and a readable label, and no label error is defined.

### 2. The domino comparison in LOWER.md is out of date

[Abel, SSRN 7573038](https://doi.org/10.2139/ssrn.7573038), 2026. **Only the abstract was read** (from Crossref, because SSRN refused the download).

* It gives the exact best LOCC success for the nine domino states as $(15+2\sqrt{30})/27$. That is an error of about **0.0387**. LOWER.md quotes the older floor of $1.9\times10^{-8}$ from Childs and others. That floor is still true, but it is no longer the best known.
* It says the best value of finite LOCC protocols "is the least separately concave majorant of a terminal payoff on a product of density-matrix spaces", with a complete family of polynomial certificates, "in fixed finite input dimensions with a finite classical output alphabet".
* **Our test has classical outputs only** (an answer and two labels), so at each fixed $M$ it appears to fall in that scope. This is the general form of the "price function" that SEARCH-MESSAGES suggested and LOWER.md looked for. The abstract gives no growth law in dimension. **Read the full paper before anyone works on the exponent**, and don't claim the price-function idea.

### 3. The other papers named in the brief

| Source, opened | What it proves | Exact difference from Theorem A |
|---|---|---|
| [DFR, Zenodo 25634525](https://zenodo.org/records/25634525), 13 December 2026. Read in full | **Theorem 1:** the best separable yield from two copies of a two-qutrit state is $(3+\log_23)/4$, and LOCC stays strictly below, for any number of rounds. **Lemma 8:** a function of the two diagonals, convex in each, can't fall along a protocol tree | "The gap is qualitative; we give no numerical lower bound". One fixed state, no growth, no disturbance. Lemma 8 is the closest published relative of a price function on **diagonals**, which is what LOWER.md's $\Phi$ and $w_k$ also use. Cite it |
| [Childs, Leung, Mančinska, Ozols, 1206.5822](https://arxiv.org/abs/1206.5822) | **Theorem 2:** error at least $\frac2{27}\eta^2/n^5$ for $n$ states. **Lemma 1:** information gained at the stopping point forces disturbance $\ge\eta\varepsilon$ | Same plan as ours: stop part way, then charge the damage. Their damage is overlap between states to be told apart, and the bound weakens with $n$. Two orthogonal pure states can always be told apart by LOCC, so it gives nothing for our pair. The label audit is what we add |
| [Kleinmann, Kampermann, Bruß, 1105.5132](https://arxiv.org/abs/1105.5132) | **Section III.B:** the splitting device behind our Lemma 4. **Proposition 1:** a necessary condition for perfect discrimination in the limit | Yes or no only. They stop on a "regular deviation measure" of discrimination. We stop on the spread $\Phi$. The device is theirs |
| [Lim, 2610.04288](https://arxiv.org/abs/2610.04288) | **Theorem 1:** two-way LOCC separates any $k$ orthogonal maximally entangled states when $d\ge Ck^4[\log(2k)]^\nu$ | One-way against two-way. Polynomial in the *number of states*. "These statements concern perfect discrimination … We do not infer a bounded error separation" |
| Cohen: [1912.02330](https://arxiv.org/abs/1912.02330) Theorem 1, [2207.03573](https://arxiv.org/abs/2207.03573) Theorem 1, [2310.05362](https://arxiv.org/abs/2310.05362) Theorem 3 | A continuous path of product operators must exist for measurements, channels and instruments in the LOCC limit. The second paper gives an error bound for orthogonal pure states | The instrument version has no error term. The error version has no instrument. Neither gives a rate in $M$ |
| [Liu, Yu, Qiao, 2612.26590](https://arxiv.org/abs/2612.26590), 16 December 2026, Eqs. (25) and (26). **New since the last search** | **Error plus disturbance** for LOCC recovery of a hidden bit is at least $\min\{p,1-p\}-o(1)$, though the bit alone can be found with vanishing error | Closest in wording. Disturbance is trace distance of the shared *state*, not label error. Their locking bounds also hold for the wider PPT class, so this shows no LOCC–separable split. It must be cited |
| [Han, Zenodo 24677687](https://zenodo.org/records/24677687), Theorem 7 | A strict LOCC–separable gap for four two-qubit states, uniform in rounds | "We do not claim a numerical lower bound on the gap" |

Also relevant to method: [Jeronimo, Wu, Xu, 2612.22902](https://arxiv.org/abs/2612.22902) section 4.1, 14 December 2026, uses a potential on the protocol tree that "never increases", so the bound "does not degrade" with rounds. [Bakshi and Rozos, 2612.27178](https://arxiv.org/abs/2612.27178), has a related result. Both bound LOCC and separable measurements alike, so they show no gap. [Miao, 2611.14295](https://arxiv.org/abs/2611.14295) (abstract) separates joint from separable readout, not separable from LOCC.

### Does anyone ask for it?

**Nobody asks this exact question.** Three papers ask for something near it:

* Childs and others list as a goal to "investigate the possibility of larger gaps between the sets of LOCC and separable operations". Their "major open question" is whether the LOCC error can tend to 1 for orthonormal **product** states. Ours doesn't answer it.
* Cohen (1912.02330, closing section) says his paths suggest "new approaches for obtaining lower bounds on the error necessarily incurred when implementing a measurement M by LOCC", and hopes for an extension to "more general tasks". Theorem A is one such bound, by another route.
* Chitambar, Cui and Lo's conjecture of "much larger gaps" is about distillation. Dong's paper speaks to that far better than ours.

**Who would use it.** People proving limits on LOCC, for the stopping rule on spread and the charge on unequal labels (Lemmas 2, 3 and 5). The bound itself is unlikely to be used outside that group.

## B. Dating an event

### Closest papers

| Source, opened | What it has | Exact difference from DATED.md |
|---|---|---|
| [Bartlett, Rudolph, Spekkens, quant-ph/0610030](https://arxiv.org/abs/quant-ph/0610030), sections II.C and V | Partly aligned frames give a "weighted G-twirling" that "approaches the identity map" as "the imprecision in this alignment approaches zero" | This already makes it **expected** that good dating lifts the lock. It gives no rate for a certain test and no record error |
| [Schuch, Verstraete, Cirac, quant-ph/0404079](https://arxiv.org/abs/quant-ph/0404079), Eq. (19) and Table I | The closest *rate*: a flat reference of size $M$ names one of $N$ hidden states with error $(N+1)(N-1)/3MN$ | Error in the *test*, for a phase lock and an entangled reference. We have a certain test, a slot lock, classical dating, and the price falls on the *records* |
| [Gottesman, Kitaev, Preskill, quant-ph/0008040](https://arxiv.org/abs/quant-ph/0008040), section II, Eq. (16) | Codewords spaced $r_1$ apart let you measure and undo any shift smaller than $r_1/2$ without learning the codeword | **This is step 2 of our protocol.** Slots at least $w$ apart inside a block identify an offset in a window of $w$. Credit it. We add balanced blocks for *every* balanced sign, and the count $2w+2$ |
| [Fujiwara, 1206.0260](https://arxiv.org/abs/1206.0260), Theorem 1. Recent: [Martínez-Moro and de los Ríos, 2611.10903](https://arxiv.org/abs/2611.10903), 7 November 2026 | "Quantum synchronizable codes": find a lost block boundary without disturbing the encoded state. The window is $a_l+a_r<k_2-k_1$ | The same idea, for many qubits in a stream. No hidden influence, no two keepers with separate offsets, no record error |
| [Ahmadi, Smith, Dragan, 1508.03341](https://arxiv.org/abs/1508.03341) | Sending spins between partly correlated frames | Communication, not a local test. Two later citing papers listed since 2024, both judged by title: not this |
| [Costa and others, 0902.0935](https://arxiv.org/abs/0902.0935) (abstract) | Frame size needed to violate a Bell inequality with large spins | A threshold for a different test |

**Practice.** Time-bin work with poor synchronisation either finds the offset from coincidences ([0901.3203](https://arxiv.org/abs/0901.3203), [2612.01548](https://arxiv.org/abs/2612.01548)) or removes the need for a stable phase ([Leipe and others, 2612.29768](https://arxiv.org/abs/2612.29768), 17 December 2026, abstract). [Euler and others, 2502.18336](https://arxiv.org/abs/2502.18336) (abstract) certify many-slot entanglement from two bases, and the abstract mentions no clock offset. We found none that prices what the test does to a time record. On which-time records and erasers we found only the usual trade-off between which-time information and visibility, by abstract and search summary.

**The floor of about $0.12f$.** We found no earlier example of a lower limit of this kind. It rests on [PARTIAL-SHIFTS](PARTIAL-SHIFTS.md) and holds for independent flat windows only.

**Does anyone ask for it?** Yes, in general terms. Bartlett and others, section VII: "What is the answer to such questions in the case where one has an imprecise RF or two parties share RFs that are only partially correlated? … these sorts of questions have been scarcely addressed for the case of shared RF that are partially correlated." That was 2007. DATED.md answers it for one task. Nobody was found asking about dating and hidden influence.

**Who would use it.** People working on restricted reference frames. Possibly people who test many-slot time-bin entanglement, but only if they need to keep the time record, and we found no one who says they do.

## Safe wording

* **A:** "We found no earlier example of a floor, for any number of rounds, on the label error of a message-only test (searched 29 December 2026). Larger separations between LOCC and separable operations are known for other tasks (Dong 2026). The stopping device is due to Kleinmann, Kampermann and Bruß."
* **B:** "That aligned frames lift the lock is known, and reading an offset without reading the slot is a shift-resistant code (Gottesman, Kitaev and Preskill). We found no earlier example of the price in record error, from either side."

## Fixes suggested to other files (not made)

1. LOWER.md, "What is gained": add Abel's exact domino value and Dong's Theorem 1.
2. LOWER.md, "A candidate price function": cite Abel, and Lemma 8 of Zenodo 25634525.
3. DATED.md, step 2: credit shift-resistant and synchronizable codes.

## What was searched, 29 December 2026

* **arXiv:** about 55 title, abstract and full-record queries. These included the newest entries to 28 December for LOCC, local operations and classical communication, separable operations, superselection and reference frames.
* **Web:** eight searches on LOCC against separable scaling, non-destructive local discrimination, imprecise shared frames, time-bin tests with unsynchronised clocks, synchronisation codes, which-time erasure, and Abel's paper.
* **Zenodo:** public GET only, 19 searches. PDFs opened for three records: 25634525 and 25434370 in full, 24677687 at Theorem 7.
* **Citations:** OpenAlex from 2024 on for 1206.5822 (31), 1105.5132 (3), 1912.02330 (6), 1508.03341 (2) and quant-ph/0302039 (22), read by title.
* **GitHub:** seven repository searches, nothing relevant.

**Gaps.** Abel's full text wasn't available. Semantic Scholar refused for rate limits. Many arXiv phrase queries returned nothing, which is weak evidence. For the long papers I read the named theorems and scope, not every page. No source archive or code was opened, and I didn't check any paper's proof. The one real risk is Abel's paper, which may contain methods or examples that bear on Theorem A.
