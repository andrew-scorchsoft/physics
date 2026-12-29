# What does round one change elsewhere?

29 December 2026 · Claude, sideways scout · a fresh reader with no part in round one. No specialist has checked this.

**Answer.** Of 21 candidates, 20 are killed and one survives. The survivor is worth **one small round, not a programme**. It matters to a narrow field, the people who define and measure "branches" of a quantum state. It isn't a step towards unification and doesn't meet the bar. Nothing here is worth a round in quantum gravity, cosmology, sensing, telescopes, dark matter searches or cryptography.

## The survivor: a many-branch state can be easy to undo even when two of its branches are hard to interfere

> **Corrected by a fuller reading, 29 December 2026** ([search](SEARCH-BRANCHES.md)). The principle is KNOWN, from work on telling superpositions from mixtures. The paper's Eq. (46) is right and prints the full sum over pairs, which this note left out. What is missing there is a rule tying the error to the number of branches. The step behind Eq. (53) does fail, but the cluster-state example below doesn't show it, because the paper excludes measures that count only depth. Interfering a pair needs about $\sqrt{\epsilon M/2}$ uses of $f$ in our best attempt, not $\epsilon\sqrt M$. This is a remark, not a round.

**In one breath.** A widely cited test says a superposition has split into separate "worlds" if no two of them can feasibly be made to interfere. Round one showed that a joint test can see the phase between two halves of $M$ alternatives while hardly touching any single one. Turn that round: checking pairs can miss an easy test of the whole.

**The question.** If every pair of $M$ branches is hard to interfere, is the whole state then hard to undo, and hard to tell from a plain mixture? If not, what is the right test, and does it still allow branches in ordinary matter?

**Who asks.** [Riedel, *Wavefunction branches demand a definition!*, 2506.15663](https://arxiv.org/abs/2506.15663), closing section: "What quantum computing resources are needed to simulate (and potentially reverse) a purportedly irreversible process?" And on this definition: "little is known about how the branch structure behaves as the error is varied."

**What is claimed now.** [Taylor and McCulloch, 2308.04494](https://arxiv.org/abs/2308.04494), published in Quantum in 2025, compare the gates needed to interfere two branches, $C_I$, with those needed to tell them apart, $C_D$.

* Definition 4 asks for $C_I\gg C_D$ for every pair, at a fixed small error $\epsilon$.
* Section 8 bounds the difference between the state and the mixture by $\sum_{i>j}\sqrt{p_ip_j}$ times the pair signal (Eq. 46). It concludes that if every pair is infeasible, "then so is discriminating between $\rho$ and $\rho_{\rm diag}$".
* Appendix B, Eq. (53), says the pair cost approximately lower-bounds the cost of reversing the whole state. They stress that this needs no complexity conjecture.
* They expect "exponential proliferation of branches".

**What looks wrong.** These are my derivations. Nobody has refereed them.

1. **The sum over pairs isn't small.** For $M$ equal branches, Eq. (46) allows a total of $\frac{M-1}2$ times the pair signal. Now run the preparation backwards and ask "are we back at the start?" That test has signal exactly $2/M$ on each pair, yet it separates the state from the mixture by $1-1/M$. It meets Eq. (46) with equality. It also separates the state from its balanced sign flip perfectly. A small check with $M=8,32,256$ gave pair signals 0.25, 0.0625, 0.0078 and totals 0.875, 0.969, 0.996, as the formula says. So a fixed $\epsilon$ says nothing once $M>2/\epsilon$.
2. **Eq. (53) uses a step that fails.** Its proof says that since $\Psi=\sum_ic_i\psi_i$, preparing $\Psi$ must cost at least as much as preparing two of its terms. A sum can be simpler than its parts. Example: prepare a 2D cluster state, with one extra qubit at each vertex choosing its readout basis. Its depth is fixed. One readout pattern leaves a toric code and another leaves a product state ([Tantivasadakarn et al., 2112.01519](https://arxiv.org/abs/2112.01519), abstract, for the cluster state to toric code step). A depth-$t$ circuit's overlap with the toric code is at most about $e^{-\alpha n/(t+1)^2}$ ([Li, Lee and Yoshida, 2405.07970](https://arxiv.org/abs/2405.07970), Theorem 1). So interfering *that pair* needs depth growing like $\sqrt n$, while undoing the whole state takes fixed depth.
   **Limits of the example.** It counts depth, not gates, and the paper counts gates. Other pairs in it are easy to interfere, so it breaks the proof but not yet the statement with "every pair hard" as a premise. The bound must also be extended to include the label qubits.
3. **A ceiling.** Make the error small enough for Eq. (46) to guarantee anything. Then every equal-weight pair costs at most one reversal plus a check of the qubits. So this guarantee can never promise more than the cost of running the state backwards.

**What survives of their picture.** Two branches of equal weight are safe, because undoing the state is itself a pair test. Everyday "natural" evolution isn't touched: undoing a large state is still impractical. What goes is the inference from pairs to the whole.

**Closest work, and what it lacks.**

| Source, opened | Has | Lacks |
|---|---|---|
| Taylor and McCulloch, App. D.1–D.2 | Good coarse splits make good fine splits | The converse, which is what fails |
| [Aaronson, Atia and Susskind, 2009.07450](https://arxiv.org/abs/2009.07450) | Seeing a phase costs the same as swapping, for one pair | Many branches. Applied to two *packets* of branches it gives the right test at once |
| [McElwaine, quant-ph/9506034](https://arxiv.org/abs/quant-ph/9506034), abstract here, details in [our earlier search](../../persistent-histories/PRIOR-PERSISTENCE.md) | Small pair overlaps can add up over many histories | Gate costs |
| [Strasberg et al., 2601.19703](https://arxiv.org/abs/2601.19703), around Eq. (17) | Near-orthogonal pairs, yet records fail as a set | About overlaps, not the cost of interference |
| [Pilatowsky-Cameo et al., 2609.19254](https://arxiv.org/abs/2609.19254) | Explicit branching in one many-body model | Tests only collective observables, so it isn't affected |

The principle "pairs aren't enough" is **KNOWN** for overlaps. We found no earlier example of it for interference cost, or of the fault in Eq. (53). I checked the titles of the 19 works OpenAlex lists as citing the paper and opened five of them.

**Who would act differently.** People writing branch-finding algorithms, who would test packets of branches as well as pairs. Also the programme that uses the pair measure as "observerness" in Wigner's friend experiments on quantum computers ([Zeng, Labib and Russo, 2409.15302](https://arxiv.org/abs/2409.15302), §3.2). Their present friends have two branches, so their numbers stand. The warning is for friends with many outcomes.

**Cheapest decisive calculation.** Find a state where *every* pair is hard. Take $\sum_x|x\rangle|f(x)\rangle$ with $f$ a random many-to-one function. One use of $f$ makes or undoes it. The branches are labelled by a value anyone can read. CONJECTURE: interfering any two needs about $\epsilon\sqrt M$ uses of $f$, up to logs, even with short advice about $f$. This looks like a page of standard search lower bounds. Then restate the definition with packets, and check it on the paper's own examples.

**What would kill it.**

* A cheap circuit that interferes some pair in every such state. That would rescue Eq. (53) with "every pair hard" as a premise. Try this first.
* The packet test and the pair test agreeing, up to constants, for states made by ordinary thermalising dynamics. Then this is a footnote.
* An earlier correction by the authors. None in the current arXiv version (v4).

**Size.** One agent for the proof, one to attack it. If it holds, it is a short comment with a repaired definition.

## Killed

| # | Idea | Who would care | Why it dies |
|---|---|---|---|
| 1 | Closed universes: one observer reads the phase between another's pointer states, at a record cost near $e^{-S}$, so their accounts differ by order one | Quantum gravity theorists | Nearest miss. [Harlow, Usatyuk and Zhao, 2501.02359](https://arxiv.org/abs/2501.02359) §6 do say accounts should agree "up to effects which are exponentially small in $S_{\rm you}$". But their rule rests on real decoherence. Reading the phase needs the observer *and* its environment, and one unheld copy hides it. What is left is the ordinary Wigner's friend puzzle |
| 2 | Black hole microstates or radiation as $M=e^S$ alternatives | Black hole information | The $1.17/M$ is just a gentle test in a huge space. No bound on who can perform it, which is the real question |
| 3 | Quantum origin of cosmic structure hidden in lost phases | Cosmologists | One unheld record hiding the phase is standard decoherence. Branching of fluctuations is in [Nelson and Riedel, 1711.05719](https://arxiv.org/abs/1711.05719). No new observable |
| 4 | Gravity beating $4\delta(1-\delta)$ as proof it isn't classical messaging | Tabletop gravity | [Lami, Pedernales and Plenio, 2302.03075](https://arxiv.org/abs/2302.03075) already test gravity against local operations and messages, with random inputs and no entanglement. Ours needs masses in many places *and* secret keys, which is harder |
| 5 | Optical telescope arrays: test the phase, keep the arrival record | Astronomers | The limit on local measurements is [Tsang, 1108.1829](https://arxiv.org/abs/1108.1829), and compressing arrival times is [Khabiboulline et al., 1809.01659](https://arxiv.org/abs/1809.01659). Nobody needs the arrival record afterwards |
| 6 | Clock or magnetometer networks for dark matter walls | Dark matter searches | [GNOME, 2102.13379](https://arxiv.org/abs/2102.13379) looks for correlated classical signals. No phase between recorded alternatives is involved |
| 7 | Entangled detectors for gravitational waves that also keep a time stamp | Detector builders | Same reason. The signal is a common classical phase |
| 8 | Hiding what each sensor saw | Sensor networks | A crowded field with its own criteria, for example [2601.19206](https://arxiv.org/abs/2601.19206). A secret shift is a one-time pad on labels |
| 9 | Error correction: syndromes agree while coherent errors hide | Quantum computing | Random Pauli twirling already plays the lock, and [recent work](https://arxiv.org/abs/2610.19779) targets coherent noise directly. No threshold or decoder changes |
| 10 | Key distribution: check the phase without spending time-bin key | Cryptographers | [Lo, Chau and Ardehali, quant-ph/0011056](https://arxiv.org/abs/quant-ph/0011056) already make the lost fraction small by using unequal basis odds |
| 11 | Replace secret shifts with pseudorandom ones | Cryptographers | A routine swapping argument. Keys are only $\log_2M$ bits, so there is little to save |
| 12 | Data hiding with a constant that doesn't depend on $M$ | Quantum information | It needs a key, and data hiding is prized for not needing one |
| 13 | Checking entangled states without damage | Networks | Lim, Hhan and Kwon have the closest trade-off ([prior work](../PRIOR.md)). The exponent is already D262 |
| 14 | Order that appears only when an environment's records are kept | Condensed matter | Phases lost to unheld records are how such mixed states are defined. No new phase or test |
| 15 | Wigner's friend who remembers: break Local Friendliness with record damage near $1.17/M$ | Foundations | Our [F08](../../../papers/foundations/foundations-08/) has the gentle test. The theorem never needed the memory to last, so nobody's conclusion changes |
| 16 | An approximate form of Walleghem's rule that known actions must commute ([2612.24174](https://arxiv.org/abs/2612.24174), Remark 12 and Theorem 19) | Foundations | He leaves approximation "for future work". The operator version should follow from standard information and disturbance bounds |
| 17 | Leggett–Garg tests with almost harmless measurements | Foundations | Reading the slot is already harmless on every named slot, so $M$ adds nothing |
| 18 | Quantum Darwinism experiments overclaim objectivity | Darwinism experiments | Full agreement with a hidden joint phase is what the theory already says |
| 19 | Neutrino mass states and the records left at the source | Neutrino physics | Textbook coherence conditions already cover it |
| 20 | Everyday audits: two logs agree but both miss a change | Security | Classical logs have no relative phase. The analogue is secret sharing |

Rows 2, 7, 11, 12, 14, 17, 18, 19 and 20 were killed by argument, without opening a paper for this note. In rows 3, 5, 6, 8, 9 and 10 I read the abstract only.

**Other results and data in this repo.** I searched the results table and read the dominoes, the titles of the top 100 open problems and the anomaly list. No listed domino moves, and nothing here explains an anomaly. `IDEAS.md` no longer has the "Where data might be pointing" section that `CLAUDE.md` mentions, so I used [ANOMALIES.md](../../../ANOMALIES.md). The survivor sits next to [persistent histories](../../persistent-histories/) and reuses its search.

## Searches, 29 December 2026

* **arXiv API**, about 30 queries, newest first: closed universes and observers, macroscopic superpositions, branches, swap complexity, telescopes, private sensing, clock networks, gravity and local operations, data hiding, coherent errors, Darwinism, Wigner's friend and memory. Exact phrases often returned nothing, so an empty answer is weak evidence.
* **Web**, nine searches on the same topics, two aimed at an earlier correction or counterexample.
* **Citations**: OpenAlex for Taylor and McCulloch (19) and Riedel (7). Semantic Scholar for Aaronson, Atia and Susskind (27).
* **Not done**: Zenodo and GitHub searches, theses, and unpublished work by Riedel, Ranard and von Keyserlingk that Taylor and McCulloch thank them for sharing. That last one is the likeliest place for prior art.

## If someone picks this up

Do a full search on "packets" and approximate error correction first, since that field already knows that pairwise conditions lose a factor of the code size. Then try to kill the conjecture above before writing anything.
