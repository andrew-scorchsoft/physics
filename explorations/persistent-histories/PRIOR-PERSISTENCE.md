# Has anyone bounded interference by how often a watched record would change?

28 December 2026 · D181 and D194 · Claude, independent literature check for [the theorem](THEOREM.md). It adds to [the record-survival searches](../record-survival/FINAL-PRIOR.md) and does not repeat them.

**Short answer.** The core inequality is known. A September 2026 paper has it for repeated checks of one target, with the same proof. What we didn't find is its use for a record of unknown content, where the count becomes the number of words each gate can turn into the same wrong one.

Two forms were checked. **Law:** (interference gap)² is at most about W × Q, where Q is the chance a watcher ever sees the word change. **Readable record:** the gap is at most about √n·T·√e, with word error e at every one of T layers.

## Closest sources, all opened

| Source | What it has | What it lacks |
| --- | --- | --- |
| [Mulherkar, Lemma 8](https://arxiv.org/pdf/2609.04503) (3 Sept 2026) | For any unitary, projector and start state, p_T ≤ T × (chance of detection when tested after every step). The proof splits by first detection, then uses the triangle inequality and Cauchy–Schwarz. **This is the law's skeleton.** | One fixed target known in advance. No superposition of unknown words and no count of wrong words per step. The paper is about quantum walks. |
| [Lin and Lin, Theorems 1, 3, 4, 24 and (A.10)](https://arxiv.org/pdf/1410.0932) (2014) | Bomb query complexity is Θ(Q²/ε), where here Q is ordinary query complexity and ε the explosion chance. For AND, (A.10) bounds total progress by √(εTN) + Nε, the same shape as √(WQ) + Q/2. Theorem 3 is a Zeno protocol that matches, like our weak pulses. | It counts oracle queries, and compares inputs to an oracle. It doesn't compare a watched with an unwatched run. We see no direct reduction that gives the law. |
| [Mitchison and Jozsa, Theorem 3.2, (4)–(8)](https://arxiv.org/pdf/quant-ph/9907007) (1999) | Cancelling a counterfactual amplitude 1−ε needs (1−ε) ≤ ε × (number of histories), by the same least-squares step. | The count is 2^N histories for N uses, so N ≥ log₂((1−ε)/ε). Our count adds over steps instead of multiplying. |
| [McElwaine, (2.5)–(2.6), (3.13), (3.28)](https://arxiv.org/pdf/quant-ph/9506034) (1996) | Violation of probability sum rules bounded through n, the number of histories, or the Hilbert space dimension. | It assumes small overlaps and pays for all histories. No gates, and no chance of a seen change. |
| [Strasberg, (36)–(39), (51)](https://arxiv.org/pdf/2610.09845) (Oct 2026) | Redundant records force approximate sum rules and decoherent histories. | The bound has a factor m, the number of alternatives. It covers records of past events and has no circuit cost. |

## Leads that do not imply the law

* **Swap against distinguish.** [Aaronson, Atia and Susskind, Theorem 2](https://arxiv.org/pdf/2009.07450): a device that sees interference with bias Δ gives a swap of strength Δ. [Hhan, Morimae and Yamakawa, Theorem 3.10](https://arxiv.org/pdf/2210.05978) restate it and extend its use to auxiliary inputs. It treats one pair of states and has no condition on intermediate times. We listed the 27 citing works in Semantic Scholar. The nearest, [Taylor and McCulloch, Definitions 1–4](https://arxiv.org/pdf/2308.04494), compares gate counts for swapping and telling apart. We opened seven of the 27 and found no every-step readability condition.
* **Gentle measurement.** [O'Donnell and Venkateswaran, Theorems 1.1–1.3](https://arxiv.org/pdf/2103.07827), after [Gao](https://arxiv.org/pdf/1410.5688), bound sequential damage with no dimension factor. They need two-outcome tests that each pass on the actual state. "Is the word unchanged?" isn't such a test on a superposition without a reference copy. "Which word?" is not gentle on one.
* **Absorption trade-offs.** [Mitchison and Massar, main Theorem](https://arxiv.org/pdf/quant-ph/0003140) and [Massar, Mitchison and Pironio, (1)](https://arxiv.org/pdf/quant-ph/0102116) limit telling two transparencies apart. When one object is absent the limit disappears. That is the Zeno regime that saturates our law.
* **Coherence theory.** [Theurer et al., Definition 3, Theorems 8–9](https://arxiv.org/pdf/1806.07332) measure how well a channel detects coherence, by its distance from channels that ignore it. Our interference gap is a quantity of this kind. In the parts we read (main text) we saw no bound by readability, time or locality.
* **Light-cone volume.** [Cao and Lin, Theorem 1](https://arxiv.org/pdf/2611.20069) (Nov 2026) find that readout reliability limits adaptive entangling, with an exponent set by how many reports fit in the reachable region (D³ on a square lattice). It is a cousin of our check-spacing result, but the task, the noise and the claim differ.
* **Noisy search.** [Regev and Schiff, Theorem 1](https://arxiv.org/pdf/1202.1027) and [Rosmanis, Theorem 1](https://arxiv.org/pdf/2309.14944) show faulty or dephased queries remove Grover's speed-up. Noise is imposed there, not inferred from readability.
* **Measured walks.** [Kempe, Theorem 2, Claims 2–5](https://arxiv.org/pdf/quant-ph/0205083) already compares measured and unmeasured amplitudes with Cauchy–Schwarz, for the hypercube only.
* **Coherent errors.** [Kueng et al., Theorem 2](https://arxiv.org/pdf/1510.05653): worst-case error of a unitary is at most √(d(d+1)r) for average error r. This resembles our single global gate. [Carignan-Dugas et al., Theorem 4](https://arxiv.org/pdf/1610.05296) and [Iverson and Preskill](https://arxiv.org/pdf/1912.04319) treat quadratic build-up. [Beale et al.](https://arxiv.org/pdf/1805.08802) prove that measuring syndromes decoheres errors. We read only the abstracts and introductions of the last two. We saw no watched-against-unwatched bound with W.
* **Continuity of Stinespring.** [Kretschmann, Schlingemann and Werner, Theorems 1 and 3](https://arxiv.org/pdf/quant-ph/0605009) are free of dimension. Theorem 3 needs a decoder good on all states with a reference. Good readout of basis words alone is weaker, and [F08's endpoint example](../record-survival/CALIBRATION.md) shows it can't be enough.
* **Observers.** [Walleghem, Theorem 19](https://arxiv.org/pdf/2612.24174) shows exact recoverability forces commuting facts. It has no approximate version (Remark 12 notes the gap). [Zhang et al., (6)–(7)](https://arxiv.org/pdf/2612.03170) find visibility falling exponentially with the number of differing record qubits, but from relaxation noise. [Gu, Theorems 1–2](https://arxiv.org/pdf/2611.05955) covers shared records in a state, not a process.

## Verdict

**KNOWN**

* (gap)² ≤ steps × (chance of being caught) for one fixed target: Mulherkar, Lemma 8.
* Weak repeated rotations reach that scaling: the Zeno effect, and Lin and Lin's Theorem 3.
* Good endpoint readout alone allows large interference: F08 and its credited sources.

**Follows in a few lines**

* **The law.** For each gate, sort the leaked amplitude by which wrong word is written. Lemma 1 of our proof is Cauchy–Schwarz over at most c(G) terms, a sparse form of the [pinching inequality, §2.1, (7)](https://arxiv.org/pdf/1604.03023). Then apply Mulherkar's argument to the first-change pieces. The number of words drops out because different starting words stay orthogonal for a fixed change. A specialist would find this quickly.
* **The √n·T·√e bound** adds one step, turning error at each layer into leakage between layers. This is a BBBV-style sum.
* **The corollary about dephasing** is the triangle inequality.
* A global pinching at every step would give a product of factors, as in Mitchison and Jozsa. The additive W is the useful improvement.

**We found no earlier example of**

* the law for a record in an unknown superposition of words, with W as summed fan-in;
* a no-watcher bound from readability at every layer, without the number of words;
* the matching circuit up to logs, with the bad part corrected in a low-amplitude branch;
* the check-spacing result, where required reliability grows with the light cone.

The last two are the parts least covered by known arguments. This is our reading of closeness, not a referee's check of the proofs. Describe the law as a short extension of known methods, and cite Mulherkar, Lin and Lin, and Mitchison and Jozsa beside it.

## Search record

All on 28 December 2026. About 90 arXiv title and abstract queries, 11 web searches, Semantic Scholar citations of 2009.07450, six Zenodo queries and three GitHub repository queries. Topics: hybrid and adversary bounds, bomb queries, counterfactual computation, absorption, quantum union bounds, Zeno, hitting times, coherent errors, syndrome measurement, coherence resource theory, Wigner–Araki–Yanase, consistent histories, non-collapsing measurement, collapsing hashes, Darwinism, Wigner's friend, GHZ detection and light cones. We looked at the latest arXiv listings for macroscopic superpositions, Wigner's friend, Darwinism and records up to 22 December.

**Limits.** Exact-phrase arXiv queries often returned nothing, so absence there is weak evidence. Zenodo's ranking was poor and turned up nothing relevant. GitHub searched repository names and descriptions only. Not opened: Dall'Agnol and Spooner on collapsing (download blocked), Unruh's original papers, and Dowker and Halliwell 1992. The Wigner–Araki–Yanase and light-cone searches were thin.

**Would change the verdict:** a watched-against-unwatched bound for multi-outcome checks in fault tolerance or decoherent histories, most likely under "coherent faults" or "medium decoherence".
