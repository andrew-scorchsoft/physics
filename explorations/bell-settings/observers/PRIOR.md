# Has anyone already shown what an observer must pay?

D120 and D122 · Literature search, 27 December 2026 · AI-assisted, no specialist review.

This extends the three searches already in [counts](../counts/): [physics](../counts/PRIOR.md), [probability](../counts/PRIOR-MATH.md) and [final check](../counts/FINAL-SEARCH.md). It does not repeat them. Every paper linked here was opened and the quoted part read, unless the text says otherwise. Notes marked **Our remark** are quick deductions by the searcher. Nobody has checked them.

## Short answer

| Claim | Verdict | What is already published |
|---|---|---|
| **R1** Bob needs blocks of a fixed fraction | No earlier example found of the Bell statement. **"Device-independent" is the wrong word**, and two very recent papers have the same kind of theorem for other tasks | A lower bound on measurement entanglement depth as a fraction of the batch (Jiang, December 2026). A proof that no black-box test can certify an entangled measurement (Bierhorst, 2026) |
| **R2** Partial transpose makes sums nearly jointly measurable | **The core is KNOWN.** The two-block case is a published lemma. The spin version with many blocks and a Bell conclusion was not found | Becker, Datta, Lami and Rouzé, Lemma 16. Miao, Theorem 2 |
| **R3** Error rate per pair above $n^{-1/2}$ kills all evidence | No earlier example found. It is close to a corollary of Foundations 05. **False for pure dephasing** | Poh et al. for parity. The metrology literature for the split between noise types |
| **R4** $n^{1/2}$ against $n^{1/4}$ | The $n^{1/2}$ half **follows from a known theorem**, the algebra of fluctuations. The contrast was not found stated | Goderis, Verbeure and Vets, as reviewed by Benatti et al., (20)–(21). Chen, Chen and Yuan, (15) |
| **R5** A finite critical multiple | No earlier example found. The fixed-Planck-constant version is **KNOWN** and does not settle it | Carmeli, Heinonen and Toigo, and Werner, for blurred position and momentum. Wolf, Pérez-García and Fernández for CHSH |

## R1. Certifying a measurement that joins a fixed fraction of the pairs

**Closest result on size.** [Jiang, *How Many Copies Must a Quantum Work Meter Entangle?*, Zenodo, 13 December 2026](https://zenodo.org/records/25137730), p. 1–2, (2)–(4) and supplement S2.
* It gives each outcome of a joint measurement on $k$ copies the entanglement depth of its normalised effect. This is exactly the notion R1 needs.
* The setting is a work measurement on $k$ copies of an unknown qubit that must obey two exact thermodynamic identities. At the smallest possible batch, the depth is at least about $k/\sqrt2$, see (3). If the depth is at most $b$, the batch must grow as $\max(\sqrt R,R/b)$, see (4).
* It uses positivity under partial transposition across every cut to get the separable bound, and allows the partition to vary between terms.
* It has no Bell test, no noise scale and no trusted second party. It is a preprint a fortnight old, written with AI help. It means we cannot say that a macroscopic lower bound on the entanglement depth of a measurement has no precedent.

**A theorem against the wording.** [Bierhorst, *Intractability of Witnessing an Entangled Measurement Device Independently*, arXiv:2602.15199](https://arxiv.org/abs/2602.15199) (its search listing gives Phys. Rev. A 114, L050404, which we did not open).
* The Proposition on p. 4 adapts a protocol by Vaidman. Any chosen projective measurement on two qubits can be replaced by separate computational-basis measurements, by moving the entanglement into the shared state. He says this extends to several parties and to general measurements. The conclusion is that some trusted assumption, such as independent sources or bounded dimension, is "indispensable".
* So R1 must not be sold as device-independent. If Bob's lab may hold any state, the joint part of his measurement can be moved into that state. R1 needs the source trusted to be $n$ Bell pairs arriving one per site, plus a trusted description of Alice's counter and trusted block labels on Bob's side. An honest name is *certification with a trusted source and a trusted counter*.

**Earlier certification of entangled measurements.** All treat a pair or a few systems, not a growing number.
* [Vértesi and Navascués, arXiv:1101.5361](https://arxiv.org/abs/1101.5361): witnesses when the Hilbert space dimension is known.
* [Rabelo et al., arXiv:1105.3138](https://arxiv.org/abs/1105.3138): CHSH after entanglement swapping. This is the claim Bierhorst reinterprets.
* [Bancal, Navascués et al., arXiv:1307.7053](https://arxiv.org/abs/1307.7053), [Renou, Kaniewski and Brunner, arXiv:1807.04956](https://arxiv.org/abs/1807.04956) and [Bierhorst and Prakash, arXiv:2301.12081](https://arxiv.org/abs/2301.12081): numerical bounds, independent sources and bipartite-only resources.
* [Sarkar, arXiv:2502.06986](https://arxiv.org/abs/2502.06986): witnesses for any entangled measurement with trusted states, and a one-sided version in networks.

**Fixed blocks for other tasks.**
* [Miao, arXiv:2611.14695](https://arxiv.org/abs/2611.14695), Proposition 2 (block criterion): with coherent operations inside disjoint blocks and classical communication between them, a certain projection is possible if and only if one block contains a whole path between two sites. Its companion [arXiv:2611.14295](https://arxiv.org/abs/2611.14295) shows a separable record whose long-range bit needs entangled effects. Both date from 10 November 2026. Neither has a Bell test. The companion leaves open how the advantage depends on the number of probes measured coherently.
* [Chen, Li and Liu, arXiv:2402.16353](https://arxiv.org/abs/2402.16353): tomography with joint measurements on $t$ copies costs $\Theta(d^3/(\sqrt t\,\epsilon^2))$ for $t\le d^2$ and small error. [Wadhwa and Chen, arXiv:2604.07460](https://arxiv.org/abs/2604.07460) do the same for testing, with $t$ of order $d^2$ needed at high precision. In both, the block that suffices depends on dimension and not on the total number of copies. R1 is a different regime, where any vanishing fraction fails.
* [Gill and Massar, arXiv:quant-ph/9902063](https://arxiv.org/abs/quant-ph/9902063), Theorems II and III: separable measurements on many copies of a mixed qubit obey an information bound that collective ones break. Bob's reduced task is of this kind.
* [Korsbakken et al., arXiv:quant-ph/0611121](https://arxiv.org/abs/quant-ph/0611121) measure the size of a superposition by how many particles must be measured to tell its branches apart. It sizes states, not measurements.

**Collective measurements in Bell tests.** [Liang and Doherty, arXiv:quant-ph/0604045](https://arxiv.org/abs/quant-ph/0604045) show that joint measurement of several copies can raise a Bell violation. [Barizien, Brunner, Donnadieu and Sekatski, arXiv:2612.24527](https://arxiv.org/abs/2612.24527) and [Zhang, Wang and Chen, arXiv:2612.26335](https://arxiv.org/abs/2612.26335), both from December 2026, show that distillable states violate a Bell inequality on many copies. They study what joint measurements can do. They do not bound the block size needed. Entanglement depth in [Baccari et al., arXiv:1802.09516](https://arxiv.org/abs/1802.09516) belongs to a state shared between many parties.

**What remains.** The Bell setting with Alice's noise at $n^{1/4}$, the statement that any block of size $o(n)$ gives a single local model for all questions, and a matching construction at a fixed fraction. Credit Jiang for depth as a fraction. Drop "device-independent".

## R2. The partial transpose trick

**This is mostly known. Do not present it as our idea.**

* [Simon, arXiv:quant-ph/9909044](https://arxiv.org/abs/quant-ph/9909044), (1): transposition reverses momentum in the Wigner function. For two modes, $x_1+x_2$ and $p_1+p_2$ become $x_1+x_2$ and $p_1-p_2$, which commute.
* [Becker, Datta, Lami and Rouzé, arXiv:1912.06129](https://arxiv.org/abs/1912.06129), Lemma 16, (65)–(66): mixing any two states on a 50:50 beam splitter gives a mode whose Wigner function is nonnegative. They say the mathematics was already known and cite Folland, Proposition 1.99, among others (we did not open those). In our words, for a product of two equal blocks, the sharp sums of position and of momentum have a genuine joint distribution with no added noise. They use it to treat the quantum central limit theorem as a classical one. **This is the two-block case of R2.**
* [Miao, arXiv:2611.14295](https://arxiv.org/abs/2611.14295), Theorem 2, (12)–(14): averages an effect over partial transposes on *all* subsets of the probes. The average stays bounded, the score on real product states is unchanged, and every Pauli product containing a $Y$ drops out. What is left has a classical description. This is the many-block version of the same device, for real product states and a guessing task. The bound covers every measurement with positive partial transpose across all cuts.
* [Jiang](https://zenodo.org/records/25137730), p. 2, uses the transpose at a single site in the same way.
* [Horodecki and Murta, arXiv:1407.6999](https://arxiv.org/abs/1407.6999), Theorem 1: moves a partial transpose on to a Bell operator to bound violations. There the cut separates Alice from Bob. In R2 the cuts are inside one lab.
* [Kang, Jeon and Oh, arXiv:2607.19017](https://arxiv.org/abs/2607.19017) show that measurements with positive partial transpose cannot supply an exponential learning advantage, including on $\rho\otimes\rho^*$. [Patra et al., arXiv:2504.04723](https://arxiv.org/abs/2504.04723), Theorem 1, show that three spin components are jointly measurable on a spin and its flipped copy, though not on two equal copies. This is the finite-dimensional cousin of the sign flip.

**The general notion** is compatibility relative to a set of states: [Heinosaari, Miyadera and Takakura, arXiv:2105.08320](https://arxiv.org/abs/2105.08320), Definition 1. A warning from that paper: they note just after the definition that simulation on a set extends to its affine hull. Product states span all states affinely. So exact joint measurability on product states by *one parent measurement* gives nothing beyond ordinary joint measurability. R2 escapes only because the parent object is not a positive operator. It is positive on states with positive partial transpose. Write it that way. [Carmeli et al., arXiv:1605.07551](https://arxiv.org/abs/1605.07551) study a different multi-copy question, where the target observables act on one copy. [Sudo et al., arXiv:2612.34682](https://arxiv.org/abs/2612.34682) (21 December 2026) quantify the notion for single qubits only.

**Our remark.** Two exactly equal blocks can cancel completely in the plain position and momentum picture. This matters for R4, where one commutator dominates: there the largest block may need more than half the weight, not just some fraction. For Bell pairs the block commutators are random vectors, so the cancellation is only partial. Test any claim of the form "some fraction works" against two equal blocks.

**What remains.** The spin version, the size of the leftover commutator for random block spins, and the step to a local model for every question at once.

## R3. A fixed error rate on each pair

* [Poh et al., arXiv:1704.00969](https://arxiv.org/abs/1704.00969), Appendix A: for parity of the counts, a source of visibility $V$ allows a violation only up to some $n_c(V)$. With the $V^n$ factor of that strategy the tolerable error falls as $1/n$. R3 is stronger. It covers every use of the counts and finds the larger scale $n^{-1/2}$.
* [Gallego and Dakić, arXiv:2104.03988](https://arxiv.org/abs/2104.03988), "Robustness", (13)–(14) and Appendix C: for their correlated states, independent noise on every particle only widens the readout, and the violation can survive a constant rate when both sides count to a precision of order $\sqrt n$. So R3 is a fact about Bell pairs, not about counting. State this limit beside the result.
* [López-Incera, Sekatski and Dür, arXiv:1805.09868](https://arxiv.org/abs/1805.09868), conclusion and §4: for local noise the effective size of a macroscopic state is at most of order $1/p$. The exception is noise along one axis, such as dephasing, which keeps the quadratic scaling. [Brask, Chaves and Kołodyński, arXiv:1411.0716](https://arxiv.org/abs/1411.0716) discuss the same exception, called transversal noise, in magnetometry. **This is the same split that [ERRORS](ERRORS.md) finds**, where a perfect counter still sees a violation at any fixed dephasing rate below one. So R3 must not say "depolarising or dephasing" for a perfect counter. Cite this literature for the split.
* [Sekatski, Gisin and Sangouard, arXiv:1402.2542](https://arxiv.org/abs/1402.2542), (8)–(13): noise on the state and imprecision of the detector are two descriptions of one channel when they are generated by the same observable.

**Our remark.** Replacing a fraction $p$ of Alice's answers by coins adds a variance of order $np$ to her count. Setting $np\sim(n^{1/4})^2$ gives $p\sim n^{-1/2}$ at once. The threshold is therefore what Foundations 05 predicts. The new content is that whole-number counts and parity do not help, and that the bound holds for any Bob.

**What remains.** The theorem for a perfect counter with arbitrary Bob, the product rule for two axes, and the converse. We found no earlier example.

## R4. Partial entanglement tolerates more count noise

* The algebra of fluctuations is due to Goderis, Verbeure and Vets. We read it through [Benatti, Carollo and Floreanini's review, arXiv:1708.02752](https://arxiv.org/abs/1708.02752), §2, (14)–(22), and did not open the original. Sums divided by $\sqrt n$ converge to bosonic operators. Their commutator is the *mean* commutator in the reference state, $\sigma_{\mu\nu}=-i\,\omega([x_\mu,x_\nu])$, by (21).
* A half of a maximally entangled pair is in the maximally mixed state. Every mean commutator is then zero, so the limit is classical. For a partially entangled pair some mean commutator is not zero, so genuine quadratures survive and Alice can afford noise of order $\sqrt n$. **That half of R4 follows from this theorem** plus a known Bell violation for the limiting state.
* [Narnhofer and Thirring, arXiv:math-ph/0210059](https://arxiv.org/abs/math-ph/0210059), §2, already apply the algebra to entanglement between two atomic clouds, with polarised spins supplying the non-zero commutator.
* [Cavalcanti et al., arXiv:1012.1916](https://arxiv.org/abs/1012.1916) obtain violations by combining homodyne detection with photon counting, including from two-mode squeezed states. This is the sort of limiting Bell test needed.
* [Chen, Chen and Yuan, arXiv:2109.05807](https://arxiv.org/abs/2109.05807), (15) and §IV: for measurements on $p$ copies at a time, their incompatibility measure per copy tends to half the modulus of the mean commutator $\operatorname{Tr}(\rho[L_j,L_k])$ as $p\to\infty$ (in their rescaled parameters). For one copy it depends on the full commutator. This is the estimation version of the same contrast. A zero mean leaves only a fluctuation of relative size $p^{-1/2}$, which is where $n^{1/4}$ comes from.
* [Navascués and Wunderlich, arXiv:0907.0372](https://arxiv.org/abs/0907.0372), p. 3–4: two counters of precision $\sqrt n$ always give a local model for independent pairs. R4 does not conflict, because Bob is unrestricted there.
* [Méthot and Scarani, arXiv:quant-ph/0601210](https://arxiv.org/abs/quant-ph/0601210) review many cases where less entangled states are more nonlocal. "Less entanglement tolerates more noise" is therefore an expected kind of anomaly. Do not present the surprise as ours.

**What remains.** The rule "threshold is the square root of the typical commutator" as one statement with proofs in both directions, for any state and additive observable. We found no source that states the $n^{1/2}$ against $n^{1/4}$ contrast. It is a modest step for anyone who knows the fluctuation algebra.

## R5. A finite critical multiple of $n^{1/4}$

* **KNOWN for one Planck constant.** [Carmeli, Heinonen and Toigo, arXiv:quant-ph/0504168](https://arxiv.org/abs/quant-ph/0504168) study when blurred position and momentum have a joint measurement. [Werner, arXiv:quant-ph/0405184](https://arxiv.org/abs/quant-ph/0405184), theorem (12), gives the trade-off with $\hbar$ for any joint measurement, attained by a covariant one. With independent Gaussian blur $s$ on each, a coherent-state measurement works once $s^2\ge\hbar/2$.
* [Heinosaari, Kiukas and Schultz, arXiv:1505.00833](https://arxiv.org/abs/1505.00833), Proposition 2: a Gaussian channel makes all Gaussian observables jointly measurable by a Gaussian parent if and only if $B-iA^T\Omega A\ge0$. [Kiukas et al., arXiv:1704.05734](https://arxiv.org/abs/1704.05734) link this to steering. Both have a fixed commutator.
* [Wolf, Pérez-García and Fernández, arXiv:0905.2998](https://arxiv.org/abs/0905.2998), Proposition 2, (5)–(7): two yes/no measurements are incompatible if and only if they can violate CHSH with *some* state and *some* measurements for Bob. The state is chosen to suit them. It need not be $n$ Bell pairs.
* [Quintino, Vértesi and Brunner, arXiv:1406.6976](https://arxiv.org/abs/1406.6976) and [Uola, Moroder and Gühne, arXiv:1407.2224](https://arxiv.org/abs/1407.2224): incompatible measurements always allow steering. The first also gives evidence that incompatible sets of measurements can fail every Bell test in a large class.
* [Bibak et al., arXiv:2503.15642](https://arxiv.org/abs/2503.15642): coarse phase-space measurements become approximately jointly measurable, with a fixed Planck constant and no Bell test.
* [Guţă and Kahn, arXiv:quant-ph/0512075](https://arxiv.org/abs/quant-ph/0512075) and [Kahn and Guţă, arXiv:0804.3876](https://arxiv.org/abs/0804.3876) give the Gaussian limit of many copies near a fixed state. The second assumes different eigenvalues, so it leaves out the maximally mixed state that matters here.

**Our remark.** In the limit the effective Planck constant is the random spin length divided by $\sqrt n$, which has a Gaussian-type tail and no upper bound. So at every finite multiple $c$, some sectors stay incompatible. The weight beyond the threshold $2c^2$ falls as $e^{-8c^4}$ up to powers of $c$, which matches the envelope in [BLIND](../counts/BLIND.md). Known theorems then suggest three separate things:
1. Exact joint measurability never holds at finite $c$.
2. Steering should survive at every finite $c$, since Bob can learn the sector.
3. CHSH may still die at a finite $c$, because Alice's yes/no rule cannot depend on the sector and the other sectors cost her. That would be a real gap between steering and two-setting Bell tests.

Settle point 2 before writing R5 as "the quantum signal ends". Say clearly whether "two-setting" limits Alice, Bob or both, and whether answers are yes/no.

**What remains.** Existence and value of the critical multiple. No source we opened treats a random Planck constant in a Bell or compatibility problem.

## Coarse-graining papers checked for all five

* [Gallego and Dakić, 2021](https://arxiv.org/abs/2104.03988), (1)–(3): define a critical exponent for counting on *both* sides. They say that for independent pairs it is at most $1/2$ and might be zero. All fourteen citing works listed by OpenAlex were screened by title. The relevant ones are [their 2024 paper, arXiv:2409.03001](https://arxiv.org/abs/2409.03001), §VI, which asks about scales *above* $\sqrt n$, and [Gisti, Gallego and Dakić, arXiv:2502.15339](https://arxiv.org/abs/2502.15339) on robust entanglement. None covers one-sided counting, blocks or $n^{1/4}$.
* [Kofler and Brukner, arXiv:quant-ph/0609079](https://arxiv.org/abs/quant-ph/0609079): slots much wider than $\sqrt j$ look classical. [Jeong, Lim and Kim, arXiv:1307.3746](https://arxiv.org/abs/1307.3746): blurring the choice of axis matters as well as blurring the outcome.
* [Raeisi, Sekatski and Simon, arXiv:1108.2065](https://arxiv.org/abs/1108.2065): an entangled and a separable amplifier become indistinguishable at a fixed photon-number blur. [Wang et al., arXiv:1307.0732](https://arxiv.org/abs/1307.0732) and [Sekatski, Gisin and Sangouard](https://arxiv.org/abs/1402.2542) turn this into a general trade-off. We screened the titles of all 52 works listed as citing the latter.
* [Fröwis, Sekatski and Dür, arXiv:1509.03334](https://arxiv.org/abs/1509.03334), (5) and the text after it: Gaussian blur $\Delta$ on a collective spin. Showing Fisher information of order $N^x$ directly needs $\Delta\lesssim N^{1-x/2}$, and an extra squeezing step before the readout avoids this. **That escape route is relevant here.** Alice in our experiments may only rotate and count. If she could squeeze first, the threshold would change.
* [Fröwis et al., arXiv:1706.06173](https://arxiv.org/abs/1706.06173), (69) and nearby: the review credits Mermin and Peres with the point that larger singlets need finer angles and finer resolution. [Skotiniotis, Dür and Sekatski, arXiv:1705.07053](https://arxiv.org/abs/1705.07053) count the size of the reference frame as a cost, which our list of costs does not include.
* [Schmied et al., arXiv:1604.06419](https://arxiv.org/abs/1604.06419) and [Xu et al., arXiv:2608.24981](https://arxiv.org/abs/2608.24981) test Bell correlations inside one cloud of atoms. They rely on trusted collective measurements and do not address our setting.

## Coverage and limits

Searched on 27 December 2026: the arXiv interface by title and abstract (more than 100 queries, 14 of them limited to 15 October – 31 December 2026), OpenAlex citation lists, the Zenodo and GitHub search interfaces, and the web. Terms included entanglement depth of measurements, producible measurements, separable and PPT measurements, block measurements, incompatibility with restricted states, convolution of Wigner functions, fluctuation algebra, weak commutativity, transversal noise, incompatibility breaking, local asymptotic normality, multi-copy nonlocality and steering.

Limits. The arXiv interface often returns loose matches and misses papers whose abstracts use other words. OpenAlex citation lists lag for late 2026. GitHub returned almost nothing for these terms, and Zenodo's general search was noisy, so a deposit with an unusual title could be missed. Three classical sources are cited here only through later papers: Folland, Goderis–Verbeure–Vets, and the published version of Bierhorst.

## What remains open

* Does any trusted-source version of R1 survive Bierhorst's trick if Bob may add his own entangled ancillas that cross the blocks? If they are allowed, his blocks are not separate.
* For R5, does steering really persist at every finite multiple while CHSH does not?
* In R4, what fraction of the pairs must the largest block hold when one commutator dominates?
* If Alice may squeeze before counting, as Fröwis and co-authors allow, which thresholds move?
