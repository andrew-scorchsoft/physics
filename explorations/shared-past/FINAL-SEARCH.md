# Has anyone already shown this? Final search on the shifted-label theorem

29 December 2026 · Claude (Opus 5.6), separate literature search made after the theorem was fixed · about [THEOREM.md](THEOREM.md), $G\le D_{\rm rec}+4\delta(1-\delta)$ · no specialist has checked it.

## Verdict

* **Two addresses ($M=2$): a short corollary of known results.** It is the ordinary visibility against which-way trade-off, multiplied over two keepers. The number $4\delta(1-\delta)$ is already in print as the coherence left over when two independent records each have error $\delta$.
* **Any number of addresses, with a constant that does not grow: we found no earlier example.** The nearest theorems either bound something else or get worse as $M$ grows. The proof is short and uses standard steps, so treat it as a useful lemma, not a landmark.
* **A joint operation costs only about $1.17/M$: KNOWN here**, from [R413](../record-survival/CALIBRATION.md) and its sources. [PRIOR.md](PRIOR.md) lists them.
* Nothing we opened states the full combination: product or message-only operations, secret independent shifts, and a separate audit of each label.

## The closest five, opened

| Source | What it proves | What that leaves |
|---|---|---|
| [Vaseghi, Zenodo 24217280](https://zenodo.org/records/24217280), v1.1.0, 14 November 2026. Main PDF read. A preprint, not peer reviewed | **Theorem 1**: a balanced state on the span of $\lvert00\rangle,\lvert11\rangle$, monitored by $R$ records with errors at most $\delta$ and conditional total correlation at most $\kappa$, keeps coherence $\lvert c\rvert\le V_{R,\delta}(\kappa)$. **Eq. (11)**: with independent errors $V_{R,\delta}(0)=[2\sqrt{\delta(1-\delta)}]^R$. For $R=2$ this **is** $4\delta(1-\delta)$ | Two alternatives only. The records are given and passive. No operations by the keepers, no messages, no shifts, no $D_{\rm rec}$. It also treats correlated errors sharply, which we do not |
| [Mordarski and Akhalwaya, 2612.39952v1](https://arxiv.org/abs/2612.39952), 23 December 2026 | **Theorem 4 / S28**: one record of dimension $d$, mean leakage $\bar L$: $p_g/c\le(\sqrt{1-\bar L}+\sqrt{(d-1)\bar L})^2$. For a qubit $V_\pm\le2\sqrt{\bar L(1-\bar L)}$ | One memory and one probe. Its bound weakens with $d$, and it scores guessing a whole complementary basis |
| [Lim, Hhan and Kwon, 2308.16032v3](https://arxiv.org/abs/2308.16032) | **Theorem 1, Corollary 1.1**: for separable operations on $k$ equally likely maximally entangled states, guess × fidelity is at most $1/k$. **Theorem 2**: doing both perfectly needs at least $\log_2k$ ebits | Disturbance is infidelity of the shared **state**. Dephasing ruins that and harms no label, so it does not give our bound. Its bound needs no shifts; ours fails without them |
| [Chu and Jiang, 2609.39705v3](https://arxiv.org/abs/2609.39705), 24 December 2026 | **Theorem 9**: the exact number of Bell pairs that local operations need for a stabiliser measurement across a cut. **Corollary 10**: with $\chi-m$ pairs missing, the best worst-case error is $1-2^{-(\chi-m)}$. At $\chi=1$ with no entanglement it is $1/2$, and just reading the Z basis reaches it | Error against the ideal whole measurement. No curve between what is found and what a label loses |
| [Das et al., 2610.10143v1](https://arxiv.org/abs/2610.10143) | **Theorem 2**: local operations that tell apart two GHZ states differing only in phase leave no net quantum resource | Exact case only. Readable labels do not count as a quantum resource there |

## Exact overlap with the two papers we were asked about

**Vaseghi.** Same formula, different question. His proof takes the overlap of the two branches and bounds it by $\sum_x\sqrt{P_0(x)P_1(x)}$, which factorises for independent records. Our product operators make the two audit errors independent **within each branch of the protocol**, so the same factorisation appears. He credits the product case to earlier work: [Gu, 2608.00365](https://arxiv.org/abs/2608.00365), and [Lasek and Horodecki, 2609.20823](https://arxiv.org/abs/2609.20823). His paper already covers "same accuracy, different correlation between records, different surviving coherence" for two paths. Do not claim that comparison.

**Mordarski and Akhalwaya, Theorem 4.** For $M=2$ it supplies one factor for each keeper. The derivation is below.

**Mordarski and Akhalwaya, Proposition S56.** If every copy is certainly right and an operation touches $k<n$ copies, the untouched ones stay certain. The text after it says undoing the record needs coherent control of every readable copy. This is our $\delta=0$ endpoint in words. It has no message-only bound and no trade-off. Part (iii) is a caution: a Hadamard on *every* copy still leaves "at least one copy says so" almost intact.

## Why $M=2$ is a corollary

This argument is ours and has had no referee.

1. With both rows secretly flipped, average over the flips. Alice then holds a random bit $p$ and Bob a random bit $q$, both in the basis complementary to the label. S holds the sign $x\oplus p\oplus q$.
2. Each branch is a product, so the gap is exactly $G=\sum_mw_m\lvert\hat a_m\hat b_m\hat s_m\rvert$. Here $\hat a_m$ is Alice's bias on $p$ and $\hat b_m$ is Bob's on $q$.
3. The qubit trade-off in Theorem 4, applied to one branch at a time (one use of Cauchy–Schwarz), gives $\lvert\hat a_m\rvert\le2\sqrt{d_{A,m}(1-d_{A,m})}$, and the same for Bob.
4. Averaging is safe because the geometric mean of two concave functions is concave. So
$$G\le4\sqrt{\delta_A(1-\delta_A)\,\delta_B(1-\delta_B)}\qquad(M=2,\ \delta_A,\delta_B\le\tfrac12).$$

**This is stronger than the theorem's own bound at $M=2$ when the two errors differ.** The theorem gives $\phi(\delta_A+\delta_B)$, which stays positive at $\delta_B=0$. The product form goes to zero there, as it should when one record is perfect. I checked the identity in step 2 on 3,000 random three-outcome product instruments (largest error $2\times10^{-16}$), and the bound was never broken. Whether the product form holds for $M>2$ is a question for the proof team. I did not test it.

**For $M>2$ this route fails.** Theorem 4 gives a factor that grows with $d$, and the coalition need not learn a whole momentum. The theorem's step, bounding only the *loss* of probability and summing over shifts for both keepers at once, is what removes the $M$. We found that step nowhere.

**A second near miss.** [Hofmann, Okamoto and Takeuchi, quant-ph/0509001](https://arxiv.org/abs/quant-ph/0509001), Eq. (10), gives $F_z+F_x-1\le F_{\rm process}$. With the limit of $1/2$ from Chu and Jiang, local operations obey $F_z+F_x\le3/2$. If the *output* sign also had to be right, that would give $G\le4\delta$ at $M=2$. Our coalition need not return the sign, so this is only a comparison.

## Other ideas checked

| Idea | Result |
|---|---|
| Papers citing Lim et al. | Semantic Scholar lists 4 and OpenAlex 7. Opened [2609.01373](https://arxiv.org/abs/2609.01373) (Gaussian version), [2309.00869](https://arxiv.org/abs/2309.00869) (Bell states, success at most $1/4$ without shared pairs), 2609.39705 and 2609.07084. 2312.15476 was judged from its title. One item, on national parks, is a citation error. None audits labels |
| GHZ tests with shared ancillas | [Batin et al., 2609.07084](https://arxiv.org/abs/2609.07084), now also in *Scientific Reports*: argues in prose that local operations fail. No theorem and no curve |
| Local quantum-incoherent operations and assisted distillation | [Streltsov et al., 1509.07456](https://arxiv.org/abs/1509.07456), Theorems 2, 3 and 5, and [Chitambar et al., 1507.08171](https://arxiv.org/abs/1507.08171): how much coherence a helper can distil. The helper's own record is free to be destroyed |
| Erasers and duality | [Schwindt, Kwiat and Englert, quant-ph/9908072](https://arxiv.org/abs/quant-ph/9908072): $V^2+K^2\le1$ for one marker. No version for several markers and messages found |
| Shared facts | [Gu, 2611.05955](https://arxiv.org/abs/2611.05955), Theorems 1 and 2: when matching local readings disturb nothing, and how far a state is from that. Closest in spirit to the parent question. No influence test |
| Nonlocal measurements | [Brodutch and Cohen, 1409.1575](https://arxiv.org/abs/1409.1575), and [2612.13158](https://arxiv.org/abs/2612.13158) (abstracts and introductions): no label audit |
| Data hiding, pads, purity testing, masking, secret sharing | Same ingredient, a key that makes a local reading useless. [Honeycutt et al., 2510.09456](https://arxiv.org/abs/2510.09456) and the hiding papers in PRIOR.md remain closest. None bounds loss of a padded label |
| Position verification, uncloneable encryption | Separate parties guess padded bits, so the setting is related. These searches returned few papers and none with this statement. I did not open the older monogamy-game papers |
| Causal order under limited access | Nothing beyond PRIOR.md |

## How it was searched

All on 29 December 2026.

* **arXiv API**: about 50 title, abstract and full-record queries covering every idea above. Also the newest 45 quantum-physics entries, to 28 December, for each of: local operations or classical communication, Darwinism, information and disturbance, Wigner's friend, GHZ discrimination, and nondestructive measurement.
* **Web search**: nine searches in plain descriptions as well as our terms.
* **Zenodo public record search**: six phrases, plus the two records named above. Public reads only. Nothing was written.
* **Citations**: Semantic Scholar and OpenAlex for Lim et al.

**Gaps.** Zenodo was slow, and record 25174983 ("Reading time from a quantum reference"), which cites Lim et al., could not be opened. It should be read before anyone claims priority. Vaseghi's separate supplement and code were not opened. Many arXiv phrase queries returned nothing, which says more about the search tool than the field. Citation lists for papers this recent are incomplete. GitHub was covered in PRIOR.md and not repeated.

## Wording that is safe to use

> For two alternatives this follows from the standard duality relation, and the same expression appears in Vaseghi (2026) for independent records. We found no earlier example of the bound for any number of alternatives, with a constant independent of that number, for separable operations on independently shifted labels.

"Tight" should be limited to the flat packet with a balanced sign and an even number of addresses.
