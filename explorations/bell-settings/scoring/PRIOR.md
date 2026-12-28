# D110 · Sources for efficient scoring

27 December 2026 · AI-assisted literature check, no specialist review. Each source below was opened at the stated place unless marked otherwise. The searches were shorter than a full priority search. A separate agent should repeat them before anything here is called new.

## Sources used in the proofs

* **L. Bankston, *Hidden Variables for Pauli Measurements*, [arXiv:2212.09933](https://arxiv.org/pdf/2212.09933)** (v4, PDF text extracted). Definition 10 defines $G_w$: Lagrangians containing $w$, adjacent when at distance $n/2$. Proposition 2 states $\log R(G_w)=-n/2$ for its spectral ratio. Definition 15 defines the half-overlap game $Z_{n/2}$. Corollary 2 gives exponential classical decay. Proposition 20 puts outcomes in bijection with sign assignments on a basis. We use Proposition 2 for decoupling inside each block. Our enumeration reproduces $2^{-m}$ for $n=2,4$.
* **H. Zhu, R. Kueng, M. Grassl and D. Gross, *The Clifford group fails gracefully to be a unitary 4-design*, [arXiv:1609.08172](https://arxiv.org/abs/1609.08172)** (abstract only). This is the source of the fourth-moment formula quoted in F01 Lemma 4. We did not open the body. Lemma A2 was instead checked by exact enumeration up to 3 qubits.
* **F01** ([conspiracy.tex](../../../papers/foundations/foundations-01/conspiracy.tex)), Lemma 4, Corollary 5, Lemma 6, Theorem 3 and Corollary 7. Our Lemmas A2 and A4 and the assembly in A1 extend these to products of blocks.
* **F04** and [SCORE.md](../scale/SCORE.md) supply the transcript formula, the score $T_r$, the Laplace mixture and the upper bounds per block.
* **S. Zhang, S. Glancy and E. Knill, [arXiv:1108.2468](https://arxiv.org/pdf/1108.2468)** (already cited in [FINAL-SEARCH.md](../scale/FINAL-SEARCH.md)). Test supermartingales for the sequential variant A0.

## Hardness of decoding random codes (for B)

* **A. B. Khesin, J. Z. Lu, A. Poremba, A. Ramkumar and V. Vaikuntanathan, *Average-Case Complexity of Quantum Stabilizer Decoding*, [arXiv:2509.20697](https://arxiv.org/abs/2509.20697)** (PDF text extracted).
  * §1, around (1.1) and footnote 1, defines search and decision LPN$(k,n,p)$.
  * It credits Katz, Shin and Smith (J. Cryptol. 23, 2010) with a search-to-decision reduction.
  * It says the best algorithms are BKW's $2^{O(k/\log k)}$ with superpolynomially many samples and Lyubashevsky's $2^{O(k/\log\log k)}$ with slightly more than linearly many. In its words, "there is no sub-exponential algorithm known after many decades of effort in the regime where $n=\Theta(k)$, i.e. at constant rate".
  * §6 reduces LPN at constant rate to decoding random stabiliser codes, and §6.1 defines a symplectic LPN with self-orthogonal encoding matrices.

  This is the closest work. It studies decoding the stabiliser code itself. Our B concerns a different object: scoring a Bell transcript against local models, where the relevant code is the X-part of a random isotropic subspace. Lemma B1 shows that this is an essentially uniform classical parity-check matrix, so standard LPN suffices.
* **V. Lyubashevsky, RANDOM 2005, *The Parity Problem in the Presence of Noise, Decoding Random Linear Codes, and the Subset Sum Problem*.** Only the bibliographic record and secondary descriptions were seen. The parameter statement above is taken from Khesin et al.
* **K. Pietrzak, *Cryptography from Learning Parity with Noise*, SOFSEM 2012, LNCS 7147, 99–114.** Only the record and abstract were seen: LPN resists known quantum algorithms. This supports the remark on quantum referees.
* **Public key from constant-noise LPN.** Secondary sources from our search say that basing public-key encryption on constant-noise LPN has been open since Alekhnovich (FOCS 2003), whose scheme uses noise about $n^{-1/2}$. Yu and Zhang (IACR ePrint 2016/514) treat related questions under stronger assumptions. We could not open those PDFs (403 errors). The abstract of D. Aggarwal et al., *Towards Worst-case Hardness for Low-Noise LPN*, [arXiv:2606.05834](https://arxiv.org/abs/2606.05834), confirms that $n^{-1/2}$ is the regime Alekhnovich's encryption needs. Our private-coin remark in §4.4 rests on this and is labelled as a reason, not a proof.

## Information present but hard to compute (the family B belongs to)

Each was opened at the abstract on 27 December 2026.

* **R. Arnon, Z. Brakerski and T. Vidick, *Computational Entanglement Theory*, [arXiv:2310.02783](https://arxiv.org/abs/2310.02783)** (October 2023). The computational one-shot entanglement cost and distillable entanglement are "fundamentally different from their information-theoretic counterparts". Pseudo-entangled states are built from post-quantum cryptographic assumptions. The abstract does not say which assumptions underlie each gap.
* **A. Gheorghiu and M. J. Hoban, *On estimating the entropy of shallow circuit outputs*, [arXiv:2002.12814](https://arxiv.org/abs/2002.12814)** (v2, August 2024). Estimating the entropy of outputs of log-depth circuits, and of constant-depth circuits with unbounded fan-out, is at least as hard as LWE.
* **A. Gheorghiu, *Pseudoentanglement in constant depth*, [arXiv:2605.31448](https://arxiv.org/abs/2605.31448)** (v2, 1 October 2026). States from 2D-local constant-depth circuits whose entanglement entropy across a cut cannot be estimated in quantum polynomial time, under Dense-Sparse LPN.
* **A. Gollakota and D. Liang, *On the Hardness of PAC-learning Stabilizer States with Noise*, [arXiv:2102.05174](https://arxiv.org/abs/2102.05174)**, Quantum 6, 640 (2022). Learning stabiliser states with noise from classical examples is in general as hard as LPN. This is the closest in technique to Theorem B.

Theorem B is the Bell-evidence member of this family. It bounds the referee of a Bell test, with local models unbounded.

**Bounded devices rather than referees.** Barooti, Gheorghiu, Głuch and Renou, *Nonlocality under Computational Assumptions*, [arXiv:2303.02080](https://arxiv.org/abs/2303.02080): polynomial-time local parties under LWE (opened by the referee, REVIEW.md §7). With Kahanamoku-Meyer et al. and Merkulov–Arnon below, these bound the devices, not the referee.

**Hidden-code verification.** Shepherd and Bremner, [arXiv:0809.0847](https://arxiv.org/abs/0809.0847), and Kahanamoku-Meyer, [arXiv:1912.05547](https://arxiv.org/abs/1912.05547), were opened at the abstract by the referee (REVIEW.md §4), not by us. A private-coin IQP test was later broken by a classical prover recovering the hidden code.

## Coding analogues for A

* **M. Hamada, *Concatenated Quantum Codes Constructible in Polynomial Time: Efficient Decoding and Error Correction*, IEEE Trans. Inf. Theory 54 (2008) 5689–5704, [quant-ph/0610195](https://arxiv.org/abs/quant-ph/0610195)** (abstract and secondary summary). Concatenated CSS codes reach high rates with polynomial-time decoding. A search summary gave the rate as $1-2h(p)$, which we did not verify in the body. This is the coding counterpart of A. The difference is that evidence is additive over blocks, so A needs no outer code. Forney's 1966 concatenated codes are the classical template (not reopened).

## Bell tests, verification and repetition

* **A. Natarajan and T. Vidick, *Robust self-testing of many-qubit states*, [arXiv:1610.03574](https://arxiv.org/abs/1610.03574)** (abstract). This test uses $2n$-bit questions and 2-bit answers and has constant robustness for $n$ EPR pairs. The referee's check is simple, but each round has a constant soundness gap, so evidence per pair is far below $1/2$ bit. It answers a different question (self-testing).
* **G. D. Kahanamoku-Meyer, S. Choi, U. V. Vazirani and N. Y. Yao, *Classically-Verifiable Quantum Advantage from a Computational Bell Test*, [arXiv:2104.00687](https://arxiv.org/abs/2104.00687)**, Nat. Phys. 18, 918 (2022) (search summary). It uses trapdoor claw-free functions to bound a *computationally limited prover*. In B the limit is on the *referee*, while local models stay unbounded.
* **I. Merkulov and R. Arnon, *Computational Bell Inequalities*, [arXiv:2510.08423](https://arxiv.org/abs/2510.08423)** (abstract). Single-prover protocols under computational assumptions. Same contrast as above.
* **I. Dinur and D. Steurer, *Analytical approach to parallel repetition*, [arXiv:1305.1979](https://arxiv.org/abs/1305.1979)** (abstract). For projection games, $\mathrm{val}(G^{\otimes k})\approx\mathrm{val}(G)^k$ up to unquantified losses, including a small-soundness regime. Generic theorems lose a constant factor in the exponent, which would destroy the rate here. Lemma A1 instead loses a constant per block for this specific game family, using contextuality and spectral structure.
* Our brute-force check: two parallel CHSH games have classical value $10/16>9/16$. A secondary search result reported the analogous failure of multiplicativity for CHSH expressions; we did not open that paper.

## What we searched and what we did not find

Queries covered: efficient verification or scoring of Bell evidence; statistical–computational gaps in nonlocality; LPN and syndrome decoding at constant rate; trapdoors for constant-noise LPN; parallel repetition of pseudo-telepathy and Pauli or stabiliser games; tensorised fourth moments, or hypercontractivity, for product stabiliser ensembles and classical shadows; concatenated quantum codes. Sources were arXiv, IACR ePrint (mostly blocked), ECCC (unavailable during the search) and the general web.

We found no earlier example of:
1. a reduction from LPN to scoring a Bell transcript against local models, although B is an expected member of the family above;
2. a product (block) version of F01 Lemma 4 or of the half-overlap game bound;
3. the observation that logarithmic blocks keep the F04 leading rate with efficient scoring.

Item 3 is close to standard thinking in coding and test-supermartingale practice, and the sequential version A0 is routine. Hardness of evaluating local polytope membership is a classical topic (Pitowsky; Avis et al.). We did not reopen those sources. It concerns worst-case membership for a given distribution, not average-case scoring of samples.

**Not covered.** No full citation graph, no Zenodo or GitHub search, no check of the last four weeks beyond general web results, and several cryptography PDFs could not be opened.
