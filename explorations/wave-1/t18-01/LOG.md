# Log for T18-01

## 2026-12-26: reading

Opened the text of these papers:

- Bednorz, Bednorz and Belzig, arXiv:1308.4239v2. Section III: every second-order correlation has a classical Gaussian model. Section IV and Appendix A: if the covariance matrix is strictly positive, every set of third moments has a positive probability too. The exception is a covariance matrix with a zero eigenvalue, and they give a three-qubit GHZ example of it. Table I: fourth order can exclude local hidden variables. They also say that knowing the outcomes are +1 or -1 is really fourth-order information. **No response functions anywhere.**
- Bednorz, Franke and Belzig, arXiv:1108.1305v2 (introduction and the two-level example only). Third-order weak correlations can break a time symmetry. That is a test of an extra assumption (time reversal plus non-invasiveness), not of the existence of a classical model.
- Wang, Chen and Liu, arXiv:2009.10429v2, and Shen et al., arXiv:2302.13530v1 (abstract and main argument). They separate a quantum target from "classical noise" using commutators. Their classical noise is a signal that doesn't react to the probe. A classical system that does react is not excluded, which is exactly our case.
- Green and Porto, arXiv:2001.09149v1 (abstract and introduction). A three-point claim, under the extra assumptions of long-range correlation and local evolution.
- Børkje, arXiv:1608.01806v2 (abstract and introduction). Sideband asymmetry against a classical model without zero-point motion.

Could not open: Górecki and Pusz, Lett. Math. Phys. 4, 433 (1980): the publisher returned an error, and we have only the abstract as quoted by a search engine. Daniëls, J. Math. Phys. 22, 843 (1981): only its one-sentence abstract, from Crossref.

## 2026-12-26: which data count (fixed before any test)

Times t1 < t2 < ... ; Hermitian Heisenberg operators A_t; sources f_s added as H -> H - sum f_s B_s; hbar = 1.

- order 1: `<A_t>`
- order 2: `<{A,A'}>/2` and the first response of `<A>`
- order 3: the symmetrised triple product, the first response of `<{A,A'}>/2`, and the second response of `<A>`

A classical model is a probability space plus random functions x_t(f) that depend only on f_s with s < t. The randomness is chosen independently of f.

## 2026-12-26: kill test, written before running

Three time steps, a kick after step 1 and a kick after step 2. Unknown: a probability on atoms (x1,x2,x3) on a grid together with response slopes D21, D31, D32 each equal to +M or -M. The 31 equations are the 20 moments up to degree 3 and the 11 causal first responses of means and pair correlations. (Second responses of a mean are free constants, so they can't fail.) All quantum data are exact rationals from qubits and qutrits with genuine unitary time evolution, including a Gibbs state.

- **The claim fails** if some quantum data set with a strictly positive covariance matrix has an exact rational Farkas certificate of infeasibility that persists when the grid is enlarged.
- **The test must first catch planted failures**: (a) a tampered covariance that isn't positive; (b) a qubit measured in a state where one reading has zero spread but takes part in a third moment; (c) the same machinery at fourth order on a Leggett-Garg qubit, which must be infeasible.

Guess before running: (b) kills the word "exactly" in the claim, and everything with positive covariance passes.

## 2026-12-26: kill test result (`scripts/kill_lp.py`)

- Two bugs first. numpy integers inside Fractions overflowed, so every number now passes through plain Python integers. My first Leggett-Garg example used three directions in one plane, which makes the covariance singular; the "infeasible" at order 3 was that known exception, not news. Replaced by three non-coplanar directions.
- All planted failures are caught with exact certificates, including the zero-spread qubit on two grids.
- The same Leggett-Garg qubit is **feasible** at orders 1 to 3 with responses, and **infeasible** once its three fourth moments are added.
- 34 of 34 random or thermal data sets with positive covariance are **feasible**, exactly. Two qubit sets needed a larger bound on the slopes or a better-conditioned solver. Two more had singular covariance and were skipped.
- Verdict: the literal claim ("can be reproduced", no exception) is FALSE because of case (b). With positive spread it survives.

## 2026-12-26: a better question

The linear programme passes so easily that the reason must be simple. It is: the readings under every choice of kicks are all operators on one Hilbert space, so their response functions are just more moments. The claim as written is therefore close to a corollary of 1308.4239, and a noise-driven model has so much freedom that a critic could call it rigged.

Changed course to three sharper questions.

1. Can the classical imitator be honest mechanics, with the source pushing on the same quantity that is read out? Then responses are Poisson brackets and can't be chosen freely.
2. Does the statement about responses survive beyond third order?
3. Can the imitator also conserve energy, have a lowest energy and obey the second law, as a vacuum does?

## 2026-12-26: results of the change of course

- Q1, yes. Explicit polynomial functions on phase space match all three-point functions in all orderings (PROOF.md, Theorem 2). `scripts/mimic.py`: 1,224 exact identities over qubits, qutrits and Gibbs states. Finite kicks integrated with Hamilton's equations agree with exact unitary kicks to 1 part in 500 or better (finite steps and sampled noise).
- Exact criterion for singular covariance: only the third moment can obstruct, never a response.
- Q2, yes for one time order, by a short linear-algebra argument (Theorem 4). The proof stops for separated regions, because a mixed response of two far-apart readings holds no free term.
- Q3, yes for two-point data (Theorem 3). `scripts/passive.py` agrees with quantum thermal and ground states to 1e-13 at 13 times, using brackets on a phase-space grid. Demanding a true Gibbs state, or no work from many copies, kills the imitator. That is the sharp boundary.
- Reproduced from 1308.4239: the GHZ third-moment example, the Mermin-Peres value 6 against 5.196, and the first negative determinant at N = 10 for their inequality (11).
- Second search after the proofs: Campisi, arXiv:2508.12797v3, already has classical passive states as decreasing functions of H. Green and Porto's Appendix B already says strong dissipation softens their folded pole. Neither has our imitator statements.
- Knock-on for T19-38: its text says a test that excludes classical imitations "must use responses, other operator orderings, or" a growing list. Theorem 4 says small-push responses don't help in time order. Challenge filed in `proposals.jsonl`.
