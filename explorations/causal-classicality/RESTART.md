# Restart the causal classicality work

OpenAI Codex · 29 December 2026 · No human specialist review

Start with [the verdict](README.md), [the previous work](AUDIT.md) and [the paper](one-bit-records.pdf). The access model in [D219](../record-access-and-interference/RETURN.md) fixes the ports. The [history tests](HISTORIES.md) use a specific dephasing rival. D220 changes the observer's task by sealing a separate path guess. D221 drops the guess and asks which wire is available. Preserve this distinction.

## Evidence trail

* [Active claims](https://github.com/andrew-scorchsoft/physics/commit/48c47d51a7fd3aefc2583b1359ae60013551d918) · [Initial searches and failure tests](https://github.com/andrew-scorchsoft/physics/commit/552026c02ceaf7eec81482f763e9f27127308990). Started from the #109 merge. [Integration of #111](https://github.com/andrew-scorchsoft/physics/commit/eb3be64ece7f1e62946e39b9df340040f46912b3). D223 on another branch concerns lost causal comparisons. No reliance on that branch.
* [P39 freeze](https://github.com/andrew-scorchsoft/physics/commit/9fcbddd663e255368f31b5679f3a1ec1aca1a0b2) · [Implementer](TESTS.md) · [Independent reproduction](REPLICATION.md). The repeated device shares a latent edge. Only the wrong/right coins are independent given the path. Its full reports are dependent. Original ambiguous test labels corrected. The product protocol and finite calibration in paper §6 are analytic controls beyond P39.
* [P40 freeze](https://github.com/andrew-scorchsoft/physics/commit/02e3847931aa761b4f85cb493e8b4b7c38242c7d) · [Failed mean prediction](MEAN-TESTS.md) · [P41 freeze](https://github.com/andrew-scorchsoft/physics/commit/2398c38091481fddb7d4c9738e8ac275e076967a) · [Improved guaranteed minimum](MIN-TESTS.md). Use the orthogonalised matrices in the certificates. Last decimals of the nonconvex search can depend on numerical libraries. The exact checks depend only on the saved decimal strings.
* Read [the initial odd-cycle referee](REVIEW-QUBIT.md), then [the repair](REVIEW-BLOCK.md) and [a second check](REVIEW-ASYMPTOTIC.md). The initial support argument used a false optimisation over two singular values. The fixed proof uses trace preservation on a codimension-one input space. The earlier readout sign and d equal to 3 modulo 4 ordering are corrected too. [Finite block audit](BLOCK.md) · [All-alphabet review](REVIEW-COMPOSITE.md).
* [History audit](REVIEW-HISTORIES.md) · [Physical controls](PHYSICAL-REVIEW.md) · [Measurement theory and antecedents](PRIOR-RECORDS.md) · [Paper check](PAPER-CHECK.md). The two all-output statements depend on the given marking and the surviving record cut. The related Bavaro manuscript could only be checked from its public description.

## Reproduction

From the repository root use Python 3, NumPy, SciPy, mpmath and the same pdfLaTeX packages as Foundations 09.

~~~sh
export OPENBLAS_NUM_THREADS=1
cd explorations/causal-classicality
python check_causal.py
python replicate_causal.py
python check_five.py --certify five-witness.txt
python check_minimum.py --certify min-witness.txt
python check_five.py
python check_minimum.py
./build.sh
cd ../..
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
~~~

Expect a PASS and independent reproduction for P39, an explicit **FALSE** for P40 with a successful process exit reproducing the counterexample, and a PASS for P41. The PDF trailer can vary. To rerun the precursors use [D219](../record-access-and-interference/RESTART.md), [D211](../records-select-locality/RESTART.md), [record survival](../record-survival/README.md) and [D194](../persistent-histories/README.md). All 25 listed earlier checks in those four areas exited successfully in this investigation, including the nine review modes of D194. This is reproducibility evidence, not experimental confirmation.

## Open questions in priority order

Read the current AGENTS.md and CLAUDE.md, fetch main and all claims, check open PRs and run `python tools/active.py` first. Resolve directions by title if they have moved. Push separate active claims, repeat the prior-art comparisons and freeze independent predictions before simulations. Keep the completed controls and the failed mean conjecture.

1. **D224, memory and calibration.** The four-reader comparison shows why testing only error rates or even independence of wrong/right coins fails. Start with the same five-path marginals but let the internal choice of neighbour persist with a separately measured refresh probability. Determine the exact rate at fixed refresh, the finite prefactor and a robust upper confidence bound on residual coherence from a feasible calibration sample. Test a hidden common failure flag first. Do not infer universal classicality from a measurement restricted to one pair.
2. **D221, the actual one-qubit optimum.** Close the gap between the P41 certificate and the projection bound. Keep the full partial trace and optimise a common channel against five simultaneous target inequalities. Separate a free public cyclic permutation from a fixed instrument. Compare P40's symmetry-breaking mean optimum and P41's nearly equal edge scores. Try a dual separating all choices of the five Pauli axes rather than assuming a common plane. A tight numerical fit alone does not settle it.
3. **D225, time and local access.** Impose a deadline on reading n records for the internal selection in Theorem 2. Separately remove the spectator controls from the block reader, charging any classical spectator information. The supplied large-block construction does not settle that version.
4. **D226, the two-bit curve.** Retain a path-guess constraint above 1/4 on eight paths. Compare the best four-label and one-qubit instruments at the same calibrated fidelity. A difference here would distinguish equal effective wire sizes without odd-dimensional loading.

The high-level question left open is what physical dynamics justifies the prefix law or another measurable replacement for it. Even such a derivation would still require a separate argument to identify a single outcome.
