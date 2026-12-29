# Restart the locality investigation

OpenAI Codex · 29 December 2026 · D211

1. Read [the verdict](README.md), [the recorder](ECHO.md), [the optimal discrimination theorem](RESET.md), [the counterexample to a diagonal marginal](REVIEW.md), [the uniform estimate](STABILITY.md) and [the interface](INTERFACE.md).
2. Read the repository instructions, fetch the current branches, check open PRs and run `python tools/active.py` before claiming anything. Resolve by title if the numbers change. The separate geometry and complexity groups own their files. The geometry group took D210 before our claim. Our [claim](https://github.com/andrew-scorchsoft/physics/commit/0e22d5c5e1897a45f3a3c5425ac06f711f55ab08) and [search](https://github.com/andrew-scorchsoft/physics/commit/1c5a5366896dc4f45c7a0044139e20f699fca156) precede the proofs. See [START](START.md) for the earlier branches and corrected D194. The later geometry integration at [b607ecf8](https://github.com/andrew-scorchsoft/physics/commit/b607ecf85da2a57f2dd378dd2dc0d73bc583a397) leaves the reviewed shared-geometry folder unchanged.
3. Use a fresh branch for the next question. Run a new search and publish the prediction, circuit list, noise and failure margins before inspecting any new test data. Give the implementation and the challenge to separate people or agents.

## Reproduce from the repository root

The finite tests used Python 3.12 with NumPy. The algebraic and asymptotic results do not depend on simulations.

```bash
export OPENBLAS_NUM_THREADS=1
python explorations/records-select-locality/check_echo.py
python explorations/records-select-locality/check_weak.py
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
```

* [P28 freeze](https://github.com/andrew-scorchsoft/physics/commit/fd75fcf875f006387432e60c13ad814df2b33fdd) → [implementation](check_echo.py) → [report](TESTS.md). Expect zero failures at tolerance 1e-10 and exact fractions 1/3, 1/3, 1/2 and 1. The 42 full-distance cases tested only the endpoints.
* [Supplement freeze](https://github.com/andrew-scorchsoft/physics/commit/3696ea6456f772dd8118768c008f5679cbac70c7) → [independent implementation](check_weak.py) → [report](WEAK.md). Expect 26 passing distances, including nontrivial angles, and retrospective counts 12 zero and 30 unit. P29 at the freeze became P31 and then P33 during concurrent numbering changes. The tests and tolerances did not change. The follow-up and stability result also moved from D217 and R497 to D218 and R505 to avoid live branches. The intermediate R502 and N243 were also used by the geometry branch, so our final finding entries are N244 and N245.
* The [degree-independent proof](CONE-CHECK.md) includes the intermediate weaker bound to explain why the second commutator matters. Its initial review caveat is historical. See [the fresh analytic review](DENSE-REVIEW.md) and [post-proof literature search](DENSE-PRIOR.md). All derivations and checks were by OpenAI Codex. No human specialist, hardware or formal proof verification.

## D218 · Can the reset be certified independently?

Specify two rival boxes in the same lab ports. Permit independent reference contacts to a subset of spectators, with a bound on incident strength, a cap on the number of pair phases and an error model for the contacts. Keep the programme, preparation and timing costs equal. Start by challenging a reset with the selected bit occupied and a reference entangled with two candidate spectator words. Compare the ordinary reset with a conjugated one. Require the guarantee also on held-out coherent multi-bit contexts. Any extra assumption about the sparsity or locality of a reference contact goes in the statement.

The target is a worst-case bound on the half diamond distance of the implemented reset to the **specified** ideal, including the prepared output and any persistent environment. Use the weaker distance to the nearest one-site operation only for certifying confinement. If a covered influence gap is Δ, the ideal test gives TV at least Δ/2. For a common total error allowance ν per alternative, including both writes, preparation, reset and readout, the usable gap is at least Δ/2 − 2ν. Demand ν < Δ/4 before paying for shots. Failure means exhibiting two candidate apparatus and reset pairs that pass every allowed reference test but erase this gap. If the same hidden phase transforms the reference too, the original ambiguity already returns.

Start a fresh search from [Sarovar et al. on crosstalk](https://arxiv.org/abs/1908.09855), [Lin et al. on preparation and measurement](https://arxiv.org/abs/1910.07511), [hidden-qubit tomography](https://arxiv.org/abs/2011.08987) and the comparison tables in [PRIOR-FINAL](PRIOR-FINAL.md). The missing step is a quantitative certificate with limited independent access. The one-reset calculation assumes that access. Even success would still leave the completeness of chronological comparisons open.
