# Reproducing D315

From the repository root, using Python 3.12.16, SymPy 1.14.0 and mpmath 1.3.0 in this run,

```sh
set -e
cd explorations/five-track-audit/g49-subleading/d315
for f in check_*.py
do
    python "$f"
done
```

[Recorded standard output](outputs.txt) includes the 13 D315 checks and the successful predecessor commands. These are algebraic calculations, finite examples and quadrature. They do not run a superstring field theory solver. The four check_claude_*.py scripts were added later by the [Claude audit](CLAUDE-REPORT.md), also need NumPy, and are not in the recorded output.

| Question | Independent calculation |
|---|---|
| Is the projection normalised consistently? | check_theta_tensor reconstructs SWY (3.10) in 81 components. check_poles evaluates the opposite picture numerators, polarisation pair, strip and kernel. |
| Does the saturated combination return the same coefficient? | check_bridge uses angular integration. check_transfer_independent uses derivatives and Newton interpolation. check_final uses the full eight-generator algebra. The two-sample shortcut errs by $8P_1$ in unscaled L. |
| Could a quantum density enter? | check_quantum uses an odd frame and a nonzero contracted defect. check_attack uses direct root operators and a counterexample. check_negative and check_final give two all-bottom kinematic tests and a failed extension beyond the grading. |
| Can the ghost endpoint move? | check_cell uses a determinant and two vertical paths. check_wall uses real boundary sections and different contour windings. check_ghost_reduction reconstructs an earlier D312 rational ghost cell and compares with its independent full determinant in 33 exact coefficients. |
| Are cut and ordinary-order claims bounded? | check_ir tests P79 and the isolated spin products. check_ordinary grades the single-triplet model and verifies 29 extremal cases. check_transfer_independent tests these results in a second order of integration. |

The predecessor sweep also used NumPy 2.3.5 and SciPy 1.17.0. From the repository root,

```sh
set -e
cd explorations/five-track-audit/g49-subleading
for f in check.py ../g49-physical-action/d307/check.py ../g49-physical-action/d308/*.py d309/check*.py d310/check*.py d311/check*.py d312/check*.py d313/check*.py d314/check*.py
do
    python "$f"
done
```

All 54 predecessor commands above exited successfully. Some print fixtures rather than asserting every interpretation. A separate optional run of d312/derive_four_ghost.py spent over ten minutes in generic symbolic factorisation without printing a result at the audit cut. It is excluded from the pass count. The independent polynomial-ring calculation in check_ghost_reduction.py gives its three rational functions, checks exchange symmetry and the section limit and compares to d312/check_four_ghost.py. An initial sparse tensor script incorrectly indexed a missing zero entry. Treating absent exterior coefficients as zero fixed it before the full sweep.

For the paper source versions and the notebook limit see [AUDIT](AUDIT.md). Repository checks are `python tools/build.py`, `python tools/check.py` and `git diff --check`. These test indexing and file consistency.
