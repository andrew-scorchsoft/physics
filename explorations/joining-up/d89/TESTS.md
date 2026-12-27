# D89 — what would kill the claim?

27 December 2026. Test before proving.

1. At fixed interference response, can a dark channel hide its partial transpose violation in a rare event, a catalyst, a shared kick, memory, an extra mode or a high occupation? Vary the heat as well. Rebuild loss directly.
2. Can a single coherent operation serve the whole boost family? Distinguish alternative probes from a joint input and compare a small helper with an unrestricted one.
3. Change the measure. Try ordinary negativity, its logarithm, distance to PPT and the number of levels transmitted. Check the discontinuity of boson moments.
4. Stop if all that remains is a reformulation of the PPT test. The target audience is people deciding what noise or coherent transmission a proposed relativistic channel could get away with. A density must say what it counts and how switching enters.

## NUMERICAL — first pass

Run the three scripts here with Python, NumPy and SciPy. Setting OPENBLAS_NUM_THREADS=1 helps small matrices.

* cell.py varies the discarded space and probes extreme occupations. At response 0.3 both dark loss tests give negativity 0.045. The one-sided case keeps h empty but fills g. The balanced rare events keep the response with little negativity but leave a glow.
* share.py tries one common loss operation, then random residual isometries. From 1 to 32 alternatives the balanced qubit stays at 0.045 but the full Choi negativity reaches 1.44. The norm of the opposite transpose checks the smaller eigensystems.
* ladders.py searches six-level channels with diagonal populations and a band of coherences, rebuilding full matrices for the best candidates. Maximising r²/[(n_h+2 negativity)(1+heat)] locally (heat omitted for one annihilator) gives ratios about 1.51 for one, 1.18 for different modes and 2 for the same mode. So the suggested coefficient needs scrutiny even with finite support. No optimality inferred.
