### Symbolic checks for D83

Run `python collision_check.py` with SymPy (tested with 1.14.0). The script computes three Ricci components and the scalar wave operator directly from the four-dimensional metric. It checks the fixed-radius mass flux, constraint residual including the potential, compactified equations, double-null identities, invariant contraction and the background kernel integrals. All checks passed.

A separate frozen-coefficient plateau example gives a crossing time tending to $2\sqrt{bC}/A$ for initial gap $C\varepsilon$. It assumes the incoming and reflected amplitudes and initial ray separation. This checks the powers in the proposed mechanism. It supplies no numerical evolution of the coupled system and does not test the preparation of the pulses, the uniform estimates or optimality.
