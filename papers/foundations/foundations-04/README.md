# When a larger Bell experiment tells us less

Andrew Ward · 27 December 2026 · AI-assisted research draft

[Read the paper](noisy-pauli.pdf) · [LaTeX](noisy-pauli.tex) · [Derivations, code, independent checks and literature](../../../explorations/bell-settings/scale/)

At 12% independent phase flips, increasing the number of pairs from 1,000 to 10,000 forces a fall from over 1.8 bits of average evidence to under 0.019 bits for one collective Pauli experiment. A change of measurement on the same state gives at least 1.84 bits at 10,000 pairs. A shared phase flip with the same individual error rate reverses the conclusion again.

The proof assumes ideal measurements and errors independent of the questions. It uses the classical bounds of [Foundations 01](../foundations-01/). The comparison with parallel CHSH includes its own subset proof. It does not use the conditional product estimate discussed in the exploration. No external specialist has reviewed this draft.

Run `./build.sh` with Tectonic or pdfLaTeX. To regenerate the figure first, run `python plot.py` with NumPy, SciPy and matplotlib.

## What remains open

[Later work](../../../explorations/bell-settings/scoring/EFFICIENT.md) shows that a referee can score the test efficiently by splitting it into small blocks, but not with fully random settings if a standard hardness assumption holds. How much evidence survives realistic errors in performing the measurements?
