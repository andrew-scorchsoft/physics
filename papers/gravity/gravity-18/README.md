# The finite Bethe–Cardy correction for orthogonal and symplectic groups

**Gravity 18 · Version 1, 27 December 2026 · Research draft for review**

[Read the paper](finite-bethe-cardy-correction.pdf) · [LaTeX](manuscript.tex) · [K02 research notes](../../../explorations/bethe-cardy/README.md) · [Literature search](../../../explorations/bethe-cardy/prior-work.md)

How can three different calculations agree to ten decimal places at rank 32 when two of them disagree in the first decimal place at rank four? One contribution to a supersymmetric index gives a particularly clear example. The leading piece is proportional to the exact dimension of each gauge algebra. A second term counts copies related by the centre. After removing both, we obtain the same explicit function at large rank in the orthogonal and symplectic series. The error decreases exponentially at fixed interior chemical potentials.

The practical result is equation (4) on page 2. It computes the limiting correction from the chemical potentials alone. For the mechanism, see equation (16) on page 10. Moving each Bethe root slightly changes many factors. The diagonal part of the Jacobian cancels exactly the term required to count pairs on a reflected grid, including the extra or missing endpoints. This removes a possible source of inverse powers of rank.

The paper concerns **one orbit at equal angular fugacities**. Other contributions to the index may outweigh or cancel it. The result leaves the leading black hole entropy unchanged. OpenAI Codex and parallel AI agents developed and checked this draft. No outside specialist has reviewed it.

## Where this fits

[Eghrari, Fazzi and Krawczyk](https://arxiv.org/abs/2612.35637v1) introduced the calculation and reported the numerical agreement. A [parallel investigation in this repository](https://github.com/andrew-scorchsoft/physics/blob/b3d46e2d85d2b75467dcefb2b12923e0cf985f1a/explorations/dominoes/k02/PROOFS.md) obtained overlapping results on the branch count, inverse bound and bounded remainder. Its mixed-group test has a wider scope. This paper concentrates on evaluating the common remainder and controlling the error. The companion notes also treat [Laufer’s model](../../../explorations/bethe-cardy/inverse.md), [unitary quivers](../../../explorations/bethe-cardy/quivers.md) and [more general matter under an inverse hypothesis](../../../explorations/bethe-cardy/cancellation.md).

## Reproduce the numerical tests

Run from this directory in a repository checkout, using Python 3, NumPy and mpmath. The scripts use the companion code by relative path. They need no downloads or raw data from the source paper.

~~~sh
export OPENBLAS_NUM_THREADS=1
python check_grid.py
python check_figure.py
python check_wall.py
python plot_data.py
python plot_precision.py 4 6 8 10 12 14 16 18
python ../../../explorations/bethe-cardy/check_modular.py
python ../../../explorations/bethe-cardy/check_precision.py
~~~

| Test | What to look for |
| --- | --- |
| [check_grid.py](check_grid.py) | Twelve synthetic grids test (16) with four complex modes independent of the Bethe equations. The largest discrepancy here was about 1.13 × 10⁻⁷⁷. |
| [check_figure.py](check_figure.py) | Recompute a point of the source’s Figure 4(b) using the original products. At ε = 1 on the positive sheet the magnitude is 1.13790486 for B₃ and 1.16179937 for all three rank-200 examples. |
| [check_wall.py](check_wall.py) | Follow D₆ in the original products. Near ε = 1.7741043 one chiral argument crosses a Fourier chamber boundary away from an elliptic zero or pole. |
| [plot_data.py](plot_data.py) | Compute the log distances in Figure 1 using the modular equations at ε = 1.5. Subtraction in double precision loses accuracy at the smallest distances. |
| [plot_precision.py](plot_precision.py) | Refine the figure using 39-digit products. The default checks ranks 16 and 18. The full command above checks all 24 plotted points. The lower two curves coincide at the displayed resolution. |
| [check_modular.py](../../../explorations/bethe-cardy/check_modular.py) | Compare the rearrangement with the original products at 48 combinations of rank, potential, sheet and algebra. |
| [check_precision.py](../../../explorations/bethe-cardy/check_precision.py) | Check the complex B₄ minus D₄ gap at 54 and 70 decimal digits with the original gamma products and their shifted derivatives. |

These are floating-point checks. Numerical tolerances and final digits can vary by platform. The convergence and uniqueness claims rest on the written arguments.

## Rebuild the paper

Use pdfLaTeX with the packages in [style.tex](style.tex). The figure is embedded as TikZ coordinates. From this directory, run the same command twice to resolve references.

~~~sh
pdflatex -halt-on-error -jobname=finite-bethe-cardy-correction manuscript.tex
pdflatex -halt-on-error -jobname=finite-bethe-cardy-correction manuscript.tex
~~~

## What remains open

Do B and C coincide on this orbit for every finite rank? [D47](../../../DIRECTIONS.md#d47) gives a way to test this. Which surviving Fourier modes set the leading difference with D? Finally, under what conditions does the orbit control the full index?
