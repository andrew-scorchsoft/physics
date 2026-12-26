# Can entanglement recover gravity?

Andrew Ward · Gravity 01 · 25 December 2026

This standalone follow-up to the 2024 paper asks what a small-sphere argument can recover without assuming a dark-sector mechanism. It separates a conditional linearised equation from a geometric reconstruction that needs extra directional data. It makes no claim to have derived those data from a quantum state.

## Reproduce the calculations

The scripts take no external data. The following commands start in the directory containing this file. Tested with Python 3.12, NumPy 2.3.5, Matplotlib 3.10.8 and pdfLaTeX. Enable Python assertions. The paper can also be built directly from the supplied vector figure using the last two commands.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 matplotlib==3.10.8
python verify.py
python tidal.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

Install the LaTeX packages listed at the top of the source (on Debian, texlive-latex-extra and lmodern). The scripts write their outputs beside the source.

## Reading the results

* `verify.py` writes `conditioning.csv` and `conditioning.pdf`. It builds the forward projection matrix, tests a closed-form inverse and checks all 1,024 corners of a unit error box at each speed. The maximum absolute component error gain at 0.6c is 41/9. The final column checks a Ricci-flat example.
* `tidal.py` writes `tidal.csv`. It builds four-dimensional curvature tensors, integrates the area density coefficient on angular grids and reconstructs the missing Weyl components with the Ricci tensor provided. Ranks 5, 9 and 10 refer to frames at rest, then adding an x boost, then also a y boost. The last column compares predictions for an unused negative z boost with direct angular integration in that frame.
* All geometric tests use the leading small-radius coefficients in an orthonormal tetrad at one event. The errors are dimensionless floating-point checks. They do not measure experimental uncertainty. The independent tests in the dark-sector paper do not supply inputs here.

See the manuscript references for the derivation by Jacobson, limits of its matter assumptions and related gravitational compass work.

