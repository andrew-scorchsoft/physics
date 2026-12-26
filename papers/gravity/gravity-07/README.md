# Sound sets a minimum speed for chaos

Andrew Ward · 26 December 2026 · AI-assisted working paper for external review

[Gravity 07 (PDF)](sound-sets-a-minimum-speed-for-chaos.pdf). These links work in the website repository.

For static planar black branes of two-derivative gravity with neutral scalars, stability to homogeneous scalar perturbations gives a lower limit on the butterfly velocity in terms of the speed of sound. For neutral branes it also gives a maximum speed of sound. Pages 2 to 5 contain the full argument.

## Reproduce

Use Python 3.12 with assertions enabled, and pdfLaTeX. `flows.csv`, `extremal.csv` and the figures are included for a TeX-only build.

```bash
python3.12 -m venv .venv && . .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 sympy==1.14.0 matplotlib==3.10.8
export OPENBLAS_NUM_THREADS=1
python verify.py
for part in 0 1 2 3; do python scan.py $part & done; wait
python scan.py && python -W ignore extremal.py && python plots.py
pdflatex sound.tex && pdflatex sound.tex
```

## What to try to falsify

1. **The boundary term in Section 2.** Check the sign and the source-preserving condition. `verify.py` checks the conserved current and the boundary term symbolically.
2. **Inequality (10) and the trial function in Section 4.** Every term must be non-negative before the factor c is dropped.
3. **The numbers.** `scan.py` solves 19 models and stops if a stable flow falls below the bound. It finds the sound speed from thermodynamics and compares it with the identity. A flow counts as stable if the regular Jacobi field has no zero.
4. **Sharpness.** `extremal.py` rebuilds fixed potentials from chosen profiles and solves them again. The limiting argument is in Section 5.

`published-violation/` holds a separate AI reviewer's scripts. They test neutral solutions from arXiv:1702.00017 that have a speed of sound above the limit. All 12 tested are unstable to homogeneous perturbations.

All arithmetic is double precision. No specialist has reviewed this work.
