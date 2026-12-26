# Entanglement disequilibrium and the dark sector · v10

Andrew Ward, 5 December 2026. This directory contains the editable manuscript and the calculations behind its tables and figures. All numerical histories are synthetic. No observational likelihood or external dataset is required.

## Build the paper

The two vector figures are included. From this directory, a standard TeX Live installation with pdfLaTeX can build the manuscript offline.

```sh
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
```

The website serves the resulting PDF and a ZIP of this source directory under `/media/blog/dark-matter-energy-entanglement/`. The June manuscript remains available as [v9 (PDF)](https://www.andrewleeward.com/media/blog/dark-matter-energy-entanglement/entanglement-disequilibrium-dark-sector-v9.pdf).

## Reproduce the checks

The calculations were run with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. Install those three packages in a Python environment for all checks. The basic inflation table, the plateau threshold and the standalone RK4 oscillator use only the standard library.

| Command | Result |
| --- | --- |
| `python check_identities.py` | Direct density-matrix checks of the two quantum examples and independent quadrature of the two-interval negative control (7.673 versus 6.680). |
| `python designer.py` | Rebuilds `designer.pdf`, checks the expansion constraint and the radial equation, and reports the two terminal phase fractions (0.4272 and 0.3123 of reference cold matter). |
| `python phase_benchmark.py > new_phase.csv` | Produces the oscillator table at three integration resolutions. Compare with `phase_benchmark.csv`. Each slope is measured between matched angular turning points. |
| `python crosscheck_phase.py` | Reads the archived `phase_benchmark.csv` and checks its finest-grid slopes against an independent DOP853 integration. |
| `python coupled_background.py > new_background.csv` | Evolves both scalar fields and the Friedmann background, compares with the averaged system and monitors the independent Friedmann constraint. Compare with `coupled_background.csv`. |
| `python check_fold.py` | Reproduces the finite-density threshold and the epoch when the stationary points appear. |
| `python plot_fold.py` | Regenerates `fold-illustration.pdf`. |
| `python benchmark.py --verify` | Reproduces the inflationary benchmark table and integrates three radiation-era mass histories to check their analytic matching factors. |

Both CSV tables include their column names. The maximum fractional departures in the oscillator CSV use unit fractions. Its manuscript table multiplies them by 100 to report percentages. Small floating-point differences across software versions are expected.
