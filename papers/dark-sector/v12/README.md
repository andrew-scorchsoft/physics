# Can entanglement link dark matter and dark energy?

Andrew Ward · Version 12 · 25 December 2026

## Reproduce the calculations and paper

Extract the whole archive so `v12/` and `observations/` remain side by side. Start in their parent directory. These commands use Python 3.12 and a Unix shell. For the paper, install pdfLaTeX with the packages listed in `manuscript.tex` (on Debian, `texlive-latex-extra` and `lmodern`). If you only want to typeset the paper, enter `v12/` and run the last two commands using the supplied figures.

```sh
cd v12
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 matplotlib==3.10.8
python quantum.py
python cosmology.py
python checks.py
python oscillations.py
python figures.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The scripts run offline after installation and overwrite the tables and figures. Keep Python assertions enabled. `cosmology.py` checks the SHA-256 digests of both distance files, the warp measurements and `warp_refit.py`. Preserve their original line endings.

| Script | Outputs and checks |
| --- | --- |
| `quantum.py` | `quantum.csv` gives ground-energy bounds, separability tests and numerical response estimates. |
| `cosmology.py` | `fits.csv`, `distances.csv` and `histories.csv` give eight fitted cases, individual distance predictions and expansion histories. |
| `checks.py` | `closure.csv` reconstructs the field scale over three intervals and repeats the calculation with a 10% larger potential amplitude. |
| `oscillations.py` | `oscillations.csv` compares the two-field solution with the dust approximation at three phases and three frequencies. The first two columns give maximum fractional differences in comoving distance normalised at redshift 2.33 over the seven distance redshifts, first for the full run versus dust and then for dust versus the flat reference at fixed cold coefficient. These runs do not model galaxy formation. |
| `figures.py` | `witness.pdf`, `history.pdf` and `oscillations.pdf` feed into `manuscript.pdf`. |

For a quick check, the π/2 twist in `quantum.csv` at `theta_over_pi=1/2`, `t=0.6` and zero radial lift gives an energy change of 1.42161 times ε. In `fits.csv`, `ti=0.6` and `ell=40` give a profiled BAO χ² of 10.28317 against 10.28401 for `ell=inf`. The static warp penalties relative to zero force are 3.71429 (`fid11`) and 2.12268 (`alt11`). These use two disc calibrations on the same galaxies. Keep the scores separate. Neither observation measures entanglement.

## Data and attribution

**Distances.** The DESI Collaboration describes the measurements in [DR2 Results I](https://arxiv.org/abs/2503.14739) and [II](https://arxiv.org/abs/2503.14738). `mean.txt` and `cov.txt` in `../observations/deep-tests/bao/data/` are byte-identical to the [pinned CobayaSampler release](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2) after removing the filename prefix `desi_gaussian_bao_ALL_GCcomb_`. We use all 13 values and their full covariance.

We acknowledge the Dark Energy Spectroscopic Instrument, managed by Lawrence Berkeley National Laboratory, and support from US DOE and NERSC (DE-AC02-05CH11231), NSF (AST-0950945), UK STFC, the Moore and Heising-Simons foundations, CEA, CONAHCYT, MICINN and [DESI member institutions](https://www.desi.lbl.gov/collaborating-institutions/). See [DESI’s full acknowledgements and data licence](https://data.desi.lbl.gov/doc/acknowledgments/).

**Galaxy warps.** We adapted [Harry Desmond and Pedro G. Ferreira’s 2026 data](https://doi.org/10.5281/zenodo.23343105) for [their warp study](https://arxiv.org/abs/2610.24618), using their [2020 sample and forward model](https://doi.org/10.1103/PhysRevD.102.104060). We selected 3,968 galaxies, matched catalogue redshifts, applied the 8 Mpc response factors and retained positive mixture weights. The [earlier analysis notes](../observations/further-tests/local-gravity/local_readme.md) document the source catalogues and optional reconstruction with `prepare_warps.py`. Version 12 imports the likelihood and quadrature from `warp_refit.py` and supplies its own force history.

Both [DESI](https://data.desi.lbl.gov/doc/acknowledgments/) and the [warp data release](https://github.com/harrydesmond/dark-fifth-force-warps#citation-and-licence) use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). These licences cover the respective data.
