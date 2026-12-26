# Observational checks accompanying v10

5 December 2026. The three-page observational note evaluates late-time v10 examples against public survey products. The companion contains editable LaTeX, data, code, figures and numeric results. No catalogue reprocessing or survey-level joint likelihood is claimed. No fit here estimates a microscopic entanglement parameter.

## Reproduce the main results

Tested with Python 3, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8. Run these from this directory after installing those packages. The commands below work offline with the bundled primary BAO and BK18 files and compressed DES moments. The complete DES posterior chains can be downloaded separately to recompute those moments.

```sh
python designer_bao.py
python branch_bao.py data/bao > results/branch_bao.csv
python branch_bao.py data/bao --omit-redshift 2.33 > results/omit_lya.csv
python branch_bao.py data/bao --baryons .045 > results/baryons045.csv
python branch_bao.py data/bao --baryons .055 > results/baryons055.csv
python branch_bao.py data/bao --dense > results/profile_dense.csv
python branch_bao.py data/bao --dense --omit-redshift 2.33 > results/profile_dense_no_lya.csv
python plot_branch_bao.py data/bao figures/branch_bao.pdf
python growth/weyl_growth.py > growth/weyl_results.json
python plot_weyl.py
python check_bk18.py > results/bk18.txt
```

To rebuild the note use a PDF-capable LaTeX distribution and run `latexmk -pdf observational-note.tex` (or `tectonic observational-note.tex`). The two figures are included.

## Primary inputs and checks

* **DESI DR2 BAO.** [Collaboration paper, equation 17](https://arxiv.org/html/2503.14738v2). [Data directory at the analysed commit](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2). Local mean.txt and cov.txt are the all-GCcomb mean vector and full covariance. The highest-redshift bin lists the radial distance first. SHA-256 mean 9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585, covariance 252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509. designer_bao.py recovers the reference with distance quadrature, independently integrates the reconstructed rolling solutions, and produces results/designer_bao.json and the thirteen predicted observables. branch_bao.py propagates a constant potential from a present turning point, fits the common sound-horizon calibration and matter density, and independently validates its integration using Raychaudhuri's equation. Larger chi-squared means a poorer fit for the same data.
* **DES Year 3 Weyl reconstruction.** [Tutusaus, Bonvin & Grimm (2024)](https://doi.org/10.1038/s41467-024-53363-6). [Four primary MagLim posterior chains, pinned revision](https://github.com/itutusaus/cosmosis_weyl/tree/2e438b2a575ae07c2ade1f4cb6e31a8db2520b24/chains). The compact sufficient inputs for our Gaussian approximation are in growth/weyl_moments.json. Per-file SHA-256 checksums, row counts, and effective sample sizes are included. To recompute from all four original text chains, run `python growth/weyl_growth.py --chains /path/to/chains`. See growth/WEYL_METHOD.md for the perturbation equations, scales, initial conditions, comparison with the original measurements and kernel-density sensitivity. The four extractions reuse the same galaxies. The scores must be interpreted separately.
* **BK18 primordial tensors.** [NASA LAMBDA archive](https://lambda.gsfc.nasa.gov/product/bicepkeck/bicep2k_r_likelihood21_get.html). [BICEP/Keck paper](https://doi.org/10.1103/PhysRevLett.127.151301). data/bk18 contains the archived 100-point marginal likelihood. The code verifies its SHA-256. The quoted quantile integrates linearly on the finite published grid with uniform prior on nonnegative r. The tiny contrasts within the first grid interval are interpolations and cannot resolve the benchmark amplitudes.
