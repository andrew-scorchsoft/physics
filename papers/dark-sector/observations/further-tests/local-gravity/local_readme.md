# Galaxy warps and the inverse-radius phase model

The two example histories have identical reference expansion, different local scalar charges and distinct predicted dark-matter forces. The scripts fit the released warp statistics of 3,968 individual SDSS galaxies under the survey's static halo and external-field calibration. They also reconstruct the radial-force range, solve a local halo example and convert the authors' systematic envelope into a conditional limit on cosmological mass drift.

## Reproduce

Use Python 3.9+, NumPy, SciPy and Matplotlib (figure only). From the directory containing these files run

```sh
python warp_refit.py --check
python local_gravity.py > local_gravity.csv
python drift_limit.py > drift_limit.csv
python warp_figure.py
```

`warp_measurements.npz` is the 8 Mpc input for the fit. It contains the measured warps and their uncertainties, the selected original signals rows, NSA redshift `Z`, distance, fiducial response factor, alternative-to-fiducial response ratio, and the positively weighted components of the response mixture. Here `row` indexes the selected galaxies and `signal_index` maps those galaxies to original signals rows. `warp_reference.json` contains the authors' control results. `warp_refit.csv` records nuisance-order and amplitude-grid checks and model-to-constant marginal likelihood ratios. `warp_likelihood.csv` records the log marginal likelihood relative to zero amplitude, for each template and radius prescription. The runner uses ordinary linear-amplitude integrals to compare shapes under a common prior. `warp_figure.pdf` uses these fits and the analytic drift relation. `warp_summary.csv` separately transcribes the published bounds at selected ranges.

To recreate the compact input and run the range robustness test, download `dfw_catalogue.tar.gz`, `dfw_signals.tar.gz`, `dfw_measurement.tar.gz`, `dfw_inference.tar.gz` and `dfw_results.tar.gz` from the source release, keeping the original file names together. The scripts check their SHA-256 digests before extraction. Run

```sh
python prepare_warps.py /path/to/downloaded/archives .
python range_stress.py /path/to/downloaded/archives
```

`range_stress.csv` contains 24 fits to four seed-matched, lower-resolution 8 and 20 Mpc external-field realisations including eight constant-strength checks. A typical modern laptop should finish these calculations in minutes. The largest modelled distance in this test is 20 Mpc. The background scalar ranges of about 2.6 Gpc exceed the limits of the available force templates.

## What the fit measures

For each catalogue redshift, the static template amplitude is A[x(0)/x(z)]². A uniform prior extends from 0 to 0.02 on the present effective strength A. We add measurement and prediction variances in the released Student likelihood, integrate the two nuisance parameters under their published priors and find the posterior peaks at zero. Under a common prior on A the data give negligible shape discrimination. The allowed A divided by 2/x(0)² measures the fraction of the nominal static response. This need not equal a dark mass fraction. Neither the original force-field reconstruction nor the equilibrium disk response is recalibrated for the cosmological theory. A rolling particle mass can also change the relative acceleration. Interpreting the posterior as a model-wide test requires both effects.

The published 8 Mpc systematic envelope comes from the largest calibrated alternative and a Monte Carlo allowance. The numerical operation is 0.000764725 × 1.881502 × 1.143606 = 0.00164546, rounded to 0.0017 in the paper. The limiting alternative uses the face-on relation for disk effective radius. The envelope has no single posterior, and dividing a prediction by it supplies no Gaussian significance. The original authors adopt the 8 Mpc envelope conservatively for longer ranges.

## Spherical cross-check

Write R for the 200 kpc physical toy halo radius and x=χ/Mpl. In units t=r/R define K=(R H0/c)², A=KΔ/x0 and x=x0+A y. Let u=Ay/x0, ω=Ωθ0, Δ=200 and V″=U,χχ/H0². At fixed uniform excess phase number in the interior, the radial equation is

```
y″ + 2y′/t = K V″ y + 3[ (ω/Δ)(2u+u²) − 1 ]/(1+u)².
```

The regular centre has y′(0)=0. At the surface a decaying linear exterior gives y′(1)=−(1+R/λbg)y(1). We integrate the gravitational mass from the locally varying phase mass and use a twice-differentiable quadratic continuation of U at the present field value. The centre shifts by less than 2×10⁻⁷. A one-sided derivative of the reconstructed force independently checks U″, and the surface force agrees with the unscreened 2/x0² result. An analytic integration independently checks the drift bound.

## Data provenance and attribution

The compact NPZ, reference JSON and transcribed published values adapt **Harry Desmond and Pedro G. Ferreira (2026), “Galactic warps constrain equivalence-principle violation in the dark sector”**, released under **Creative Commons Attribution 4.0 International**. We selected galaxies, joined their NASA-Sloan Atlas redshifts, applied the authors' disk-response factors, retained their positive mixture components and recomputed likelihoods. Desmond & Ferreira (2020), *Phys. Rev. D* **102**, 104060, supplied the galaxy sample and external-field predictions. The source measurements use the NASA-Sloan Atlas (Blanton et al. 2011, *AJ* **142**, 31) and Sloan Digital Sky Survey data (SDSS DR17, Abdurro'uf et al. 2022, *ApJS* **259**, 35). [2026 paper](https://arxiv.org/abs/2610.24618) · [Zenodo data release](https://doi.org/10.5281/zenodo.23343105) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [2020 forward model](https://doi.org/10.1103/PhysRevD.102.104060) · [authors' code at inspected commit](https://github.com/harrydesmond/dark-fifth-force-warps/tree/75dcf94212cdca265f11882740631adbaab72830).
