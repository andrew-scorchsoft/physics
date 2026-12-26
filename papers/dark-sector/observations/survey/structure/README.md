# Lyα forest structure check

The 48 measured one-dimensional transmitted-flux powers from Boera et al. (16 bins each at redshifts 5.0, 4.6 and 4.2), their covariance blocks, trained hydrodynamic emulators, corrections and calibrated profile figures come from Liu, Gong & Zhou. The shared data preclude multiplying their likelihood by the overlapping Rogers–Peiris result.

- Liu, Gong & Zhou (2026), [paper](https://doi.org/10.1088/1475-7516/2026/09/051), [preprint](https://arxiv.org/abs/2606.06969), [exact release](https://github.com/jianxiangl-astro/lya-mfdm/tree/9182aa4d48abed181323fa97b487707a9f0cbb43). The likelihood is conditional on their simulated cosmology, effectively constant canonical FDM mass, pure FDM fraction and instrumental / gas model.
- Boera et al. (2019), [observations](https://arxiv.org/abs/1809.06980). Rogers & Peiris (2021), [alternative analysis of these flux data](https://doi.org/10.1103/PhysRevLett.126.071302), found a 95% Bayesian floor of about 2e-20 eV. Liu et al. report a Bayesian 1.9e-21 eV floor after their own nuisance marginalisation. The independently recovered Monte Carlo profile crossing below uses a separate confidence construction in this latter analysis.
- Hu, Barkana & Gruzinov (2000), [canonical small-scale wave-transfer approximation](https://doi.org/10.1103/PhysRevLett.85.1158). The release also contains the original likelihood code in neyman.py.

Use Python 3, NumPy, SciPy, PyMuPDF, threadpoolctl and matplotlib. Fetch the release into your working directory before running (the local extraction used lya-mfdm-main, verified against the listed blobs; reproducible instructions pin the hash).

```sh
curl -fLsS https://codeload.github.com/jianxiangl-astro/lya-mfdm/tar.gz/9182aa4d48abed181323fa97b487707a9f0cbb43 -o forest-release.tar.gz
tar -xzf forest-release.tar.gz
release_dir=lya-mfdm-9182aa4d48abed181323fa97b487707a9f0cbb43
python forest_profile.py "$release_dir/plots"
OPENBLAS_NUM_THREADS=1 python forest_flux.py "$release_dir" --starts 2 --output measured_flux_profile.csv
OPENBLAS_NUM_THREADS=1 python forest_flux.py "$release_dir" --starts 6 --output measured_flux_multistart.csv
OPENBLAS_NUM_THREADS=1 python forest_redshift_test.py "$release_dir" measured_flux_profile.csv redshift_test.csv
python structure_windows.py
python plot_forest.py
```

The direct fit uses two five-fold networks (CDM base and pure-FDM residual), pixel, Si III and patchy-reionisation corrections, 12 redshift-dependent IGM parameters, Gaussian temperature information and the authors’ weak inter-bin continuity penalties. The loss uses the flux covariance at each redshift. The alternative implementation checks the released covariance inverses, all 300 thermal RBF training coordinates, the hashes of 15 inputs and the published measured profile at two exact mass grid points. The release-dependent nonlinear optimisation gives local objective upper bounds; it does not repeat the 448-toy-per-mass calibration.

| Pure canonical template mass (eV) | Direct fitted penalised χ² | Released t (log-mass interpolated) | Released calibrated threshold |
|---:|---:|---:|---:|
| 1e-21 | 28.9934 | 9.554 | 4.607 |
| 1e-20 | 21.8783 | 1.520 | 4.405 |
| 3e-20 | 20.4382 | 0.076 | 2.307 |
| 1e-19 | 20.7450 | 0.379 | 3.676 |

Direct fit with a common free mass gave 20.36511. With one constant-history template label per redshift the best objective was 20.09478, an improvement of 0.27033 at the cost of two extra labels. These numbers describe improvement in the fit; they do not calibrate a p-value or constrain instantaneous mass drift. At two actual published mass-grid points the direct fit recovers Δχ² = 0.06315 and 0.37986 compared with 0.0625 and 0.3792 respectively. A separate recovery of the published vector profile obtains log10(m/eV) = −20.940449 at the Neyman crossing, matching the authors' independently tabulated −20.9404 to four decimals. Their code uses a central calibration level of 0.95449974 under its 95%-labelled procedure. 1e-19 eV is the upper edge of the emulator's mass range.

The forecast in structure_windows.py is intentionally separate from the fit. For the benchmark constant masses, illustrative power half-modes are 35.49, 57.84 and 98.76 Mpc⁻¹; the largest observed line-of-sight modes range between 17.36 and 18.60 Mpc⁻¹ for a fixed Ωm=0.315, H0=67.4 reference. Flux is a projected nonlinear observable and is sensitive to three-dimensional modes above its largest line-of-sight wavenumber. These scales cannot replace hydrodynamic modelling.

At high wavenumbers within the adiabatic, nonrelativistic regime, an isolated comoving matter-wave mode accrues free phase proportional to ∫ da/(a³ H m). Two prescribed histories on a common spectator background with identical masses at all three observing epochs, one having a smooth transient reduction to m0/2 before z=9, give a ratio of accumulated free phases 1.44193. The example isolates dispersion, and makes no claim about a self-consistent growing density mode or a forest flux prediction. To infer a rolling v10 mass one needs field and perturbation evolution throughout the formation history followed by a validated flux prediction. The pure canonical fit describes the effectively constant, dynamically decoupled regime. The homogeneous three-epoch relation was not measured by this analysis.
