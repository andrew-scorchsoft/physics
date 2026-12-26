# Galaxy force-field transfer tests

These tests use the actual warps and external-force-field likelihoods for 3,968 galaxies. Every result is conditional on a specified relation between measured galaxy morphology and the dark-matter acceleration. All strength limits are one-sided posterior 95% quantiles of the effective present strength A, with a flat prior on [0,0.02]. The theoretical shape equals A[x(0)/x(z)]².

## Reproduction

Use Python 3.9+, NumPy and SciPy. Set `OPENBLAS_NUM_THREADS=1` for consistent execution times. The compact `coherent_input.npz` and `transfer_basis.npz` suffice to run the fits. Run

```sh
python coherent_fields.py --extra
python coherent_fields.py --transfer --extra
python orientation_stress.py
python check_integration.py --power 12
python calibrate_transfer.py --power 11
python scatter_stress.py --order 26
python scatter_stress.py --order 40
```

To independently rebuild both compressed inputs, use the previous edition's `warp_measurements.npz` and the checksum-verified `dfw_catalogue.tar.gz` and `dfw_signals.tar.gz` from the original release. Pass the paths explicitly.

```sh
python prepare_coherent.py /path/to/warp_measurements.npz /path/to/dfw_catalogue.tar.gz
python field_transfer.py /path/to/warp_measurements.npz /path/to/dfw_signals.tar.gz
```

The original nominal 8 Mpc table averages 1,000 Monte Carlo realisations and 10 BORG samples. The paired 8 and 20 Mpc tables are lower-resolution realisations with 300 draws and two BORG samples. The original field reconstruction reaches 290 Mpc and the selected galaxies lie in the inner 250 Mpc.

## Coherent force

The measured sky-plane disk normal is n = north sin(PA) − east cos(PA), as in the authors' image measurement. A smooth missing external acceleration g contributes n·g; an external scalar tide T contributes n·T·(r/200 Mpc). Projection kills the isotropic trace identically. We use the remaining eight bulk and tide shapes, the Sérsic disk position angles and 3D positions of the released halo catalogue. The response of each disk is proportional to equation (6) of Desmond & Ferreira (2026), evaluated at γ=0.5, L=3Reff and the released median halo scale density and radius. We multiply it by the released self-gravity/measurement suppression factor. The halo medians approximate the response to the new field. The original 8 Mpc signal remains the published mixture, including uncertainty. A positive galaxy-frame vertical direction is matched to the authors' sky convention. A global reversal of all added field basis vectors leaves the fits invariant.

The first model adds three free acceleration components and five independent symmetric traceless gradients. Each is coherent across the survey and follows the same small redshift rescaling as the scalar force. The physical coefficients in the code are in (km/s)²/kpc, with the tides expressed as the acceleration change across 200 Mpc. Neither a uniform field nor this linear spatial gradient allows arbitrary spatial reordering of dark matter.

The next model adds four independent differences between the matched 8 and 20 Mpc conditional mean maps. The final model also adds the differences between the high-resolution 0.4, 2, 4 and 8 Mpc means. These seven free-amplitude signed distortions test sensitivity to nonlinear spatial patterns represented in the data. They alter the mean while retaining the fiducial per-galaxy prediction variance. This procedure cannot propagate altered halo abundance, the cosmological velocity term or arbitrary changes in the dark density field. The 8-to-20 Mpc difference itself changes the weights of all sources in the Yukawa kernel.

`field_transfer.csv` reports the squared Euclidean norm of each realisation's difference projected onto the smooth modes, divided by the original difference norm squared. Four seeds give 6.5–8.0% using all galaxies and 7.0–7.7% after excising the largest 1% of predicted 8 Mpc amplitudes. This is a diagnostic of forward-map geometry and weights each catalogue row equally; it is separate from the Student measurement likelihood. The raw templates have some very large predicted warps. Their all-galaxy cosine to the 20 Mpc template is 0.998–0.999, falling to 0.918–0.922 after that excision.

## Likelihood and checks

The primary fits integrate the original Student intrinsic scale (uniform on [0.0002,0.003]) and log degrees of freedom (uniform on [ln0.5,ln100]). A QR decomposition of the proposed warp design fixes numerical units for the other coefficients: a unit coefficient has total squared warp norm (0.00125)² across all galaxies. Coefficients have independent zero-centred Gaussian priors of width 100 in this metric; width 10 provides a sensitivity check. The fits include the Jacobian for the uniform physical scale when using its logarithm. The `*_log_profile` columns are *nuisance log-posterior profiles* in these coordinates, including nuisance priors. Relative marginal likelihoods are normalised to A=0 within each configuration. The A posterior measures a physical source/halo response only under the stated template assumptions.

Constant-force no-additional-field controls recover the published fiducial and alternative radius limits within 0.04%. For eight smooth modes the amplitude dependence of the quadrature correction is below 0.001 in log likelihood across the sampled values. For 15 spatial modes, two galaxies have design leverages 0.961 and 0.954. We correct the preliminary Laplace integral using scrambled Sobol importance sampling. The proposal mixes Gaussian densities at the full mode (35%) and a mode constructed with the two highest-leverage rows temporarily omitted (55%), plus a six-degree-of-freedom Student proposal at the second mode (10%). The integrand includes **every** measured galaxy in **every** evaluation. Two independent scrambles at 15 amplitude nodes, finer log-integral spot checks, a coarser node grid and tail diagnostics quantify numerical stability. Use `calibrated_transfer.csv` for the corrected result. `transfer_results.csv` contains only the preliminary Laplace approximation.

Under the separate orientation stress test, twice as many mixture terms represent an independent positive or negative sign for the projected force in each galaxy, with equal probabilities. The signed alignment information then vanishes while the predicted distributions of warp magnitudes remain. This term still makes use of mass assignments and the relation between halo force and stellar bending. Among the tested assumptions, the data retain an upper limit using the relative broadening of predicted strong and weak responders even when the projected signs carry no information. This assigns a probability law to uncertain orientations. Adversarial or inclination-changing direction assignments and arbitrary changes to the magnitude are outside that model.

## Conditioning the unsigned test on galaxy susceptibility

`scatter_stress.py` ranks galaxies by the predicted root-mean-square warp per unit force, before using their measured warp, in each disk-radius prescription. Each of the 0–50, 50–90, 90–99 and 99–100 percentile groups has its own intrinsic Student scale, uniformly distributed in [0.0002, 0.01]. The common shape parameter is fixed to ν=5.56, the published null fit. Four independent one-dimensional integrals cover the full scale intervals using tangent-mapped Gauss–Legendre rules. Matched runs with a single width keep the same scale prior and ν. Changing the quadrature order from 26 to 40 changes every upper limit by less than 0.005%. The conditional positive modes for four scale widths achieve log marginal gains 2.20 (fiducial) and 1.72 (alternative radius), while the marginal likelihood of a uniform A on [0,0.02] divided by that with A fixed to zero is 0.51 and 0.61. The data therefore favour the zero-strength model in this particular prior comparison. A physically unconstrained residual scatter model would be a different hypothesis.

The source data are Harry Desmond and Pedro G. Ferreira (2026), *Galactic warps constrain equivalence-principle violation in the dark sector*, adapted under Creative Commons Attribution 4.0; Desmond & Ferreira (2020) supplied the original sample and force reconstruction. The images and catalogue products derive from the NASA-Sloan Atlas (Blanton et al. 2011, AJ 142, 31) and SDSS DR17 (Abdurro'uf et al. 2022, ApJS 259, 35). Our changes join released columns, derive new projections and spatial modes, and refit the statistics. [2026 paper](https://arxiv.org/abs/2610.24618) · [Zenodo data](https://doi.org/10.5281/zenodo.23343105) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [2020 forward model](https://doi.org/10.1103/PhysRevD.102.104060) · [authors' code revision](https://github.com/harrydesmond/dark-fifth-force-warps/tree/75dcf94212cdca265f11882740631adbaab72830).
