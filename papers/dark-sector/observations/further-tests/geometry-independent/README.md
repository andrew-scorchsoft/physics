# Direct expansion-rate cross-check and common-matter distance fit

The two analyses answer different questions. The first tests fixed expansion-rate predictions against a different measurement technique. The second reuses the existing BAO and supernova observations and asks how well a model fits when those experiments must share one physical matter abundance. Their χ² scores cannot be summed as independent evidence.

## Reproduce

With NumPy and SciPy and this folder as the working directory:

```sh
OPENBLAS_NUM_THREADS=1 python chronometers.py
OPENBLAS_NUM_THREADS=1 python joint/common_matter.py --download
```

The chronometer tables and Gaussian BAO likelihood inputs are included. The second command downloads the two pinned public supernova inputs only if missing, including a 33 MB covariance file. For an existing local copy, use `--sn-data /path/to/folder` containing `sn.dat` and `cov.dat`. All observational input files have embedded SHA-256 checks. Both programs compare two independent integration forms, one based on Friedmann in log redshift and one integrating Raychaudhuri in redshift. The joint program checks each reported common-matter minimum against two nearby points.

## Direct measurements of H(z)

Massive, passively evolving galaxy populations can estimate the age derivative dt/dz, and hence H(z) = −1/[(1+z)dt/dz]. The BC03 reduction here contains 15 direct estimates at z=0.1791–1.965. The source release specifies this particular subset and covariance construction. The source data come from Moresco et al. [2012](https://doi.org/10.1088/1475-7516/2012/08/006), Moresco [2015](https://doi.org/10.1093/mnrasl/slv037) and Moresco et al. [2016](https://doi.org/10.1088/1475-7516/2016/05/014). The covariance analysis is [Moresco et al. (2020)](https://doi.org/10.3847/1538-4357/ab9eb0). Both data tables and the construction follow [the author's archive, commit 881413330a7f1e1e5203607d6964db49b4c6c461](https://gitlab.com/mmoresco/CCcovariance/-/tree/881413330a7f1e1e5203607d6964db49b4c6c461). The design, including the five-Planck radius and z=1 split, was recorded before the likelihood calculations; the model family and earlier observations were already known.

| Input | SHA-256 |
| --- | --- |
| HzTable_MM_BC03.dat | 32ce92caf251cb60a7a837c71f1856bea2b44fa5c1041f85410d11cb8164da98 |
| data_MM20.dat | 577ac2f346e346fe7cf94daa7b7000c05d04ebc8a029cda31e0d8643b956a485 |

The primary working covariance reproduces the author's notebook. Start with the square of the tabulated third-column errors on the diagonal. For the initial mass function (IMF) and odd-one-out stellar population synthesis (SPS) columns, linearly interpolate each tabulated percentage at the measured redshifts, multiply by the measured H(z)/100 to obtain an error vector, and add its outer product. Use NumPy's constant endpoint extrapolation, as in the original notebook. This reproduces a specified model of systematic errors and their correlations; no covariance claim is made for unrelated galaxy samples. The z=1.965 point lies above the systematic table's last node, z=1.475, so the script also removes it and repeats the profile. The primary notebook does not separately add the stellar-library column. The alternate SPS column replaces the odd-one-out column; adding both at once would duplicate contributions. Two additional sensitivity cases keep only the quoted errors or only the diagonal of the notebook covariance.

For each fixed, DESI-trained shape t_i=E(z_i) from the previous constant-potential, present-turning-point analysis, the model is H0 t. The matter fractions are in desi_training.csv. Free positive H0 is profiled as (tᵀC⁻¹d)/(tᵀC⁻¹t). H0 is measured in km/s/Mpc and all optima are interior. This fit contains neither an external H0 prior nor a sound horizon; it tests the redshift dependence. The model assumes flatness, fixed Ωb0=0.05, negligible radiation, and an oscillating phase providing all nonbaryonic matter.

| χ0/M | Profiled H0 | Chronometer Δχ² relative to DESI-trained ΛCDM |
| ---: | ---: | ---: |
| ∞ | 68.70 | 0 |
| 10 | 69.21 | 0.133 |
| 5 | 70.37 | 0.589 |
| 3 | 71.98 | 1.617 |
| 2 | 73.45 | 3.076 |
| 1 | 75.55 | 6.291 |
| 0.5 | 76.77 | 8.979 |

At χ0=5M the primary χ² is 6.897 versus 6.308 for the reference. The full-sample difference ranges from 0.533 (alternate broader SPS model) to 0.593 (quoted errors only). Omitting z=1.965 gives 0.593. Restricting to z≤1 gives 0.025. A predictive high-redshift check propagates the covariance between the two blocks and uncertainty in H0 from the low block. With A=C_hl C_ll⁻¹, v=t_h−A t_l, the predicted mean is A d_l+v H0_l and the predictive covariance is C_hh−A C_lh+vvᵀ Var(H0_l), under a diffuse flat H0 prior. The code includes the shape-dependent log determinant and verifies the evidence-ratio identity to 1e−8. The three z>1 measurements jointly give Δ(−2 log p)=+0.559 for that branch. The analytic calculation extends the Gaussian H0 integral to the real line, with negligible negative-H0 tail.

To quantify the power of the rate-shape test, whiten the two predictions and data by the Cholesky factor L. Orthogonally project L⁻¹t_five away from L⁻¹t_reference and normalise the resulting vector to unit length, v. Then Z=vᵀL⁻¹d has unit noise in a Gaussian simulation of fixed reference shape and covariance, for any H0. The measured Z is −0.453. At the alternative's best H0 the expected shift is only +0.438. Current rates therefore have little leverage on this particular five-radius contrast once the overall scale floats. More precise redshift-dependent rates would be needed to distinguish this shape. A broad conclusion about mass drift or microscopic physics would not follow from a test of these fixed histories.

## Joint DESI + Pantheon+ with a shared matter fraction

All 13 Gaussian DESI DR2 measurements and 1,590 selected Pantheon+ Hubble-flow light curves enter. The two likelihoods retain their full internal covariances. We approximate their joint covariance as block diagonal; no public cross-survey covariance enters. Each fixed radius has one shared Ωm0 in [0.05, 0.80]. A=c/(H0 rd) for BAO and the supernova magnitude intercept float independently; without external sound-horizon or absolute-magnitude calibration neither fixes H0. At every trial matter abundance both amplitudes are profiled analytically, and the sum of the two χ² values is then profiled numerically. The separate chronometer likelihood is excluded here. No independent degrees of freedom or evidence are created by reusing prior BAO and SN measurements.

| χ0/M | Joint Ωm0 | Full joint Δχ² | Joint Δχ² after removing only DESI z=2.33 |
| ---: | ---: | ---: | ---: |
| ∞ | 0.30421 | 0 | 0 |
| 10 | 0.29286 | 4.850 | 0.921 |
| 5 | 0.26580 | 29.098 | 3.934 |
| 3 | 0.22676 | 94.321 | 11.868 |
| 2 | 0.18951 | 193.039 | 27.683 |
| 1 | 0.13467 | 418.826 | 88.747 |
| 0.5 | 0.10052 | 613.394 | 175.997 |

At a given radius define the compatibility cost K = min_common(χ²_BAO+χ²_SN) − min(χ²_BAO) − min(χ²_SN). The separate minima allow each experiment its own Ωm0. At five Planck masses the full-data cost is 16.109, versus 2.949 for ΛCDM. Thus Δχ²_joint = 15.695 (BAO-only penalty) + 0.243 (SN-only penalty) + 13.160 (change in K) = 29.098. Dropping the two Lyα observables at z=2.33 and refitting all models gives Δχ²_joint=3.934 = 1.966+0.243+1.725, with rounding. These are model-specific likelihood contrasts. The shared matter condition quantifies a physical inconsistency of the chosen histories; it does not identify the dark sector in a broader free-potential model.

The replicated DESI inputs are the [all-tracer BAO Gaussian mean and covariance at revision bb0c1c9009dc76d1391300e169e8df38fd1096db](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2). The source paper is [DESI DR2 Results II](https://arxiv.org/abs/2503.14738). The SHA-256 values for the mean and covariance are 9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585 and 252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509. The [Pantheon+ source paper](https://doi.org/10.3847/1538-4357/ac8e04) and [data release](https://github.com/PantheonPlusSH0ES/DataRelease/tree/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR) give the corrected magnitudes, heliocentric and Hubble-diagram redshifts, and 1,701-square total covariance. The supplied loader uses the official cut zHD>0.01 and SHA-256 1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8 (data), abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc (covariance). It excludes Cepheid distances.
