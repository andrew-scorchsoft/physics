# Out-of-sample supernova distances for the previously fixed polar branch

## Source, run and checks

Use Python 3.10 or later with NumPy and SciPy. In this directory run:

```sh
OPENBLAS_NUM_THREADS=1 python supernova.py --download
OPENBLAS_NUM_THREADS=1 python validate_supernova.py
```

The network is used only by the first command if a data file is absent. For an offline run, place the two pinned files in `data/` using the local names in the table below and omit `--download`. Both programs verify SHA-256. The two background inputs `desi_training.csv` (sha256 f94db65d55ee062ef8adc4176193ac19a65a29ca77e0d9560baa52d4feabdfac) and `branch_bao.py` (a6d087b5136c98b07a73894b199b4b98c545cb9a9832bd721c7d3351247a174b) are the previous observational supplement's DESI DR2 model profiles and ODE implementation. The external comparison keeps these point predictions fixed. No DESI likelihood is added to the supernova likelihood.

The public Pantheon+ cosmology-only selection, data ordering and magnitude definition follow the [collaboration's likelihood at this commit](https://github.com/PantheonPlusSH0ES/DataRelease/blob/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/5_COSMOLOGY/cosmosis_likelihoods/Pantheon%2B_only_cosmosis_likelihood.py). The [official data publication](https://doi.org/10.3847/1538-4357/ac8e04) reports a flat-ΛCDM SN-only matter fraction of 0.334 ± 0.018. Our profile estimate is 0.33158.

All inputs use commit `82af1443540fa9e046c317545c9b93cbbad573f8` in [PantheonPlusSH0ES/DataRelease](https://github.com/PantheonPlusSH0ES/DataRelease/tree/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR).

| Upstream file | Local filename | SHA-256 |
| --- | --- | --- |
| Pantheon+SH0ES.dat | sn.dat | 1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8 |
| Pantheon+SH0ES_STAT+SYS.cov | cov.dat | abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc |

`design.md` records the comparisons selected before the fits in this session. The separate same-Ω matter-shift calculation in `validate_supernova.py` is a diagnostic decomposition prompted by the result. This is an exploratory project using already-published data and an already-investigated cosmological model. The word “held out” here means excluded from the preceding BAO fit or chosen comparison. There is no claim that the surveys or their observational systematics are strictly statistically independent.

## Likelihood and cuts

Use the official zHD > 0.01 selection, giving 1,590 light curves (1,473 unique CID values) from a 1,701-row release. Their zHD range is 0.01016 to 2.26137. Use the corrected apparent magnitude m_b_corr and the full statistical-plus-systematic covariance, restricted to the same rows and columns. Use each row's zHEL in t = 5 log10[(1+zHEL) integral from 0 to zHD of dz/E(z)]. Add one free magnitude intercept to t. Neither SH0ES Cepheid distances nor an external H0/M_B calibration enter the model. Finite release rounding produces tiny asymmetries in C (maximum 3.0e-8 mag²). We use (C + Cᵀ)/2. Direct calculation with the nonsymmetrised source matrix changes the two headline χ² scores by less than 5e-12.

Whiten with the Cholesky factor L of the appropriate covariance block. Let u=L⁻¹1 and r=L⁻¹(m_b_corr−t). Profile the intercept as (u·r)/(u·u). The reported χ² is the squared norm of r after subtracting this projected intercept. Because C and the intercept direction are common to each comparison, flat-prior intercept marginalisation gives the same Δχ². Neither Ωm nor U is retuned in the primary external test. The secondary test separately fits Ωm in [0.05,0.80] at every fixed radius; the solver brackets all local grid minima and checks both endpoints. Ωb=0.05, constant U, chi-dot today=0, and all nonbaryonic cold matter in the phase are fixed as in the BAO supplement.

## Results

All entries compare to the corresponding selected sample's ΛCDM reference under the same fitting rule. The two ΛCDM χ² on all light curves are 1,406.61 (DESI-trained matter abundance) and 1,402.92 (supernova-profiled matter abundance). The first column of penalties tests externally fixed distance shapes, including their different matter densities.

| χ0/M | Fixed DESI Ωm | Full SN Δχ², external | Full SN Δχ², refit Ωm | z ≤ 1 SN Δχ², external | z ≤ 1 SN Δχ², refit Ωm |
| ---: | ---: | ---: | ---: | ---: | ---: |
| ∞ | 0.29746 | 0 | 0 | 0 | 0 |
| 10 | 0.28460 | 3.378 | 0.055 | 4.140 | −0.015 |
| 5 | 0.25569 | 15.319 | 0.243 | 17.344 | −0.058 |
| 3 | 0.21670 | 42.170 | 0.771 | 44.662 | −0.152 |
| 2 | 0.18118 | 79.207 | 1.944 | 80.485 | −0.306 |
| 1 | 0.13007 | 158.067 | 7.899 | 153.800 | −0.682 |
| 0.5 | 0.09820 | 224.771 | 21.155 | 214.343 | 0.177 |

At the previously highlighted five-Planck radius, the external penalty is 15.319. Moving the reference ΛCDM matter fraction alone from 0.29746 to 0.25569 costs 15.743. Switching to the polar dynamics at that same lower fraction recovers 0.424. These are an exact path-dependent decomposition. A supernova-only fit to both models instead gives Ωm = 0.33158 (reference) and 0.32974 (five-Planck model), separated by only 0.243 in minimum χ². A formal model comparison with uncertain BAO parameters would require integrating or jointly fitting the full likelihoods. These point-prediction comparisons do not provide a discovery significance.

## Redshift and shape diagnostics

For the preset z=1 split, the 25 upper-redshift light curves have an incremental fixed-shape Δχ² of −2.025 conditional on the other 1,565 rows. They lessen the total penalty of 15.319. The check uses both covariance cross-blocks, and propagates the intercept uncertainty fitted to the lower block. Given low residual r_l=m_l−t_l, set A=C_hl C_ll⁻¹ and v=1_h−A1_l. The predictive residual is r_h−Ar_l−v b_l, with covariance C_hh−A C_lh+vvᵀ/(1_lᵀ C_ll⁻¹1_l). The two high-block scores are 19.314 and 17.290. Their difference independently reproduces the full-sample contrast minus the low-sample contrast to <1e−7. The two samples overlap and are not independent pieces of evidence.

For the single preselected five-radius template d=t_polar−t_LCDM, in the whitened space project out the nuisance intercept using P=I−uuᵀ/(uᵀu). With v=P L⁻¹d and residual r_0=P L⁻¹(m−t_LCDM), the signed projection is Z=(v·r_0)/||v||. In a Gaussian experiment with the reference prediction and fixed covariance, Z has a standard normal null distribution. The full data give Z=−1.931 and ||v||=2.434. The measured residual points opposite the proposed distance shift. The identity Δχ²=||v||²−2||v|| Z exactly reproduces +15.319. The sign or local Z for a prescribed template is not evidence for an exchange process or an opposite physical branch. There is no search for a redshift of transition. We estimate no trials correction or population-wide probability. Exact free-potential histories that share the same expansion give identical templates in this test.

`supernova-results.csv`, `supernova-diagnostics.json` and `supernova-checks.json` contain the machine-readable output. The independent evolution in the redshift variable and direct ΛCDM quadrature check the background solver.
