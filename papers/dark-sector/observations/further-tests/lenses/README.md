# Six strong lenses and an expansion history hidden from all time-delay distances

This analysis evaluates the public six-lens H0LiCOW XIII distance likelihood on seven previously fixed matter-exchange backgrounds. It then constructs a rolling inverse-mass scalar on a known geometric degeneracy and checks which distances can distinguish it. The assumptions are flat FLRW, minimally coupled visible matter and photons, standard geometric optics, and the lens-mass and kinematic models used to infer the published distances. The scalar construction is a late-time homogeneous example. A galaxy's halo profile or the source of dark matter is not determined by these distances.

## The measurements and likelihood

[H0LiCOW official data and lens-by-lens publication credits](https://shsuyu.github.io/H0LiCOW/site/h0licow_data.html) include the original measurements by Suyu et al. (2010, 2014), Jee et al. (2019), Chen et al. (2019), Wong et al. (2017), Birrer et al. (2019), and Rusu et al. (2020), with the combined inference by [Wong et al. (2020)](https://doi.org/10.1093/mnras/stz3094). The likelihood definitions and data-column order follow [Taubenberger and Suyu's MontePython implementation](https://doi.org/10.5281/zenodo.3632967) at [commit 57cf973](https://github.com/shsuyu/H0LiCOW-public/tree/57cf97357e16a94ba0065472bd4185cfbc604aa3). Six time-delay distances and four kinematic deflector angular-diameter distances enter the joint likelihood. The same systems recur in the two columns below. The second column adds kinematic information and must not be added as an independent likelihood to the first.

| Lens | Lens/source z | Public posterior |
|---|---|---|
| B1608+656 | 0.6304 / 1.394 | Release's product of shifted lognormals for both distances |
| J1206+4332 | 0.745 / 1.789 | 67,570 (time-delay, deflector) pairs |
| WFI2033−4723 | 0.6575 / 1.662 | 693,105 weighted time-delay samples |
| HE0435−1223 | 0.4546 / 1.693 | 300,000 time-delay samples |
| PG1115+080 | 0.311 / 1.722 | 3,626,960 (deflector, time-delay) pairs |
| RXJ1131−1231 | 0.295 / 0.654 | 500,000 (deflector, time-delay) pairs |

At each fixed shape, we profile one common physical H0 with no external calibration. We use the team's Scott-bandwidth Gaussian KDE prescription (full chains, weights, and 2D covariance). A grid in whitened coordinates locates the H0 optimum, followed by direct, unbinned KDE optimisation and final per-lens evaluations. The grid-versus-direct deviance discrepancy is recorded for inspection. Fixed-Ω ΛCDM gives a joint profile H0 of 73.916 km/s/Mpc at Ωm=0.297462. Wong et al.'s published 73.3 is a posterior median with different parameter treatment. The absolute calibration here inherits the historical lens-mass models. [TDCOSMO 2026](https://arxiv.org/abs/2610.14781) analyses 11 lenses with an updated hierarchical mass-profile and kinematic model. These overlapping analyses cannot be treated as separate surveys.

## Fixed constant-potential comparison

The seven (η, Ωm) pairs, including polar radius η=M/χ0, are the previous BAO supplement's point predictions in desi_training.csv. Each has constant radial potential, χ-dot(t0)=0, Ωb=.05, and all nonbaryonic matter in the pressureless phase. H0LiCOW data were absent from that fit. The joint lens Δ(−2 log L) values at η=0, .1, .2, 1/3, .5, 1, 2 are 0, −.101, −.288, −.445, −.477, −.325, −.184. These distances supply little discrimination for the tested shapes. This is a fixed-shape comparison with H0 profiled in each case, without a DESI likelihood, parameter-volume weighting, or model-selection significance.

## An exact matched pair

Let R be dimensionless comoving distance and E=H/H0, with R′=1/E. In a flat universe

    DΔt = (c/H0) / (1/R_l − 1/R_s)
    D_d = (c/H0) R_l/(1+z_l).

Define s=1+γR, Rγ=R/s and Eγ=E s². On intervals with s>0, all DΔt at all lens/source redshifts agree identically at fixed H0, since 1/Rγ=1/R+γ. The deflector distance instead changes by 1/s_l. This cosmological distance transformation appears explicitly in [Bernstein (2006), eq. 32](https://doi.org/10.1086/498079) in the setting of weak lensing. [Collett, Montanari & Räsänen (2019)](https://doi.org/10.1103/PhysRevLett.123.231101) apply the FLRW distance sum rule to strong time delays and supernovae. The mass-sheet degeneracy concerns changes to a given lens mass distribution and its Fermat potential, a different operation reviewed by [Birrer et al. (2024)](https://doi.org/10.1007/s11214-024-01079-w). No geometric priority is claimed.

For a flat ΛCDM reference E²=Ωm u³+1−Ωm, u=1+z, set X=χ/M, b=Ωb=.05, d=Ωm−b and X(0)=X0=5. Let m=m0 X0/X and ρphase/(3M²H0²)=d u³ X0/X. With positive γ solve

    K² = 2u Eγ Eγ′ − 3u³(b+dX0/X)
       = 3Ωm u³ s⁴ + 4γu E s³ − 3u³(b+dX0/X)
    X′ = K/(u Eγ)
    U/(3M²H0²) = Eγ² − u³(b+dX0/X) − K²/6.

Positive γ yields K²>0 along the increasing-X solution, because s≥1, X≥X0, and the middle positive term remains. Thus X is monotone and the reconstructed potential is single-valued on the sampled interval. This construction uses a free U and rolling present-day field, in contrast to the constant-potential comparison above. Distances alone leave X0 undetermined. The mass ratio and background quoted below use X0=5, Ωm=.2974618194 and the averaging regime. The absolute phase mass can be chosen high enough that the local WKB ratios are small. Initial misalignment and early-Universe consistency require separate assumptions.

| γ | Hγ/Href at z=1.789 | m(z)/m0 there | Change in D_d over six lens z | Joint lens Δdeviance | Fixed-Ω SN Δχ² |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 | 0 | 0 |
| .05 | 1.11694 | .87184 | −1.36% to −2.99% | −.128 | +.016 |
| .1 | 1.24034 | .83621 | −2.67% to −5.80% | −.166 | +24.872 |
| .2 | 1.50655 | .79513 | −5.21% to −10.97% | +.059 | +140.725 |
| .5 | 2.46031 | .73757 | −12.08% to −23.55% | +3.420 | +901.582 |

Only four of the six deflectors supply a measured D_d. Their endpoint range includes the quoted extremes (RXJ1131 and J1206). The .05 and .2 models still accelerate today with q0=−.454 and −.154. At γ=.75 and 1 the joint lens Δdeviance reaches 8.198 and 14.837 respectively. These are pointwise ratios relative to γ=0, not confidence limits. All tested time-delay-only values agree to <5e−14 in deviance. Independent direct integration of Eγ gives the same six DΔt within 6e−11 in fractional distance.

## Supernova check

[Pantheon+ cosmological constraints](https://doi.org/10.3847/1538-4357/ac8e04) and its [public cosmology data](https://github.com/PantheonPlusSH0ES/DataRelease/tree/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR) provide an independent distance shape observable. This is a new transform applied to an already-studied published dataset, not a new supernova measurement. We retain 1,587 light curves of 1,470 unique supernova IDs with 0.01<zHD≤1.789, restrict the full statistical-plus-systematic covariance to exactly those rows, symmetrise the release's rounded matrix, and profile one common magnitude offset. Theory is 5 log10[(1+zHEL)Rγ(zHD)] plus that offset. This sample reaches zHD=1.69706, and no Cepheid calibration enters. A 32-node Gauss–Legendre inner integral obtains the reference distance. The summary table holds Ωm fixed. In the secondary SN-only fit we let Ωm vary from .05 to .8 for each γ and recompute the corresponding reference E. At γ=.2, best Ωm=.09684 and Δχ²=−.225 against independently profiled SN ΛCDM, illustrating the leverage of a matter-density assumption. At γ=.3, the fit reaches the lower boundary .05 with Δχ²=12.389. At that boundary d=0; it is the limiting value as positive phase abundance approaches zero. SN and lens scores appear separately, without a combined significance. Agreement on these selected data cannot establish full cosmological viability.

## Reproduce

Python 3.10+, NumPy, SciPy and git are required. These commands download the six immutable lens files and both Pantheon+ files, checking upstream lens git-blob IDs and supernova SHA-256. The fetch is around 140 MB depending on transport compression. No public chain data are bundled.

    python fetch_inputs.py data
    OPENBLAS_NUM_THREADS=1 python lens_test.py data/lenses
    OPENBLAS_NUM_THREADS=1 python validate_lens.py data/lenses
    OPENBLAS_NUM_THREADS=1 python sn_crosscheck.py data/pantheon

The lens script uses the original background solver and preceding training CSV distributed here. lens-results.csv contains all per-lens differences (per-lens terms are evaluated at each model's common best H0); designer.json reports the numerical reconstruction. validation.json checks the exact weighted and two-dimensional kernels against scipy.stats.gaussian_kde, and evaluates the scalar equation independently with fourth-order derivatives. For the six positive examples the worst dimensionless scalar residual, normalised by the sum of magnitudes of the terms, is 5.8e−10. Absolute log-density differences are <2e−13. The example measures of H/m and |m-dot|/m² use H0=73 km/s/Mpc and m0=10⁻²² eV only to test scale separation. sn-crosscheck.csv records the fixed- and refitted-matter results, intercept-profiled in both cases.
