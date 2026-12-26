# Bullet Cluster finite-encounter test

This is a measurement-level check of a conservative, effectively long-range dark force against the posterior for the Bullet subcluster's stellar and lensing centres. It does not infer a cross-section and makes no use of a conversion from ram-pressure or self-interacting-dark-matter drag. All trajectories are exploratory and conditioned on a prescribed, plane-of-sky encounter.

## Source and measurement

Rihtaršič et al. (2026) fitted 135 secure images of 27 spectroscopically confirmed source galaxies. Their V1 CANUCS Lenstool release includes 40,010 equally weighted posterior rows (4,001 generations × 10 chains), a cluster-centre prior uniform in the two sky coordinates, and the positions and lens parameters of the main components. The source treats the hot gas, the cluster galaxies, and the diffuse dark-matter halos separately. We take O3 as the diffuse subcluster H3 and the O6 position as the photometric centre of its brightest cluster galaxy (BCG3). The physical scale in the parameter file is 4.413024 kpc/arcsec. West and north are positive. No new lensed-image fit was performed. We use correlated lens parameters and centre coordinates from the published run. `merger_measurement.json` describes the full sample and `prepare_merger.py` constructs a deterministic 6,000-row subset in `merger_draws.npz` from the original release. The first 1,200 rows are stratified across the run. [Rihtaršič et al.](https://doi.org/10.1051/0004-6361/202659214) · [authors' data page](https://niriss.github.io/lensing.html) · [published data release](https://www.dropbox.com/scl/fo/vrat9opa0ik4nt9xjbkju/AFmi2G8cZ50dkzzYTBj_yac?rlkey=5v1uby7rl0oruag4ssewfn69k&dl=0).

The signed BCG minus halo positions have medians (+3.81, −0.51) kpc, with marginal 16th–84th-percentile intervals (+1.29,+6.57) and (−1.14,+0.26) kpc. Their displacement has median 3.90 kpc [1.69,6.63]. The same samples give a median diffuse halo core radius 49.39 kpc and Lenstool dispersion 690.14 km/s. The posterior correlation between that core radius and the compact BCG component's velocity dispersion is 0.872. The latter explicitly matters when assigning dynamical meaning to a lens centre. The source's `rc (arcsec)` is converted using the parameter-file angular scale, independently checked against its paired `core_radius` / `core_radius_kpc` quantities.

Cha et al. (2025) found 4.09 ± 0.63 and 17.78 ± 0.66 kpc offsets for different strong-only and strong-plus-weak free-form mass reconstructions. Those are different estimators applied to related observations and are not multiplied into the likelihood. The centroid of the *ensemble* of member galaxies also differs from a particular BCG centre. The ICM displacement responds to gas physics; the shock has a distinct speed from the dark halo. Springel & Farrar explicitly found ~2,600 km/s for the moving halo in a model with a shock near 4,500 km/s. They already studied stronger dark forces in merger simulations. [Cha et al.](https://arxiv.org/abs/2503.21870) · [Springel & Farrar](https://arxiv.org/abs/astro-ph/0703232) · [centroid and aperture sensitivity](https://doi.org/10.1093/mnras/stw2670).

## Dynamical model

Projected mass alone does not determine a 3D orbit. The reference orbit uses the three fixed, extended main-cluster dark components H1, H2 and H4 from each draw. The baseline sphericalises each lens profile, fixes its cut radius to the source value of 2,000 kpc, and treats all of this diffuse component as charged phase. For a circular dual pseudo-isothermal profile of core radius a, cut radius b and Lenstool dispersion σ, the Newtonian acceleration is

```
g(r) = −3 σ² b/(b−a) [b atan(r/b) − a atan(r/a)] r_vec/r³.
```

This is the enclosed-mass integral of Eq. (1) of the lens analysis, using σ₀²=(3/2)σ². The central restoring frequency satisfies ω²=σ²(1+a/b)/a². The ODE uses the full nonlinear function and a cancellation-safe central expansion. Its reference halo backwards orbit is anchored at the observed photometric centre, independently of the sampled halo displacement. Its present velocity points away from the mass-weighted centre of the three components at 2,600 km/s. We integrate back 1 Gyr, then evolve the displacement forward until observation. The reference radius in cosmological field space follows the actual designer solution throughout this finite interval; α(t)=2/x(t)² and κ(t)=−d ln m/dt are evaluated at the physical cosmic time of the encounter. At z=0.296 the two examples give α=0.4322,0.2233 and κ=0.0311,0.0249 Gyr⁻¹. The halo centres and their lensing mass profiles are frozen; cluster recoil, tidal stripping, gas and subhalo masses, cosmological clustering backreaction, and the host bulk velocity in the cosmic rest frame are omitted. We set the host rest frame equal to the scalar rest frame. The changing mass and extent of a real, live halo over the interval are further uncertainties.

Write H for the full-polar-charge reference subcluster centre, C for the luminous centre, δ=C−H, g for the three-source host field and h for the diffuse H3 restoring field. The implementation integrates

```
H¨ = (1+α)g(H) + κ Ḣ,
δ¨ = (1+qα)[g(H+δ)−g(H)+h(δ)] + (q−1)[α g(H)+κ Ḣ] + qκ δ̇.
```

The initial displacement is the small, instantaneous equilibrium displacement in the diffuse core; its initial relative velocity is zero. Coincident initialisation and a 1.3 Gyr lookback are separate stress tests. q represents the coupled inertia fraction of a compact luminous object whose constituents share an acceleration. Pure stars give q=0. In a BCG retaining its tightly bound dark subhalo q can be nonzero. The q=1 limit is an exact equal-acceleration control. The source lens model does not measure q. We neglect the backreaction of this tracer on the host and H3 and its finite stellar extent. This effective-body approximation cannot calculate how efficiently dark matter stays tied to the observed light.

The fiducial pericentre occurs about 0.23–0.24 Gyr before observation. Alternative speeds 2,000 and 3,500 km/s, two sky-plane direction changes of 12°, and distinct releases test its sensitivity. The conservative-force differential acceleration changes direction at passage, so a drag impulse is an unsuitable replacement. At zero coupling and q=1 we get exactly zero relative displacement with the prescribed initial conditions. Doubling the number of integration steps changes central-case median longitudinal offsets by <0.00001 kpc. The tests in `ellipsoids.py` replace all four halo profiles with a chosen positive-density triaxial deprojection. For measured lens ellipticity e, the squared major/minor axes are √[(1+e)/(1−e)] and its reciprocal, rotated by the measured angle, with the line-of-sight axis fixed at one. Their product is unity, giving the projected elliptical radius of Eq. (3). The standard homoeoid force integral uses Gauss–Legendre quadrature. It recovers the spherical-force check to 1.3×10⁻⁶ relative error; changing 20 to 32 nodes changes median predicted offsets by <0.0001 kpc. These runs demonstrate deprojection sensitivity, while a self-consistent merger simulation and mock lensing fit are needed for a model-wide inference.

## Observational comparison

The source employed a common uniform prior on the angular coordinates of H3 (x=175–195 arcsec and y=40–60 arcsec). Hold the original priors on all other lens parameters fixed. Replace the centre prior by a two-dimensional circular Gaussian of externally specified width s about each predicted offset, truncated and renormalised on the original coordinate box. The ratio of the new evidence to the same prescription centred on δ=0 is the ratio of posterior means of these two normalised Gaussian kernels. The source prior density cancels. This uses the joint lens posterior, including the correlations of the centre and diffuse-halo stiffness. Its validity is conditional on choosing the same centre estimator, the other original lens priors and this truncated Gaussian formation-scatter law. We report s=1,3,10 kpc as hypotheses, not measured estimates of the intrinsic scatter. `untruncated_log_overlap` gives the alternative simpler overlap statistic. ESS is the importance effective sample size for the numerator, without correcting for serial correlation. A split-row log-ratio gap reports sensitivity to sampled tails. The most extreme 1 kpc cases and triaxial likelihood tails have very low ESS and should not be quoted as exclusions. No Bayes factor here compares fully simulated gravity theories.

The primary input and outputs are derived from the [CANUCS V1 Bullet Cluster lens model](https://niriss.github.io/lensing.html) by Gregor Rihtaršič and collaborators, including JWST observations. The CC BY licence covers the article. We found no licence for the model files, so this folder stores only our calculations. Original article © the Authors 2026, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected and transformed numerical posterior columns, derived per-draw forces, and reweighted the resulting centre distributions. The upstream files can be regenerated directly at their public origin. Include the original study and release attribution when reusing these derivatives.

## Reproduction

Python 3.9+, NumPy and SciPy are required (Matplotlib for the figure only). The first two commands fetch the necessary public files, verify their SHA-256 digests and generate the local posterior subset used for the dynamics. The source map archive is unnecessary.

```sh
python fetch_posterior.py raw
python prepare_merger.py raw
OPENBLAS_NUM_THREADS=1 python bullet_encounter.py --draws 6000 --steps 260 --central
OPENBLAS_NUM_THREADS=1 python bullet_encounter.py --draws 1200 --steps 260
OPENBLAS_NUM_THREADS=1 python bullet_encounter.py --draws 1200 --steps 520 --central
OPENBLAS_NUM_THREADS=1 python ellipsoids.py
OPENBLAS_NUM_THREADS=1 python charge_profile.py
python plot_merger.py
```

## Conditional effective-charge result

At 3 kpc assumed scatter, the 6,000-draw ratios to the co-centred model are 0.027 and 0.245 at q=0, 0.405 and 0.882 at q=0.5, and 1.26 and 1.22 at q=0.9 for the two respective histories. A separate 2,400-draw scan integrates 21 evenly spaced effective charges with an illustrative uniform prior. The resulting ratios are 0.557 and 0.835. Using every other charge-grid point gives 0.555 and 0.833. At 10 kpc scatter the corresponding integrated ratios are 0.642 and 0.881. This exercise quantifies the response uncertainty in a fixed orbit. It supplies no external prior on q and gives no positive evidence for a scalar force. `charge_grid.csv`, `charge_summary.csv` and `merger_figure.pdf` report this scan.
