# A lensing test of v10 with a shared expansion history

## Data

Tutusaus, Bonvin & Grimm (2024), [Nature Communications 15, 9295](https://doi.org/10.1038/s41467-024-53363-6), use Dark Energy Survey Year 3 galaxy clustering and galaxy–galaxy lensing to reconstruct the dimensionless Weyl-potential amplitude Ĵ at four mean lens redshifts. Their pipeline fits an independent galaxy density bias per bin. It does not require an assignment of galaxy velocity to the baryonic or interacting matter component. The primary case here uses their conservative lensing scale cut of 21 Mpc/h and their wide cosmological priors, without adding Planck priors. All four reductions refer to the same galaxies. They must not be combined as independent data.

The [authors’ release](https://github.com/itutusaus/cosmosis_weyl/tree/2e438b2a575ae07c2ade1f4cb6e31a8db2520b24/chains) contains the PolyChord weighted samples. We take the four Ĵ columns and the weight of each posterior sample, normalise the weights and compute the four-dimensional mean and population covariance. The authors used broad uniform priors on Ĵ. The resulting Gaussian is a summary of their marginal posterior, which integrates over cosmological and observational nuisance parameters. Its quadratic score is an approximate shape comparison. We also approximate the density of the original posterior using Gaussian kernels. Neither score is a survey likelihood or a Bayes factor.

| Redshift | Ĵ, conservative no-Planck case | LCDM | v10, initial ratio 1.2 | v10, initial ratio 1.8 |
|---|---:|---:|---:|---:|
| 0.295 | 0.3350 ± 0.0302 | 0.3247 | 0.3187 | 0.3160 |
| 0.467 | 0.3259 ± 0.0363 | 0.3547 | 0.3576 | 0.3585 |
| 0.626 | 0.4327 ± 0.0633 | 0.3697 | 0.3811 | 0.3860 |
| 0.771 | 0.3704 ± 0.0803 | 0.3748 | 0.3937 | 0.4025 |

The predicted columns use one amplitude per model, fitted jointly to the four bins. Marginal means and errors independently round to the authors’ published Table 1. In this case the file contains 20,353 rows, with an effective count 5,722 from the posterior weights.

## Equations and conditions

All three examples use a flat background with current reference baryon, cold-matter and constant-density fractions (0.05, 0.25, 0.70). From $a_i=0.25$ in the two designer examples, set $b=M=1$, $x=\chi/M$, $x_i=1.2,1.8$, and $x'=\sqrt{3\Omega_c^{\rm ref}(1-1/x)}$. Primes here mean derivatives with respect to $N=\ln a$ and fractions vary with epoch. Then $\Omega_\theta=\Omega_c^{\rm ref}/x$, $d= d\ln m/dN=-x'/x$ and $\beta=M\,d\ln m/d\chi=-1/x$.

On subhorizon scales small compared with the radial force range, the scalar field mediates an additional attraction between phase particles. Write $h=d\ln H/dN$, $S=\tfrac32(\Omega_b\delta_b+\Omega_\theta\delta_\theta)$, and use the phase **number-density contrast**. Its difference from its energy-density contrast from a perturbed local mass is subleading in the high-k limit. The nonrelativistic particle momentum $a m v$ supplies the mass-drift friction term, and the canonical radial field's static Poisson response supplies the attractive $2\beta^2$ enhancement of phase self-attraction. The linear system is

$$
\delta_b''+(2+h)\delta_b'=S,\qquad
\delta_\theta''+(2+h+d)\delta_\theta'
   =S+3\beta^2\Omega_\theta\delta_\theta .
$$

The radial field's stress perturbation is subleading at high k; photons and baryons are minimally coupled. Thus the metric Poisson source, and hence the predicted shape of the authors' Ĵ, is $t(z)=\Omega_b\delta_b+\Omega_\theta\delta_\theta$, with a free positive normalisation. In the ordinary cold-matter limit this reduces to the authors’ Eq. (10). Free galaxy density bias per bin is applicable here because all retained density perturbations are proportional, in Fourier space, to one shared initial random mode. Galaxy velocities enter none of these templates.

The main seeds have $\delta_b=\delta_\theta=1$ and equal logarithmic growing-mode rate from the reference cosmology at redshift three. The v10 paper specifies only the late background. A viable early model must generate the standard GR/CDM transfer shape assumed in the DES compression and patch to these illustrative scale-independent perturbation seeds. A primordial amplitude is not fixed in this exercise. Ignored effects include nonlinear scalar/halo dynamics, additional entropy modes, angular-window refitting, neutrino perturbations (the DES extraction fixes total mass to 0.06 eV) and deviations from the authors’ fiducial nonlinear boost. The DES nonlinear cut suppresses such effects without eliminating them. The authors evaluate their bin amplitudes at mean lens redshift. For the illustrative band $0.02\le k/(h\,{\rm Mpc}^{-1})\le0.2$, $a=0.25$ to 1, the maximum $|U_{,\chi\chi}+nm_{,\chi\chi}|/(k/a)^2$ is 0.00112 across both cases. The maximum ultralight phase pressure correction divided by $H^2$ is below $3\times10^{-15}$, taking $m(a=1)=10^{-20}$ eV and $H_0=70$ km/s/Mpc. DES angular modes are not exactly confined to this illustrative band.

## Fit and checks

For data vector $j$, covariance $C$, and template $t$, set $A=(t^TC^{-1}j)/(t^TC^{-1}t)$; report $(j-At)^TC^{-1}(j-At)$. At fixed templates there are four shape points and one normalisation. Each template receives the same amplitude freedom.

| Same-data extraction | Reference LCDM | v10, initial ratio 1.2 | v10, initial ratio 1.8 |
|---|---:|---:|---:|
| Conservative, no Planck prior | 2.462 | 2.728 | 2.928 |
| Conservative, Planck early priors | 2.323 | 2.499 | 2.664 |
| Standard cuts, no Planck prior | 4.339 | 5.937 | 7.007 |
| Standard cuts, Planck early priors | 2.652 | 3.866 | 4.790 |

After profiling the amplitude, the model predictions for the redshift-0.771 to redshift-0.295 amplitude ratio are 1.154 (reference), 1.235 (initial radius ratio 1.2) and 1.274 (1.8). These are genuinely distinct fluctuation shapes even though the three expansion histories agree exactly. The conservative data resolve none of these differences convincingly. The model with the smallest score is the reference in all four cuts.

* Weighting the conservative samples by a Gaussian window of width 0.01 centred on the specified background value $Omega_{m,\rm ref}=0.30$ gives scores 2.412, 2.726 and 2.950. The unweighted-in-$Omega_m$ result is primary.
* Varying the phase-to-baryon seed contrast through 0.8, 1.0 and 1.2 and the common logarithmic seed rate from 0.7 to 1.3 times the reference gives 2.690–2.778 and 2.851–3.030 for the two designer templates.
* The reference perturbation solver reproduces the analytic growing-mode integral. Tightening the integration tolerance by a factor of ten changes the predictions by less than one part in $10^8$.
* A four-dimensional Gaussian-kernel profile of the original conservative posterior, with covariance-whitened kernel widths 0.30 to 0.55, gives differences in minus twice the log density relative to the reference of 0.19–0.27 and 0.32–0.46. These bandwidths are alternative smoothings of the same posterior.
* These numbers do not measure an entanglement origin, test the full v10 family, calibrate a primordial amplitude, or count as a discovery. The two radius values were already fixed in v10 Fig. 1, before this comparison.

## Reproduction

With Python 3, NumPy and SciPy, run `python weyl_growth.py` using the adjacent `weyl_moments.json`. To rebuild the covariance from primary sources, download the four MagLim posterior files from the pinned release above, run `python weyl_growth.py --chains PATH_TO_CHAINS`, and compare the output with `weyl_results.json`. The program checks the SHA-256 digest of all four inputs before processing them. For the uncompressed cross-check, run `python weyl_posterior_check.py PATH_TO_NOPRIOR_PESS_FILE`.
