# Scalar acceleration, mass drift and the galaxy-velocity test

For the two prescribed v10 histories, a linear growing mode produces *more* differential acceleration than its scalar gradient alone. This concerns two different measurements. Cosmological redshift-space distortions probe a coherent galaxy velocity response. A warp probes different forces on co-moving galaxy components, projected relative to the disc. Each measurement requires its own transfer from the theory.

## Acceleration of a variable-mass particle

For $S_p=-\int m(\chi)\,ds$, projection of the mass gradient orthogonal to the particle four-velocity gives $u^\nu\nabla_\nu u^\mu=-(g^{\mu\nu}+u^\mu u^\nu)\nabla_\nu\ln m$. In subhorizon Newtonian gauge, at first order in perturbations and peculiar velocity, this becomes
$$
\dot{\mathbf u}_c+H\mathbf u_c=\mathbf g_{\rm met}+\mathbf g_5-Hd\,\mathbf u_c,\qquad
\mathbf g_5=-a^{-1}\nabla\delta\ln m,\qquad d=\frac{d\ln m}{d\ln a}.
$$
Ordinary baryons obey the geodesic equation with metric source alone. The split into gradient and velocity pieces uses the cosmological frame of the homogeneous scalar. Evaluating the projected scalar gradient directly in the galaxy rest frame includes both effects. For initially co-moving centroids the differential *external* acceleration is $\mathbf g_5-Hd\,\mathbf u_{\rm bulk}$. Relative velocity, finite restoring forces, tides and spatial offsets enter the subsequent internal response. A halo subject to this force on a fraction $q$ of its mass has a bulk acceleration anomaly $q(\mathbf g_5-Hd\,\mathbf u_h)$. The factor $q$ belongs to the whole-halo acceleration, while the external differential acceleration between the two constituent species carries unit weight.

Write $x=\chi/M_{\rm Pl}$, $N=\ln a$ and $h=H'/H$. The phase has $m\propto1/x$, hence $d=-x'/x$. The two fluids have number-density contrasts $D_i$, normalised coherent velocity divergences $V_i=-\nabla_x\cdot\mathbf u_i/(aH)=D_i'$, metric source $S=3(\Omega_bD_b+\Omega_cD_c)/2$ and phase source $F=3\Omega_cD_c/x^2$. Their equations are $V_b'+(2+h)V_b=S$ and $V_c'+(2+h+d)V_c=S+F$. Here $2/x^2$ is the unscreened, canonical **phase–phase** pairwise force relative to phase–phase Newtonian gravity. The gradient ratio $F/S$ also depends on baryonic and phase contributions to the total metric potential.

Both flat histories reproduce $H^2/H_0^2=0.3a^{-3}+0.7$, with $\Omega_{b0}=0.05$ and $\Omega_{c,\rm ref,0}=0.25$. At $a_i=0.25$ we set $x_i=1.2$ or $1.8$, $D_b=D_c=1$ and a common reference $\Lambda$CDM growing-mode logarithmic slope. The positive branch has $x'=[3\Omega_{c,\rm ref}(1-1/x)]^{1/2}$. The phases are adiabatic at the specified starting epoch; the theory's earlier transfer history remains unspecified. The high-wavenumber, smooth-radial and pressureless-phase limit is assumed. In an overdensity the sources $F,S$ and the growing velocities have the same sign, while $d<0$. The two force terms consequently reinforce.

| Present-epoch dimensionless quantity | $x_i=1.2$ | $x_i=1.8$ |
|---|---:|---:|
| $x(1)$ | 2.341 | 3.203 |
| Pairwise strength $2/x^2$ | 0.365 | 0.195 |
| Mass drift $d$ | −0.280 | −0.224 |
| Scalar gradient, $F/S$ | 0.277 | 0.129 |
| Mass drift for free phase, $-dV_c/S$ | 0.768 | 0.582 |
| Total free-phase anomaly, $(F-dV_c)/S$ | 1.045 | 0.711 |
| Drift/gradient for co-moving halo and disc, $-dV_h/F$ | 2.33 | 3.85 |

The last line assumes a bound object with fixed baryonic mass and phase particle number in the reference cosmic ratio, $q=5/(x+5)$ and $V_h=(1-q)V_b+qV_c$. It follows from the closed-parcel momentum equation with these inherited initial data. Its whole-halo anomalies are 0.629 and 0.381. The results for a homogeneous, scale-independent growing mode apply to a superposition only if the relevant Fourier modes share the same transfer, spatial filters and boundaries.

## Warp projection and a cancellation criterion

Let $\hat{\mathbf n}$ be the actual warp-sensitive direction and $\mathbf g_c^{N}$ the Newtonian acceleration of the phase sources under the same spatial kernel as the light scalar. The unscreened prediction is
$$
 a_\perp=\alpha\,\hat{\mathbf n}\cdot\mathbf g_c^N-Hd\,\hat{\mathbf n}\cdot\mathbf u_{\rm bulk},\qquad \alpha=2/x^2 .
$$
For a positive projected gradient, cancellation requires a negative projected velocity on this branch. As an illustration, if the projected unit-coupling phase field is $10^{-12}\ {\rm m\,s^{-2}}$ and $H_0=70\ {\rm km\,s^{-1}\,Mpc^{-1}}$, the required opposing velocities today are 575 and 383 km/s. A 300 km/s speed contributes $1.91$ and $1.53\times10^{-13}\ {\rm m\,s^{-2}}$. The assumed field is a scale example, not a galaxy measurement. An empirical example of the growing-mode alignment is the 2M++ reconstruction of the Local Group's peculiar motion, 540 ± 40 km/s and 10° from the CMB dipole. It does not supply the velocity of the warp sample. [Carrick et al.](https://doi.org/10.1093/mnras/stv547)

Nonlinear orbital velocities, uncorrelated or coherent bulk flows sourced beyond a reconstruction volume, group environments, different finite-range filters, and sample selection can all alter individual projections. Random internal dispersion is distinct from the bulk velocity in this expression. An unknown pseudorandom projection broadens a warp analysis and may alter its likelihood; it does not supply a coherent cancellation by assumption. Testing this effect in a warp catalogue requires the galaxy-by-galaxy vector velocity posterior in the scalar rest frame, the galaxy's disc orientation, the same external source field and a forward model of its internal response. A linear global enhancement factor cannot replace these.

## Application to an observed Euler-statistic compression

Grimm, Bonvin and Tutusaus reconstruct the ratio of an observed galaxy velocity acceleration to the metric source from 22 growth-rate measurements and four DES Y3 Weyl amplitudes. Their fitted parameter assumes the friction correction is negligible. The *measured combination* in our normalisation is
$$
 \Gamma_{\rm app}=\frac{V_g'+(2+h)V_g}{S}-1.
$$
For our histories it equals zero for a freely falling baryonic tracer, $(F-dV_c)/S$ for the free phase and $q(F-dV_h)/S$ for a conserved inherited halo. The viscous-looking term is significant in these benchmarks, so one must use the whole combination. This probe reuses DES Y3 Weyl measurements and standard RSD inputs. It cannot be multiplied with previous checks using those data.

We propagated each model's noiseless velocities through the authors' four-knot cubic fit at the 22 actual redshifts with their covariance, evaluated its derivative at the four DES redshifts, and used the analysis's fiducial $\Omega_m=0.3111$ for the explicit Hubble derivative. Four not-a-knot cubic knots generate a single global cubic, so the fit is an exactly linear, covariance-weighted polynomial calculation. It is a transfer through the released growth-rate compression. A full reanalysis would also propagate background conversions in the underlying clustering and lensing likelihoods, the power-spectrum template, all sample-specific selection effects and tracer responses.

| Fixed tracer hypothesis | Matched $\Lambda$CDM | $x_i=1.2$ | $x_i=1.8$ |
|---|---:|---:|---:|
| Freely falling baryon | 2.59 | 2.56 | 2.53 |
| Inherited halo at reference composition | 2.59 | 31.08 | 13.17 |
| Free phase | 2.59 | 70.47 | 34.00 |

Entries are four-bin covariance-weighted squared discrepancies using the published Supplementary Equation 1. The observed values from the authors' Figure 2 file, after subtracting the unit GR term, are −0.0876, +0.0397, −0.0100, +0.1499 at $z=0.295,0.467,0.626,0.771$. The inherited-halo transfer predicts 0.651, 0.649, 0.701, 0.780 for $x_i=1.2$ and 0.376, 0.362, 0.391, 0.443 for $x_i=1.8$. Neither the difference between these two fixed-model fits nor the number of bins is a model-wide posterior or survey detection significance. The baryon case has a geodesic Euler equation despite changes in its individual growth and lensing amplitudes.

## Controls, source and reproduction

- The released covariance and four measured means reproduce the paper's constant-response diagnostic, $-0.071\pm0.142$. Independently applying the cubic reconstruction to the measured data reproduces each Figure 2 central value within 0.0043. The archived figure errors differ slightly from the published covariance diagonal. Keeping its correlations and rescaling to those errors changes inherited-halo scores to 31.83 and 13.48.
- The exact uncompressed growing-mode quadratics are 36.19 and 15.77 for inherited halos, compared with 2.51 for a zero Euler anomaly. A nine-point grid varying the initial phase contrast by ±20% and both logarithmic rates by ±30% gives respective ranges 33.46–38.37 and 14.20–17.07 for this exact comparison. Symmetric finite differencing of each tracer velocity independently verifies the force decomposition to better than $2\times10^{-8}$.
- An optional diagnostic profiles one common perturbation amplitude across the 22 released growth rates and four Weyl measurements, keeping the original covariance blocks and assuming zero cross-survey covariance, shared early transfer shape, standard survey calibrations and a single tracer prescription over all redshifts. The scores are 17.37 for the reference and 155.81/151.38 for the inherited halos. Allowing separate amplitudes for growth and lensing gives 17.12 and 18.69/21.81. This identifies the relative normalisation as the dominant discrepancy; it is particularly sensitive to early-time calibration and heterogeneous velocity tracers. The JSON also includes a check dropping $z<0.05$. All these diagnostics reuse the same observations.
- Run **python velocity_transfer.py** with NumPy and SciPy to regenerate velocity_results.json from grimm_inputs.json, grimm_figure2.txt and grimm_cov.csv. The supplementary covariance was transcribed from Supplementary Equation 1 of arXiv:2502.12843v2. The other two files can be regenerated with **python extract_grimm.py source.zip** from the authors' versioned Zenodo archive (SHA-256 2bd9c5a528ef6d06e3f6627fe347570577b3245f6595238e3242270d988f8d0f). The extractor reads numeric literals without running the archived notebook. [Data release](https://doi.org/10.5281/zenodo.17078450) · [Primary paper](https://doi.org/10.1038/s41467-025-65100-8) · [Versioned preprint](https://arxiv.org/abs/2502.12843v2)
- The varying-mass force and velocity terms in coupled quintessence have established prior treatments in N-body dynamics. The calculations above apply those terms to the specified v10 histories. [Baldi et al.](https://arxiv.org/abs/0812.3901) · [Baldi](https://arxiv.org/abs/1012.0002)
