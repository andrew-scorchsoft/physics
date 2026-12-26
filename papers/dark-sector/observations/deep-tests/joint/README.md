# Joint primary CMB, reconstructed lensing and acoustic distances

This calculation fits seven shared parameters to Planck 2018 primary CMB data, the ACT DR6 v1.2 lensing reconstruction and the DESI DR2 BAO distance vector. The fitted parameters are H0, physical baryon density, physical reference cold matter density, ln(10^10 As), spectral tilt, reionisation optical depth and the absolute Planck calibration. The calibration has the published Gaussian prior. The standard reference and each reconstructed radius have the same number of fitted parameters. Each change in the first three ordinary parameters reconstructs a compatible radial potential. The resulting comparison concerns a family of potentials. A fixed microscopic Lagrangian would require a different parameter exploration.

The primary result integrates photons, polarisation, baryons, massless neutrinos and the coupled scalar–dust perturbations with the supplied CLASS extension. The primary CMB spectra are lensed with the **linear** lens potential in both branches. The fit predicts ACT's ten bands with the cosmology-dependent normalisation and N1 corrections to the reconstruction from lensed TT, EE, BB, TE and convergence. It uses the release covariance and Hartlap correction without a free lensing amplitude. The DESI block uses the released correlated 13-element vector, native CLASS drag horizon, and distances from the exact matched Friedmann background. The likelihood adds the three blocks with zero cross-block covariance. ACT uses this approximation for primary-versus-reconstruction spectra at DR6 sensitivity. Covariances internal to each block are retained. Planck marginalises foreground and instrumental nuisance parameters in its published high-multipole compression. This run omits Planck CMB lensing, ACT primary spectra and external optical-depth priors.

The DESI comparison assumes the reported BAO acoustic-scale template transfers to the reconstructed family. An altered tracer transfer function can affect that compression. Massive neutrinos, variable helium fraction, curvature, running, isocurvature and primordial tensors are outside this fixed specification. The common Halofit test propagates an ordinary-cosmology nonlinear spectral correction from the linear standard joint fit to both families. In the primary block the correction is additive in lensed TT, TE and EE. In the ACT response it is multiplicative in convergence power and additive in the four lensed CMB spectra. The nonlinear spectrum of the interacting theory has yet to be calculated. Cost differences here are conditional profile comparisons, with no conversion to a detection significance, confidence limit or Bayes factor.

## Results

| Family | Planck primary and calibration | ACT reconstruction | DESI BAO | Total | Excess relative to standard |
|---|---:|---:|---:|---:|---:|
| Standard | 1005.23 | 16.73 | 11.29 | 1033.25 | +0.00 |
| Radius 64 | 1018.93 | 19.41 | 14.93 | 1053.27 | +20.02 |
| Radius 128 | 1007.53 | 17.32 | 12.17 | 1037.02 | +3.76 |
| Standard with transferred Halofit correction | 1003.56 | 14.00 | 10.99 | 1028.55 | +0.00 |
| Radius 64 with same correction | 1016.16 | 15.75 | 14.57 | 1046.48 | +17.93 |

Independent starts changed the native standard and radius-64 totals by 0.0174 and 0.0025 respectively. The smooth low-E convention gives a differential of +20.00 for radius 64 compared with +20.02 from the published floor. The three linear endpoints each retain at least 5.95 finite-difference parameter scales between the fit and the closest parameter bound. The flat reference uses zero neutrino mass as in the fixed benchmark.

## Reproduction

Use the siblings `boltzmann`, `likelihood`, `bao` and `lensing`. Rebuild the pinned CLASS release with the Boltzmann instructions, fetch/pack the Planck tables, and generate the compressed ACT response. The default ACT response path is `../cache/response.npz`. The command-line options set independent paths when needed. The BAO covariance and mean are verified against the hashes in the BAO evaluator. Dependencies are Python, NumPy, SciPy and the compiled CLASS executable.

Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`. From this directory run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python joint_profile.py --out linear
python refine.py linear refined
python make_starts.py crossed-starts.json reference=linear/weak_result.json weak=linear/reference_result.json
python joint_profile.py --iterations 5 --start crossed-starts.json --out crossed
python make_starts.py start128.json weak128=linear/reference_result.json
python joint_profile.py --models weak128 --iterations 4 --start start128.json --out radius128
python make_starts.py nonlinear-starts.json reference=linear/reference_result.json weak=linear/weak_result.json
python ../lensing/nonlinear_control.py ../boltzmann/class-reference linear/reference_best.ini halofit-control
python joint_profile.py --iterations 3 --start nonlinear-starts.json --out common-halofit --transfer halofit-control/linear__cl_lensed.dat halofit-control/halofit__cl_lensed.dat --transfer-primary
```

The local programme evaluates central differences of the compressed native spectra, jointly linearises the primary, ACT and distance predictions around each accepted point, and re-evaluates every accepted point using a fresh full CLASS run. The final iterations use a tighter perturbation tolerance and angular sampling through multipole 3100, with default numerical settings for local derivatives. The search interpolates between released low-E SimAll bins to obtain a smooth cost. The reported costs use the original release floor. The standard and radius-64 fits were independently repeated with initial parameter vectors exchanged. The stored costs are approximate local profile minima. Parameter ranges are explicit in `../likelihood/fit_spectra.py`.

`verify_joint.py` reopens the native spectra, independently assembles all three costs, and calculates the BAO distances a second time by reading the native CLASS background table. `check_calibration.py` examines the published SimAll discontinuities across the whole permitted calibration interval, with the cosmological parameters at the selected fitted point. Published `*_result.json` files and CLASS input INIs suffice to evaluate the quoted endpoints without repeating the optimisation.

## Primary sources

- [Planck 2018 likelihoods and power spectra](https://arxiv.org/abs/1907.12875).
- [ACT DR6 lensing cosmology, especially the reconstruction response and independence approximation](https://arxiv.org/abs/2304.05203).
- [DESI DR2 acoustic distance measurements and cosmological constraints](https://arxiv.org/abs/2503.14738).

To verify the published points directly, run `python restore_points.py joint_endpoints.json`. To include the nonlinear diagnostic, first generate its template exactly from the supplied `halofit_anchor.ini` with `python ../lensing/nonlinear_control.py ../boltzmann/class-reference halofit_anchor.ini halofit-control`. Then run `python restore_points.py joint_endpoints.json --halofit-pair halofit-control/linear__cl_lensed.dat halofit-control/halofit__cl_lensed.dat`. These reruns reconstruct the spectra and native drag radius from the recorded parameters and check each likelihood component against the committed numbers. Initial vectors for the secondary fits are also committed, since small differences between optimiser implementations can affect the final low-E table bin.
