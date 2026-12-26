# Planck primary CMB likelihood of the weak reconstruction

This directory fits a fully coupled CLASS prediction for the weak negative-speed solution against real Planck 2018 temperature and polarisation data. The reference is flat ΛCDM with the same assumptions about radiation, helium and the primordial spectrum. The primary fit excludes external distance and lensing-reconstruction data. The lowest-multipole temperature and polarisation data are included throughout.

## Measurements and score

* **High multipoles.** Plik-lite v22 combines 215 TT bins (30–2508) with 199 TE and 199 EE bins (30–1996). Apply the released window weights to the theoretical angular power spectra and evaluate the joint Gaussian with its 613×613 covariance. The compressed product marginalises the Plik foreground model. It retains the common Planck calibration.
* **Low multipoles.** Commander uses the tabulated Gaussianising transformations, their Jacobians, covariance and reference offset for TT at 2–29. SimAll uses the released 28 one-dimensional EE probability tables. The optimiser interpolates across adjacent table entries. Every reported score uses the released discrete index. The Gaussian prior on the calibration is 1 ± 0.0025 and the angular spectra are divided by its square.
* **Independent checks.** The Prince–Dunkley distributed test spectrum returns the published joint high-ℓ log-likelihood −291.33481235418 and marginal TT result −101.58123068723. The Commander and SimAll translations agree with the pinned native Cobaya implementations to below 2×10⁻¹³ in −2 log likelihood. The native validation outputs are in `validation.json`.
* **Profile.** The reference and weak branch are fitted separately at the common seed. Optimisation uses central-difference model derivatives, bounded local likelihood optimisation, backtracking and fresh CLASS spectra at every accepted point. Every reported fit reruns CLASS at tighter settings through ℓ=3100. The four-parameter case holds the dimensional potential and background fixed. The seven-parameter case refits the three background quantities and reconstructs a new potential in the prescribed family. The optimisation finds local profiles. Finite iteration and solver precision are visible in `*_trace.json`; no posterior sampling or global optimality certificate is implied.

The ordinary-parameter boxes are H₀ in [55,80] km/s/Mpc, ωb in [0.018,0.026], ωc,ref in [0.095,0.15], ln(10¹⁰As) in [2.85,3.3], ns in [0.89,1.05], τ in [0.018,0.12] and calibration in [0.975,1.025]. All reported points are interior. Each uses Tcmb=2.7255 K, massless neutrinos with N_ur=3.035, YHe=0.2454, a pivot of 0.05 Mpc⁻¹, Newtonian gauge, linear-theory sources with CMB lensing, and common weak-branch coordinates x₀=64, F₀=0.999. The fractional phase abundance against the reconstruction reference is F₀; ωc,ref denotes reference dust in the background generator.

## Temperature-trained check

`temperature_holdout.py` optimises the seven ordinary parameters using the *marginal* 215-bin TT Gaussian within the joint Plik-lite release, the low-ℓ TT and EE likelihoods, and calibration. The two cosmologies start at the same pre-specified seed. During training the high-ℓ TE and EE measurements have zero weight. The test scores the remaining 398 bins conditional on the measured TT residual using the released cross-covariance and its Schur complement. Ordered Cholesky whitening independently reproduces the same conditional score. The training scores are 624.56 and 626.63 (reference, weak), and the held-out conditional scores are 381.39 and 383.57. This is a plug-in prediction evaluated at fitted parameters, with foreground information inherited from the released joint compression. It omits posterior uncertainty of the fitted parameters. It is a split of the same Planck data, so its scores must not be added a second time to the primary fit.

## Files

`primary_comparison.csv` gives the principal comparisons. `precision/results.json` gives fitted parameters, individual likelihood contributions and conditional high-ℓ components. Separate TT, TE and EE marginal χ² entries need not sum to the joint result. `holdout/*_prediction.json` gives the conditional splits. `primary_section.tex` contains the manuscript text. `primary_bandpowers.pdf` displays the measured residuals and differences between the model predictions, divided by each bin's marginal standard deviation for display. All likelihood calculations use the full joint covariance.

After regeneration, `precision/*_native.dat` contains raw CLASS spectra at the four tight fits. For primary spectra the columns are ℓ, dimensionless Dℓ TT, EE, TE, BB, φφ, Tφ, Eφ. Multiply the CMB temperature/polarisation Dℓ values by (2.7255×10⁶)² for μK². For the lens auto-spectrum CLASS supplies ℓ(ℓ+1) Cℓφφ /(2π) in its native `class` format. Apply the lensing conversion before comparison with convergence power. The primary calibration is a measurement nuisance and is absent from these spectral files.

## Reproduction

Use Python 3, NumPy, SciPy and Matplotlib. Build the companion modified CLASS v3.3.4 first, using its `rebuild.py`. Substitute the location of that build below. The fetch and pack commands below generate `planck2018.npz` from the archived measurements and preserve all table entries used in the likelihood. If downloading the original files, the fetcher checks eight SHA256 hashes against the immutable manifest before packing.

```bash
python fetch_planck.py
python pack_planck.py
python validate_sources.py /tmp/planck-native-check
export OPENBLAS_NUM_THREADS=1
binary=/path/to/boltzmann/class-ward
class_source=/path/to/boltzmann/class_public-3.3.4
cache=/tmp/ward-primary-class-cache
for model in reference weak; do
    python fit_spectra.py "$model" --binary "$binary" --class-source "$class_source" --cache "$cache"
    python fit_spectra.py "$model" --fixed-background --out fixed --binary "$binary" --class-source "$class_source" --cache "$cache"
    python temperature_holdout.py "$model" --binary "$binary" --class-source "$class_source" --cache "$cache"
done
python certify.py --binary "$binary" --class-source "$class_source" --cache "$cache"
python summarise.py
```

A regenerated native spectrum can be scored at calibration 1 via `python cmb_likelihood.py precision/full_weak_native.dat`. To retrieve its fitted calibration use `precision/results.json` and pass it to `Planck.costs`. Joint low-ℓ terms have conventional normalisation constants, so absolute totals should only be interpreted under the same likelihood. The released primary table includes the calibration prior.

## Sources and attribution

The Planck Legacy Archive supplies the original mission products. The team describes the likelihood, data release and calibration in [Planck 2018 results V](https://doi.org/10.1051/0004-6361/201936386). The high-ℓ numerical inputs and test spectrum come from the authors' [planck-lite-py, pinned revision](https://github.com/heatherprince/planck-lite-py/tree/2c0d0f67e59ce781654cf62dd7fb10757b0e60be). The low-ℓ inputs come from [Cobaya's Planck native data release v1](https://github.com/CobayaSampler/planck_native_data/releases/tag/v1). The validation reads the [native low-ℓ implementation at its pinned revision](https://github.com/CobayaSampler/cobaya/tree/b76b6fed2a6c8c5594c6f92d5058bef10079746a/cobaya/likelihoods/planck_2018_lowl). Cite the original mission, its likelihood paper and the numerical data providers when reusing the measurements.

For a quick reconstruction of the four published full-resolution fits at their recorded parameters, including the ACT input, run `python restore_spectra.py /path/to/boltzmann/class-ward /path/to/boltzmann/class_public-3.3.4`. The script reads the four committed precision ini files. This avoids repeating any optimisation. `bandpowers-*.csv` also give all 613 published high-multipole bins and the predictions at the final primary fits, including the fitted common calibration.
