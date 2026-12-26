# Held-out ACT DR6 lensing reconstruction

We predicted 10 ACT lensing bandpowers (L=40–763) at parameters determined from the primary Planck spectra alone. The baseline uses the ACT DR6 covariance, its 796-simulation inverse-covariance correction, band windows, the model-dependent reconstruction normalisation and the N1 response to the primary sky and lensing. All four lensed primary spectra enter the response. A second, stand-alone lens-only score uses the collaboration's CMB-marginalised covariance and omits these corrections. These scores reuse the same ACT measurement and must not be combined.

| Primary parameter choice | Reference χ² | Weak χ² | Difference |
| --- | ---: | ---: | ---: |
| Same cosmological settings | 15.693 | 19.749 | +4.056 |
| Primary spectrum and calibration fitted, background fixed | 15.949 | 23.540 | +7.591 |
| Separately fitted reconstructed backgrounds | 16.221 | 17.362 | +1.141 |

The third comparison has no ACT parameter adjustment. The squared distance between its two predicted 10-bin vectors in the ACT covariance is below one. Ordinary nonlinear matter corrections affect the absolute prediction, especially toward higher L. As a sensitivity we transferred the reference Halofit-to-linear lensing ratio to both models and added the common reference change to the four primary spectra in the ACT correction. At the two separately fitted points the ACT difference becomes +0.14. This is a reference-calibrated approximation. A predictive nonlinear calculation for the coupled dark sector would need simulation or equivalent calibration.

## Reproduction

1. Run `OPENBLAS_NUM_THREADS=1 python act_response.py act.tgz response.npz`. The code retrieves the 361 MB v1.2 NASA release if needed, verifies its SHA-256 digest and compresses the response exactly into the ten selected data bins, without discarding any of the 3,000 input multipoles. The effective matrix and original bulky data are recreated locally. The random-vector projection check is independent of the cosmological spectra.
2. From the adjacent primary-likelihood directory regenerate the reference and weak full-resolution fits using `restore_spectra.py`. Run `python score_act.py response.npz best.json reference=../likelihood/precision/full_reference_native.dat weak=../likelihood/precision/full_weak_native.dat`. Use the two fixed-background inputs for the restricted fit. For the shared-parameter results use native lensed CLASS outputs from the boltzmann reproduction scripts. The common microwave temperature is 2.7255 K.
3. For the sensitivity run `python nonlinear_control.py /path/to/boltzmann/class-reference ../likelihood/precision/full_reference.ini /path/to/cache`. Supply `--scales /path/to/cache/linear__cl_lensed.dat /path/to/cache/halofit__cl_lensed.dat` to the scoring command.
4. We also evaluated the unmodified collaboration code on the two full native seed spectra, reading its full, unreduced matrices. Its two χ² values agree with the compressed implementation within 1.5 × 10⁻¹⁴; see `upstream-control.json`.

The residuals in individual bandpowers are correlated. The quoted differences describe these specified predictions. We used no additional fitted lensing-amplitude parameter in the scores. The per-spectrum best amplitudes in the JSON are diagnostics. The joint cosmological fit is documented separately.

[Qu et al., ACT DR6 lensing measurement](https://arxiv.org/abs/2304.05202) · [Madhavacheril et al., cosmological analysis](https://arxiv.org/abs/2304.05203) · [NASA LAMBDA data](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_lh_info.html) · [ACT likelihood implementation](https://github.com/ACTCollaboration/act_dr6_lenslike)

The saved JSON files here leave out ACT's own band centres, measurements and errors, because we found no licence for sharing copies. Running `act_response.py` rebuilds the full files.
