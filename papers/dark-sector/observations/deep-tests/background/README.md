# Past endpoint, oscillation onset and matched initial data

Use Python 3, NumPy 2 and SciPy. Run these self-contained scripts in order.

```bash
python early_domain.py
python polar_onset.py
python post_onset.py
```

- `early_domain.py` solves the averaged designer branch by scalar quadrature in √a, checks it against the original first-order ODE, and generates `domain-summary.json`, `background-grid.csv` and `mode-domain.csv`. The definition of horizon entry uses comoving wavenumber k=aH/c. Wave-pressure acceleration is normalised to H², rather than a self-gravity source that evolves with the matter fraction. The high-redshift rows before oscillation describe a formal averaged solution only.
- `polar_onset.py` reconstructs U(x) as a log Hermite spline using the exact designer U and Ux, then integrates both nonlinear polar scalars and a dynamical Friedmann constraint, with no angular dust source. It writes `polar-onset-history.csv` and `polar-onset-results.json`. Shooting the initial misalignment on the late oscillator action implements the stipulated number normalisation. The action diagnostic has a WKB interpretation only for m/H ≫ 1. The potential is single-valued inside its finite field domain. The spline prohibits extrapolation.
- `post_onset.py` transports the full-field match into the averaged coupled scalar system, imposing the calibrated comoving phase number. Four- and eight-cycle windows and an exact-designer control isolate the effect of the small radial mismatch. It writes `post-onset-history.csv`. Columns ending in `minus_design` contain fractional departures except `x_minus_design`, which is the absolute difference in reduced Planck units.
- `background.tex` supplies the derivation, units, mode overlap, adiabatic initial conditions and numbers. Frequencies are angular frequencies. The file `sources.bib` gives primary references for the tracker, adiabatic modes, angular wave pressure and effective-fluid treatment. Planck's multipole range motivates the illustrative primary-CMB wavenumbers. Projection kernels have finite width.
- The ideal radiation sector has fixed a⁻⁴ scaling throughout. In particular, the earlier numerical starts define a mathematical radiation solution without modelling neutrino decoupling or electron–positron annihilation. Starting at a=10⁻⁸ (photon temperature about 23.5 keV), with the regular series for the initially frozen angle, is an additional finite-start sensitivity check. An independent Bessel solution for fixed radial field and pure radiation predicts the shot angle to 0.0067%. The benchmark angle starts oscillating at temperatures of a few keV. Its homogeneous misalignment amplitude is chosen to obtain the stipulated present dark density, independent of how inflation set the primordial adiabatic and entropy-mode amplitudes.

## Conditional entropy scale

Run `python isocurvature.py` after `polar_onset.py` to reproduce `isocurvature.json`. The full nonlinear action response checks the slope of relic abundance at the shot angle. Planck 2018 inflation Eq. (88), Section 9.4.1 and Table 14 give the uncorrelated, scale-invariant CDM entropy-template constraint used in the illustration. The sensitivity to the inflationary Hubble rate assumes a light pre-inflationary angular spectator, a slowly varying radius near the value inferred for the early radiation era, no later restoration, no extra radial or correlated entropy source, and all cold dark matter supplied by the angle. A dedicated fit of the model’s coupled entropy mode would be required to turn this projection into a model-specific measurement. [Planck Collaboration, 2018 results X](https://doi.org/10.1051/0004-6361/201833887).
