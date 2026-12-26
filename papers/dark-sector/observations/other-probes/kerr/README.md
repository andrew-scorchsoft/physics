# Can a spinning quasar test a changing particle mass?

Rotational superradiance around a Kerr black hole is a distinct test of a light scalar. It depends on the particle's local mass and the hole's mass and spin. It can operate without an appreciable initial dark halo density. If the scalar mass follows a cosmological field, black holes at different redshifts probe different sections of that history. The idea of constraining light particles from spinning black holes has extensive prior art. The calculation here places the project's three *specified* histories on an observed quasar and quantifies a degeneracy. [Siemonsen, May & East, SuperRad](https://arxiv.org/abs/2211.03845) · [Ünal, Pacucci & Loeb, heavy quasar spins](https://arxiv.org/abs/2012.12790)

## Observational anchor

The Einstein Cross quasar Q 2237+305 has source redshift 1.695. Reynolds et al. studied about 0.5 Ms of Chandra spectroscopy and reported spin estimates 0.73 and 0.74 under two reflection models. Their Table 1 gives 0.74 (+0.06, −0.03) for the variable-iron model, and they quote a lower limit of about 0.65 at four sigma. They report the Hβ-based luminosity/line mass estimate from Assef et al., log10(M/M☉)=9.08±0.39. We use central spin 0.74 and show a grid over 0.65, 0.74, 0.80 and the three log-mass values 8.69, 9.08, 9.47. This grid is a sensitivity analysis, without a joint probability assignment. We use the literature measurements; we did not refit the X-ray events. [Reynolds et al. (2014), Table 1 and Sect. II](https://arxiv.org/abs/1408.1934)

Take the illustrative present mass 3×10⁻²⁰ eV used in v10's inflationary calibration. Its use in the three late-time trajectories is an additional normalisation choice. Treat the phase as a free harmonic scalar on Kerr, neglect the scalar cloud's self-gravity at onset, and assume its near-hole effective mass follows the cosmological value. We use the published relativistic SuperRad scalar model, version 0.3.0, for azimuthal quantum numbers 1 and 2. The real frequency edge fulfils ω_R=m_az Ω_H. The independent leading hydrogenic expression gives all tabulated coupling thresholds within 2.5%. The lower-mode threshold alone would miss the positive growth of mode 2 at the central mass and spin. [SuperRad release](https://pypi.org/project/superrad/0.3.0/)

| History | Particle mass at the quasar / present mass | Mode-1 edge as present mass (eV) | Positive mode-2 occupation e-folds, z=3 to 1.695 |
| --- | ---: | ---: | ---: |
| Constant | 1.0000 | 2.475×10⁻²⁰ | 5.00 |
| v10 initial radius 1.2 | 1.5590 | 1.588×10⁻²⁰ | 82.09 |
| v10 initial radius 1.8 | 1.4381 | 1.721×10⁻²⁰ | 201.71 |
| Weak example | 0.99928 | 2.477×10⁻²⁰ | 5.03 |

The integrated diagnostic is ∫2 max(ω_I,0) dt in physical units in the selected interval. It freezes the black-hole mass and spin at the measured central values. A positive value counts possible occupation e-folds in the linear regime. Backreaction limits growth when enough angular momentum has been extracted, and a freshly formed or actively fed hole can spend less time in the calculation's state. Damping, cloud self-interactions, radial backreaction, the hole's history and higher modes are outside this test. The weak history and the old histories have slightly different expansion parameters, as in the earlier sections. The durations are 1.685 and 1.658 Gyr respectively. The 200-e-fold time in results.csv illustrates a scale and is not an empirical exclusion threshold.

## What can and cannot be inferred

The instantaneous dimensionless frequencies depend on the mass product α=GM_BH m_particle/(ħ c³), with particle mass expressed as rest energy in the corresponding conversion. In particular a factor in the local particle mass can be absorbed in an inverse factor in the black-hole mass at fixed spin. The two large local shifts correspond to 0.193 and 0.158 dex, both smaller than the quoted 0.39 dex black-hole mass uncertainty. At the upper mass endpoint neither of the two modes is superradiant for any of the histories in this redshift interval. At the lower endpoint even the constant-mass case exceeds 500 linear occupation e-folds in mode 1. This single object cannot select a history on these inputs.

The ordering also depends on the hole's previous mass. In a test with fixed final mass/spin and a smooth progenitor mass 70% of the endpoint at z=3, mode-2 gain changes from 82 to 266 for the first old example and from 202 to 123 for the second. These illustrative histories do not model accretion torques. A comparison across redshifts would require independently calibrated masses and spins, ages/accretion uncertainties, and a scalar model for the environment. The result concerns a light scalar; the particle's microscopic origin is unrestricted.

## Reproduce

Install NumPy, SciPy and `superrad==0.3.0`. Run `python kerr_survey.py` and `python integrated_gain.py` in this directory in the repo. Each program can also take explicit `--previous` and `--transfer` paths to the earlier research directories. The released wheel SHA-256 is be93cc8d31d9784741e7a8857ddca456d9b09c715ed14a52f4877fb5268be962. results.csv covers both modes and all 36 mass/spin/history combinations. gain.csv includes a separate check at half the numerical redshift resolution. No quasar catalogue likelihood is multiplied into earlier results.
