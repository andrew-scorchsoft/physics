# What the early sky can rule out

5 December 2026. Read the [three-page illustrated report](../notes/dark-sector-early-sky-and-other-probes.pdf) or the [preceding galaxy-force and quantum-witness tests](../transfer-tests/README.md).

A weakly coupled model matches the standard expansion throughout the recent universe. We kept that entire solution fixed from redshift three to today, changed its earlier potential, and calculated the largest angle a causal acoustic disturbance could span. One continuation predicts a characteristic microwave peak spacing above 4,300 under conventional adiabatic photon–baryon acoustics and last scattering at redshift 500 or earlier. Three measured temperature spectra have spacings near 300. A second continuation with the same recent history passes this background test. The ability to reject one of two explicitly defined cases gives the proposal a falsifiable prediction. No test below identifies an entanglement origin.

| Measurement or control | What it establishes in this study |
| --- | --- |
| [Early expansion and the Planck temperature spectrum](early/README.md) | The quadratic continuation gives 73.6 times the reference expansion rate at redshift 1089. An intentionally conservative light-speed horizon, a hydrogen transparency check, and a sweep of 20 joining epochs test the result. The weak bound fails for joins below about redshift 39 in this family. |
| [Independent numerical and smoothness audit](early/audit/README.md) | A separate solver formulated in different variables reproduces the bound. Three infinitely differentiable joins also fail. |
| [ACT and South Pole Telescope temperature spectra](acoustic/README.md) | Two consecutive peak spacings in each released spectrum are about 300. The coarse bins and shared sky preclude treating these as four independent parameter estimates. |
| [Sagittarius stellar stream](streams/STREAMS.md) | The leading-to-trailing RR Lyrae count ratio shifts from 4.33 to 0.99 with the choice of catalogue membership. A differential-force test requires a model of selection and stripping. |
| [Bullet Cluster lensing and encounter dynamics](mergers/box_methods.md) | The median offset is 3.90 kpc for one published halo-centre estimator. The two illustrative force histories give conditional evidence ratios of 0.56 and 0.83 relative to a common centre after uniformly averaging the unknown effective charge at 3 kpc intrinsic scatter. |
| [Quasar black-hole spin](kerr/README.md) | A varying particle mass alters the growth of a scalar cloud in the Einstein Cross example. The black hole’s uncertain mass and earlier accretion prevent a clean test of the particle-mass history. |
| [Binary pulsar clocks](binary/BINARY.md) | The most favourable resonant orbital drift in the public timing scan is 9.7 million times below the quoted uncertainty for the adopted local density. Visible bodies have zero direct phase charge in the minimal theory. |
| [Emission and absorption sidebands](ordering/README.md) | Refits to eight laboratory spectra show how calibration affects a proposed quantum diagnostic. The specified free dark-field states give identical emission–absorption differences despite having different entanglement. |
| [Entanglement transferred to two probes](mediator/README.md) | A shared mediator can create the same two-probe state as a pre-entangled source. Assigning the result to the source requires calibrated local transfer and bounds on other probe interactions. |

## Reproduction and unresolved tests

Each linked study lists its assumptions, inputs, code and outputs. To rebuild the illustrated report, run `python figures.py` and `tectonic note.tex` from [the report source directory](report/note.tex). The figure script uses the saved bandpowers and joining-epoch calculations.

For the surviving early history, the next discriminating calculation is the evolution of coupled density, velocity and metric perturbations through recombination. Its measured targets include temperature peak heights and polarisation. Even a successful fit would leave the quantum origin open. Testing that requires both a state-specific prediction and a measurement that a matched classical source or the detector dynamics cannot reproduce.
