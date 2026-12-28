# How much of spacetime can a quantum record reveal?

Andrew Ward · Gravity 03 · December 2026 · AI-assisted research draft

[Read the paper](how-much-of-spacetime-can-a-quantum-record-reveal.pdf) · [Source archive](https://www.andrewleeward.com/media/blog/dark-matter-energy-entanglement/how-much-of-spacetime-can-a-quantum-record-reveal-source.zip) · [Gravity 02](../gravity-02/) · [Gravity 01](../gravity-01)

## Start here

The main result is equation (1) on page 2. Ask for the smallest relative entropy cost of a weak transverse momentum pattern sustained for each of two durations. For a specified gravitational shear response, the difference between the reciprocal costs eliminates the unknown continuation beyond the longer interval. Equation (7) gives the finite wavelength result. In the long wavelength limit, it gives the integral of transverse area density over optical distance.

The independent zero momentum shear stress calculation on page 10 leads to a second formula in Appendix A. With the extra neutral Einstein matter condition and with static terms removed, a ratio of the costs gives the redshift factor. This is a more restrictive claim than the two-momentum inverse. The vacuum disc problem starts on page 12. Page 18 discusses priority.

All results are conditional on the stated channel, energy completion and boundary dictionary. No microscopic quantum theory of the assumed backgrounds is constructed. No astronomical data enter the calculation. The paper does not claim a breakthrough or external peer review.

## Reproduce

Extract the ZIP and enter the gravity-03 folder or start here in the repository. Use Python 3.12 with assertions enabled. A local TeX installation with the packages in the preamble is sufficient to build the supplied manuscript from the included vector figures. To regenerate every table and figure first, run the commands in order.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 matplotlib==3.10.8
for script in area axial thermal uniform hair consistency geometry horizon spectrum weyl helicity figures
do
    python -W error "$script.py" || exit 1
done
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The output is manuscript.pdf. The same paper is stored here under the descriptive filename linked above. No network is needed for the calculations. Last digits of floating-point outputs and PDF creation metadata may vary across installations. All inputs are synthetic.

| Script | What it checks |
| --- | --- |
| area.py | Horizon and boundary integrations, two-duration estimate, all four corners of the specified error box |
| axial.py | Finite momentum shear equations, metric inverse from four-point comparisons and a check of the horizon temperature |
| thermal.py | Frequency-domain thermal susceptibility and optimisation over nested trial spaces versus static shooting |
| uniform.py | Uniform stress spectrum and reconstruction with a supplied long-duration slope. Imports thermal.py |
| hair.py | A separate scalar-supported Einstein geometry, field equations and approach to the redshift ratio |
| consistency.py | Joins the preceding tables to check the area identity, static susceptibility cancellation and product bound |
| geometry.py | Three massive probe curves, a withheld fourth channel and an inconsistent potential. This control geometry violates radial null convergence |
| horizon.py | Four-point comparison on massless scalar probes with exact first-channel coordinates and perturbed second-channel costs |
| spectrum.py | Vacuum stress energy and conditional oscillatory tails, including nonconstant records |
| weyl.py | Curvature from the metric Hessian and the entropy of tilted discs from extremal surface integrals |
| helicity.py | Travelling polarisations and reflected vacuum two-point kernels for both electric and magnetic fields |
| figures.py | Recreates durations.pdf, recovery.pdf and continuation.pdf |

Each script except figures.py writes its own named CSV. The Python checks are internal cross-checks of the mathematics. They do not verify the gravitational assumptions independently of the forward model.

## Review questions

1. Does an earlier inverse spectral, control theory or holography paper already give the finite-duration reciprocal-cost identity or the normalisation-free redshift ratio in these physical variables? Compare Makarov and Poltoratski, Fan and Yang, and Yan and collaborators on page 18.
2. Does the state space used in the thermal and vacuum minimisations match the admissible states in a proposed microscopic example? Pay particular attention to zero modes, the order of limits, contact terms and what a bandwidth cutoff would change.
**Later correction:** [Gravity 04B](../gravity-04/which-tests-can-a-quantum-fluid-pass.pdf) shows that an ordinary fluid with random forcing also passes the crossed shear check, so passing it isn't evidence of gravity.

3. Can independently specified stress data pass both the crossed shear test and a held-out third momentum? Coupled matter channels need a separate calculation.
4. Can an interaction-sensitive test distinguish theories that agree on the two-point functions? The present work does not resolve the obstruction found in Gravity 02.
