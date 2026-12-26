# Can observations rule out the whole matched family?

We held the reference cosmology fixed and embedded the radius-64 benchmark in a one-parameter family. This calculation distinguishes a constraint on that example from a constraint on every interaction. It uses the oscillation-averaged, adiabatic model on a finite redshift and Fourier interval, with no independent entropy perturbation.

Write ε = 1/x₀, A = 64√(1/.999−1), s₀ = Aε, F₀ = 1/(1+s₀²), b = x₀F₀. In terms of e-fold N = ln a the exact solution satisfies

    ∫[s₀,s(N)] √(1+t²) dt = (1/2b) ∫[N,0] √ρ_c,ref / H dN.

The latter integral is finite on any bounded interval and remains finite in the radiation-era limit. With the standard background fixed, s = ε[A + (1/2)∫√ρ_c,ref/H dN] + O(ε³). The missing dust fraction s²/(1+s²), the strength 2/x² of the unscreened force, and d ln m/dN therefore all approach zero as ε². The radial velocity is O(ε). For fixed wavenumber and regular adiabatic initial data its linear fluctuation and its source are O(ε), while the curvature of the radial potential in H units remains finite on the interval. Its contribution to the perturbed stress therefore tends to zero quadratically as well. This is a path through reconstructed potentials, and the statement requires the specified initial condition.

The independently integrated missing dust fractions at recombination are 1.281%, 0.3240%, 0.08124%, and 0.02033% for radii 64, 128, 256 and 512. Using the coupled CLASS implementation, the lensed temperature shift at ℓ=220 falls from +1.305% to +0.329%, +0.0823% and +0.0205%. The lens-potential shifts at ℓ=1000 are −7.407%, −1.918%, −0.480% and −0.116%. The smallest values are subject to the solver precision. These numbers compare the same fixed ordinary cosmological parameters at each radius; see the adjacent likelihood analysis for profiles.

A null result at finite precision can constrain radii or combinations of abundance and coupling given a prior. This family contains examples arbitrarily close to the standard cosmology. A global exclusion or universal lower bound on the signal would therefore need a theoretical restriction on the allowed field radius, kinetic fraction or initial conditions.

## Reproduction

Run `python limit.py` with SciPy and NumPy. The script solves each background by implicit inversion and verifies it by a separate differential-equation integration. To recalculate the tabulated spectra, build the [perturbation solver](../boltzmann/README.md), then run `python class_limits.py /path/to/class-ward /path/to/base.ini /path/to/empty-cache`. The base configuration for this calculation is the reported 2600-multipole linear-lensing configuration. The input radiation fraction differs by less than 0.2% between the stand-alone analytic background and the CLASS implementation, with negligible impact on this comparison.

Run `python stress_check.py` with SymPy for a separate equation-level check. It differentiates the canonical-scalar and variable-mass particle stress in conformal Newtonian gauge. The total linear energy and momentum conservation identities vanish algebraically, and deliberately reversing the particle-force sign breaks the momentum identity.
