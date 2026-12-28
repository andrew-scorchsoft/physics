# The energy of a quantum signal and a gravitational wave

Andrew Ward · Gravity 02 · 25 December 2026 · AI-assisted research draft

[Read the 19-page paper](the-energy-of-a-quantum-signal-and-a-gravitational-wave.pdf) · [Previous gravity note](../gravity-01)

## What the paper claims

Suppose two observers in a flat boundary theory agree on a recording of shear stress over a finite time. How much energy does a quantum state need to account for that recording? In the idealised homogeneous channel, section 3 gives a sharp minimum at quadratic order about the vacuum. Take the derivative of that minimum with respect to a uniform offset to the recording. It satisfies the equation of a radial gravitational wave. With the Einstein anti-de Sitter dictionary, the minimum equals a radial gravitational mass difference.

Section 7 checks the vacuum commutator. An operator identity needs extra assumptions. Section 9 solves an interacting classical constraint for a family of initial conditions. Sections 10 and 11 show why the particular interacting quantum regulator tested here fails. The operators lose their dynamics on refinement, even after independent cell energy subtractions.

Sections 12 and 13 give a separate test of an inference from point correlations. A finite sample can be imitated by a flat-spacetime state, even though a fixed smooth state permits curvature recovery in the ideal short-distance limit.

There is no claim of a complete theory of quantum gravity, proof of novelty, external peer review or astronomical detection. The calculations are analytic and synthetic. No dark-sector observations enter.

## Reproduce

Start in this directory, or extract the ZIP and enter its gravity-02 folder. The commands below use Python 3.12 and a Unix shell. They need no network after the packages are installed. Keep assertions enabled. To typeset only, use the two pdfLaTeX commands with the supplied vector figures. Install the packages listed in the LaTeX preamble, including lmodern, titlesec and microtype.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 matplotlib==3.10.8
python energy.py
python ads.py
python backreaction.py
python regulator.py
python wave.py
python figures.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The first six scripts regenerate the tables and figures in place. LaTeX produces manuscript.pdf. The copy in the repository is named the-energy-of-a-quantum-signal-and-a-gravitational-wave.pdf. PDF creation dates and floating-point last digits may vary. The ZIP excludes the compiled manuscript.

| Source | Output | Independent check |
| --- | --- | --- |
| [energy.py](energy.py) | energy.csv, disks.csv, bracket.csv | Primitive variance versus frequency-domain radial energy, finite-disc Gram bound and regulated commutator |
| [ads.py](ads.py) | ads.csv | Boosted hemisphere areas versus modular integrals and Bessel transfer. Complex-step differentiation of metric curvature versus the four-disc formula |
| [backreaction.py](backreaction.py) | backreaction.csv | Nonlinear mass quadrature, radial ordinary differential equation, exact solution and a nonuniform variation |
| [regulator.py](regulator.py) | regulator.csv | Gaussian overlap eigenvalue versus quadrature and a bound on the Hamiltonian distance to a scalar |
| [wave.py](wave.py) and [invert.py](invert.py) | wave.csv, wave_mimic.csv, wave_energy.csv | Exact plane-wave propagator and an inverse using only labelled two-point values. Two separate flat-space interpolation constructions |
| [figures.py](figures.py) | costs.pdf, dynamics.pdf, imitation.pdf | Plots the saved tables and recomputes the curved control at two held-out resolutions |

## Review priorities

1. Test the sharpness statement in the limiting stress spectral space. A frequency cutoff or restrictions on how a state can be prepared can increase the infimum.
2. Distinguish the choice of a uniform offset from an explanation for the existence of a bulk. Check the vacuum response outside the zero-transverse-momentum sector.
3. Check whether a continuum prescription can retain interior dynamics while reproducing the classical mass and weak-field commutator. Independent scalar shifts in the proposed positive product ordering provably fail.
4. Replace point samples by finite-width detector observables and control local stress. The flat imitation theorem assumes a fixed background and off-diagonal point data.

The references, normalisations and scope are in the paper. This folder is research material only and has no publishing hook.

