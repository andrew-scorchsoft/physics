# Stability and the butterfly velocity of black branes

Andrew Ward · Gravity 05 · December 2026 · AI-assisted research draft

[Read the paper](stability-and-the-butterfly-velocity-of-black-branes.pdf) · [Download the source archive](https://www.andrewleeward.com/media/blog/dark-matter-energy-entanglement/stability-and-the-butterfly-velocity-of-black-branes-source.zip) · [Gravity 04 and measurement companion](../gravity-04/)

## Three points for an independent review

1. **Fast growing modes, pp. 10–14.** In the large negative quartic limit of [Buchel](https://arxiv.org/pdf/2011.11509v2), Figure 11 plots a growing mode on each of three backgrounds. We also find one faster mode on the first excited background and two on the second. The count above the threshold is analytic conditional on the existence, node counts and broad horizon-amplitude range of the stated backgrounds. We identify the backgrounds by shooting and comparison with the table on p. 9. We have no validated enclosure for their nonlinear existence. The numerical rates are in Im ω/(4πT), so the threshold 2πT corresponds to **0.5**. No complete count of the slower modes is asserted.
2. **Stable charged solutions, pp. 15–17 and 25–28.** One constrained scalar trial gives a necessary lower bound on squared butterfly velocity. A family of variations keeps a strictly positive floor at fixed finite H and positive λ. A different trial tests the regular conductivity given the clean holographic transport law. Passing the tests alone cannot establish stability in every channel.
3. **A strict area gap and an electrical bound, pp. 18–24.** [Mohsenvand, version 2](https://arxiv.org/abs/2612.01537v2), Eq. (143), gives a sharp upper bound in a broader geometric class, then asks how closely stable charged solutions can approach it. For fixed mass and a nondegenerate pair of optimised readings the stability test gives a strictly smaller ceiling within this paper’s model. The comparison curve on pp. 22–24 bounds both the area and the ratio μρ/(Ts) from the same data. In the Figure 53 illustration the successive area ceilings are 0.775566, 0.771905, 0.764589 and 0.753981. The charge ratio must exceed approximately 0.095950. The two-segment fit, weighted integral and two-parameter comparison can all be checked in area.py. We do not establish the sharp new ceiling. The calculation with Figure 53 tests two specified mock readings. It does not assert that any stable charged solution fits them.

Mohsenvand already obtains the neutral half-weight test, negative energy and growth-rate bound for a fast-decaying multiplet at a massless vacuum in four bulk dimensions, §XXIII, Eqs. (191)–(195) and Appendix G. See also the earlier neutral multiscalar perturbation equations and model-specific instabilities cited in the paper. No priority claim is made.

## Reproduction

Use a clean copy of the folder, or extract the ZIP and enter gravity-05. Use Python 3.12 with assertions enabled. After installing the dependencies and a TeX distribution containing the packages in the preamble, the full build is offline.

```bash
set -e
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 sympy==1.14.0 matplotlib==3.10.8
export OPENBLAS_NUM_THREADS=1
for script in area buchel charged ingoing modes figures
do
    python -W error "$script.py"
done
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The compiled file is manuscript.pdf. Included vector figures allow a TeX-only build. Last digits, solver step choices and PDF metadata can vary across installations.

| File | Test |
| --- | --- |
| modes.py | Computes the scalar Hessian from two exact neutral backgrounds. Checks the tangent identity symbolically and solves the full scalar eigenproblem at three mesh sizes with a boundary-condition control |
| buchel.py | Shoots seven backgrounds including finite coupling, counts nodes, estimates eigenvalues with a tridiagonal scheme, matches inward and outward solutions and evaluates the variational lower rates |
| ingoing.py | Independently matches the two background amplitudes in the limiting problem. Solves a Chebyshev generalised eigenproblem with regular endpoint equations, including the future horizon, and compares against a uniform optical grid |
| charged.py | Verifies the Gubser–Rocha tangent identity directly from the potential Hessian, tests the charge-imbalance Hessian, checks the area-independent example and exercises the charged bounds on 24 cases |
| area.py | Fits the straight-line segments from two mock measurements per case. Checks the closed-form, weighted and joint comparison bounds by fitting the two times, then integrating the fitted curve independently on 24 model inputs and the published illustration |
| figures.py | Regenerates eigenmodes.pdf, instability.pdf, comparison.pdf and charged-limits.pdf from the numerical tests |

The synthetic two-cost lower enclosures on page 27 use [cost_floor.py](../gravity-04/cost_floor.py) and the scripts in the Gravity 04 archive. No real-time laboratory observations enter the growth-rate tables. The separate measurement companion describes digitised measurements and simulation results.

## Falsification checks

* Change the leading scalar source while imposing Dirichlet conditions. The half-weight trial can cease to be admissible. The first example in modes.py illustrates this explicitly.
* Restore the metric response term in the radial operator before comparing eigenvalues. Freezing it generally changes the spectrum.
* Check why the limiting scalar fluctuation potential retains the rescaled profile even as the physical scalar tends to zero. Applying the source-free boundary condition to the wrong rescaled field changes the test.
* Apply the area bound only to optimised work readings with calibrated normalisation and a strict bend inside the first interval. Check the two crossing signs, the conditional Jensen step and the sign of the time-weighted residual separately. For the joint bound, check that the first time forces the actual curve below the fitted one if an upward crossing is forbidden. Verify the two slope estimates for tail means either side of the threshold.

All derivations use classical equations. Identifying a stable solution, assigning a quantum dual and deriving those equations from a microscopic theory are distinct questions. The manuscript is open for independent technical review.
