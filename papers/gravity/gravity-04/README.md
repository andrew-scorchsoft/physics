# Two black branes, one shear response

Andrew Ward · Gravity 04 and measurement companion · December 2026 · AI-assisted drafts

[Main paper](two-black-branes-one-shear-response.pdf) · [Which tests can a quantum fluid pass?](which-tests-can-a-quantum-fluid-pass.pdf) · [Shared source archive](https://www.andrewleeward.com/media/blog/dark-matter-energy-entanglement/two-black-branes-one-shear-response-source.zip) · [Gravity 03](../gravity-03/) · [Gravity 05](../gravity-05/)

## What to review

Two charged solutions of one four-dimensional classical theory agree in ordinary thermodynamic values and the complete homogeneous shear spectrum. Their squared butterfly speeds differ by a factor of exp(−1/60). The scalar directions and some static derivatives distinguish them. A more elaborate smooth construction keeps the static Hessian, regular conductivity and any finite set of positive current frequencies fixed while changing the speed inside a missing interval of retained current costs. The model in the latter construction can depend on the omitted interval. A raw covariance over a longer duration can supply missing shorter costs.

* Sections 2–9 construct the pair and check the homogeneous and thermodynamic variations. The action is specified near each solution. The global phase diagram and a microscopic quantum dual remain unknown.
* Sections 10–13 give a conditional exclusion of growing longitudinal modes for every real positive momentum. Check the field equations and boundary reduction in [Jansen et al.](https://arxiv.org/abs/1909.04049) before accepting the certificate. A finite grid on its own cannot establish positivity everywhere. The Bernstein calculation assumes the master reduction. It uses no floating-point eigenvalue tolerance.
* Sections 15–18 derive the two-cost inverse. The heat bath must permit total momentum fluctuations and the momentum contribution must exhaust the exactly static part of the current. Use the same branch, units and normalisations throughout.
* Sections 19–23 address missing intervals and frequency matching. The analytic rank argument establishes existence. The tiny nonlinear fit illustrates it and leaves a second frequency for a cross-check.
* Sections 24–31 treat calibrations, noise, finite enclosures, and reconstruction from waves. The input tolerances are illustrative deterministic boxes. The lower enclosure from Gravity 05 additionally requires stability and its endpoint hypotheses.

[Mohsenvand, v2](https://arxiv.org/abs/2612.01537v2) already gives the shear depth integral from minimum work, a convex area construction, finite-precision obstructions, the free Dirac comparison using thermal harmonics and a neutral instability proof. Read sections XVIII–XXIII of that paper alongside these drafts. The new tests here use a current as well as shear and distinguish exact omissions from numerical uncertainty.

## Reproduce locally

Use an extracted copy of the ZIP or this folder in the repository. Python 3.12, assertions enabled, and a TeX installation providing the preamble packages are sufficient. No network access is needed once the dependencies are installed. The example shell commands assume Bash.

```bash
set -e
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 sympy==1.14.0 matplotlib==3.10.8
export OPENBLAS_NUM_THREADS=1
for script in *.py
do
    if test "$script" != figures.py
    then
        python -W error "$script"
    fi
done
python -W error figures.py
for manuscript in manuscript companion
do
    for pass in 1 2
    do
        pdflatex -interaction=nonstopmode -halt-on-error "$manuscript.tex"
    done
done
```

The PDF files produced are manuscript.pdf and companion.pdf. The vector plots are supplied if you only want to run TeX. The links above use repository-relative paths. Floating-point last digits, solver steps and PDF metadata can vary between machines. The calculations use no random experimental draws.

| Files | Role |
| --- | --- |
| pair.py, active.py, thermodynamics.py | Exact backgrounds and sign checks, second scalar and static shooting |
| finite_k.py, high_k.py, low_k.py | Direct master matrix and sampled Riccati check, large-momentum bound, symbolic first square and small-momentum argument |
| all_k.py | Second square, exact principal minors, Bernstein conversion, interval bisection and edge tests. The two integer arrays define the certificate. Searching for them again is unnecessary |
| verify_k.py, quadrant.py | Rebuild the polynomial matrix from six rational quadratic forms, then check the signs by a separate transformation of each rectangle to a positive quadrant |
| charged.py, charged_check.py | Earlier more extreme construction and checks, including the example that fails stability |
| gap.py, gap_static.py, match.py | Match the offset, verify the static Jacobian, then fit the offset, susceptibility and a complex current response together |
| benchmark.py, response.py | Solvable kernels and end-to-end wave calculation on the two charged branches |
| stability.py, cap.py, cost_floor.py | Adversarial error examples and upper and lower speed enclosures from sampled costs |
| control.py, twins.py, speed.py | Stationary classical control and two neutral shape tests |
| shorttime.py, vector.py, slab.py | Short-window sum rule, large-N model and published slab amplitudes |
| conductivity.py, graphene.py | Published quantum Monte Carlo estimates and laboratory plot readings |
| cubic.py, energy.py | Mixed response in a two-spin example and bounds under thermal scaling |
| figures.py | Regenerates branches.pdf, speed-limit.pdf, neutral.pdf and graphene-check.pdf |

## Evidence and digitisation

Only the measurement companion uses external numerical inputs. The examples of gravity reconstruction use synthetic data. Neither of the laboratory figures supplies the joint shear and current measurements needed to infer a geometry. We do not claim that graphene realises any of the branes. The laboratory inputs come from one experimental programme. None of the sensitivity ranges is a confidence interval.

1. **Slab Monte Carlo and thermal bootstrap.** See [Bulgarelli et al., Table II](https://arxiv.org/pdf/2505.20403) and the separate stress normalisations cited in slab.py and the companion. These are published estimates. The thermal bootstrap column uses the values in that table, including its qualification about private communication. [Herzog and Stergiou](https://arxiv.org/pdf/2610.33179) already give the entropy comparison and the neutral ceiling, supplement (S7)–(S10).
2. **Imaginary-frequency conductivity.** [Katz et al., Figure 1](https://arxiv.org/pdf/1409.3841v2#page=12) gives extrapolated quantum Monte Carlo results. The calibrated centroids of the first seven open red circles and the optional Pillow image check are in conductivity.py. Run `python conductivity.py page12.png` on an RGB 144 dpi rendering of the complete page for that optional check. No continuation to real frequency is performed.
3. **Graphene at 60 K.** [Crossno et al., Figure 3C](https://arxiv.org/pdf/1509.04713#page=4). Start with a 1224 × 1584 rendering of the full page at 144 dpi. Use top-left pixel coordinates and half-open crops (left, top, right, bottom). Crop (155, 388, 600, 649), enlarge threefold, crop (500, 30, 850, 695), then enlarge twofold. The 39 approximate centres in graphene-markers.csv are manually selected visible S1 and S2 markers on that enlarged view. The density in units of 10¹⁰ cm⁻² is (x − 364.5)/175.5 and the normalised Lorenz ratio is (1315 − y)/60.9. The script converts density to μm⁻² by multiplying by 100. The CSV is the input, so no source image is needed. Occlusion, choice of markers, constraints and weighting can all shift these fits. The mismatch with the authors’ clean-sample range is disclosed.
4. **Graphene at 75 K.** [Lucas et al., Figure 1](https://arxiv.org/pdf/1510.01738#page=4). The five tuples in graphene.py record approximate centres of the red experimental trend at 0, ±100 and ±150 μm⁻² in the two panels at the same 144 dpi page scale. The vertical zero is 377.5 pixels, with 108 pixels per mS and 21.6 per nW/K. The product is divided by its central value. The adverse five-pixel shifts test reading sensitivity only. The constant-product prediction concerns Eq. (2) with density-independent coefficients (the dashed curves). The inhomogeneous transport model need not obey it.

The classical control changes the interpretation of the Gravity 03 consistency test. Stationarity and momentum conservation can already explain the agreement. The full gravity and measurement papers distinguish established results, conditional derivations and conjectured physical interpretations. None has received independent peer review.
