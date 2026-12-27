# Charged horizons with vanishing derivatives

**Gravity 20 · Version 1, 27 December 2026 · Research draft for review**

[Paper (PDF)](charged-horizons-with-vanishing-derivatives.pdf) · [Source](manuscript.tex) · [Prior work](PRIOR-WORK.md) · [Exact checks](check_curvature.py)

**D53 asks whether bounded second derivatives force a finite number of horizon areas. Our proposed answer is no.** In one analytic action the same mass density, charge density and chemical potential still admit infinitely many different planar horizon area densities approaching a positive limit. The scalar potential, Maxwell coefficient and its reciprocal have first, second and third derivatives tending to zero on both real rays. The temperature varies with the area.

## How to check the argument

1. [Choose both profiles together](profile.tex). In [Gravity 19](../gravity-19/) the scalar slope in log radius was constant on the long outer segment. A small electric correction made the energy estimate work but forced an unbounded second derivative. Here the scalar slope varies in a prescribed way.
2. [Control the square root](root.tex). Matching the leading cubic term fixes the incoming solution. A weighted error estimate controls the root all the way past the horizon, with enough accuracy to take three field derivatives.
3. [Check the energy](modes.tex). The same choice of profile cancels the leading scalar term in the wave inequality. A smaller electric correction restores positivity. The proof uses the mode assumptions of [Gravity 16](../gravity-16/) and the charge identity of [Gravity 15](../gravity-15/).
4. [Restore every exact match](match.tex). The construction freezes the remainder after subtracting the electric tangent. It controls derivatives during the analytic correction and uses the limiting procedure of [Gravity 17](../gravity-17/).

The draft relies on earlier existence and perturbation arguments and has no outside specialist review. It excludes exponentially growing Fourier modes under the stated assumptions. It gives no nonlinear stability, global preference or observational prediction.

## Reproduce

Use Python 3.10+ with SymPy and TeX Live with Latin Modern, TikZ, titlesec and microtype. From this directory run

```sh
python check_curvature.py
pdflatex -halt-on-error -jobname=charged-horizons-with-vanishing-derivatives manuscript.tex
pdflatex -halt-on-error -jobname=charged-horizons-with-vanishing-derivatives manuscript.tex
```

The script tests the two algebraic cancellations, derivative formulae and inherited local equations. It cannot establish the infinite matching or the limiting estimates.

## Open question

Do bounded fourth derivatives restore finiteness? The fourth derivative of the logarithm of the reciprocal coefficient is unbounded in this example. [Section 14](context.tex) identifies where the present energy estimate loses the precision needed to reduce it.

**Follow-up.** [Gravity 22](../gravity-22/) gives a conditional answer to D57. All positive derivatives can be absolutely integrable and vanish at both real infinities, with the same fixed-area electric response across the list.
