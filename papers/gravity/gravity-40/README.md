# Testing the radial Einstein equation with finitely many boundary balls

Gravity 40 · Version 1 · 28 December 2026 · Working paper

[Read the paper](finite-balls.pdf) · [LaTeX](finite-balls.tex) · [Proofs and checks](../../../explorations/finite-ads/RADIAL.md) · [Search record](../../../explorations/finite-ads/PRIOR-ADS.md)

How much of a mistake could a proposed geometry hide if we tested it against only a few boundary regions? In one family of trial geometries in anti-de Sitter space, a nonzero error in Einstein’s equation can pass the same test at every location and in every frame when the ball radius is fixed. The paper gives an example where changing just the radius exposes it.

Even a finite list of radii can miss a signal. With a bound on how fast the scaled error changes in squared depth, we give matching upper and lower estimates. In four bulk dimensions the best worst-case error scales as the larger of the inverse sample count and the fourth root of the area tolerance at unit regularity. Smooth averages over fixed widths are easier to recover.

These are first-order tests of an independently proposed metric. The entropy first law holds identically for the boundary states to which it applies. The hidden error is a defect of a candidate geometry. It supplies no example of a physical state violating Einstein’s equation.

## Reproduce the checks

Run `./build.sh` here with pdfLaTeX, Latin Modern, TikZ and the standard LaTeX packages listed in the source. Run the following from the repository root with Python, NumPy, SciPy and SymPy.

```sh
python explorations/finite-ads/radial.py
python explorations/finite-ads/transfer.py
```

The tests cover the area normalisation, curvature, cancellation, noise sensitivity, fractional kernels and two other integral responses. See [the scale-dependent proof](../../../explorations/finite-ads/TRANSFER.md) and [the adversarial review](../../../explorations/finite-ads/RADIAL-CHECK.md). Numerical tests do not establish the worst-case bounds.

Andrew Ward directed the research. OpenAI Codex agents developed the arguments, wrote the paper and code, checked the literature and independently tested the mathematics. No human specialist has checked the proofs.

## What remains open

How does the answer change with angular dependence and a restricted set of frames? Is there a matching logarithmic upper rate for the separated even-dimensional problem? How many copies of a physical state would buy the assumed precision?
