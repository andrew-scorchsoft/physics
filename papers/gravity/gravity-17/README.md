# Infinitely many areas with a bounded potential

**Gravity 17 · Version 1, 27 December 2026 · Research draft for review**

[Paper (PDF)](infinitely-many-areas-with-a-bounded-potential.pdf) · [Source](manuscript.tex) · [Prior work](PRIOR-WORK.md) · [Algebra checks](check_floor.py) · [Numerical comparison](check_response.py)

Does putting a floor under the scalar potential leave only finitely many possible horizon areas at exact mass density, charge density and chemical potential? D37 asks this for the charged planar exteriors of [Gravity 15](../gravity-15/).

**Our proposed answer is no.** The floor prevents area from tending to zero. Infinitely many distinct areas can still accumulate at a positive value. We also find a sense in which this result requires tuning.

## Three results to check

1. **Construction.** Prescribe any increasing list of numbers above one with a finite limit L. The paper realises the corresponding cubed horizon coordinates (each number times 21/8) in one analytic action. The scalar potential stays between −6L² and −2 on the whole real line. The proof [tunes the next horizon](construction.tex), [controls the global law and restores all exact matches](control.tex), then [identifies the unbounded quantities](limits.tex). See [Gravity 16](../gravity-16/) for the mode assumptions and tests.
2. **Sensitivity.** [The neutral limit and ordered perturbations](rigidity.tex) show that adding θ times 1 − exp(−φ⁴) to this potential restores finiteness in the stated class for every θ > 0. Starting from any analytic potential bounded below with the same vacuum expansion, the same direction has at most countably many exceptional parameters. This concerns one specified direction. It uses the full nonnegative homogeneous scalar form for nonmonotone profiles.
3. **Measurement.** [The finite-band argument](shear.tex) allows a common noisy record for infinitely many states at every positive absolute error allowance. Almost every single tone in a fixed band controls the area error linearly on the chosen list. With geometric gaps the whole band cannot improve that order. The result assumes the list is known, with no temperature reading.

The scalar field range, potential derivative and inverse gauge coupling are unbounded. Temperatures stay finite. The proof assumes the earlier shooting and physical mode arguments and makes no claim of nonlinear stability or global thermodynamic preference. No outside specialist has reviewed this research.

## Reproduce

From this directory, use Python 3.10+ with SymPy, NumPy and SciPy, and TeX Live with Latin Modern, TikZ, titlesec and microtype.

```sh
python check_floor.py
python check_response.py
pdflatex -halt-on-error -jobname=infinitely-many-areas-with-a-bounded-potential manuscript.tex
pdflatex -halt-on-error -jobname=infinitely-many-areas-with-a-bounded-potential manuscript.tex
```

The first script runs the G15 and G16 symbolic checks, then checks the local algebra in G17. The second compares linear and Riccati integrations of the limiting shear profile at ten frequencies and two radial cut-offs. Neither constructs the infinite action numerically or proves the convergence estimates.

## What remains open

Can infinitely many areas still occur if both the potential derivative and the inverse gauge coupling stay bounded as well?

**Follow-up.** [Gravity 19](../gravity-19/) gives a conditional negative answer to D42. The potential derivative and inverse Maxwell coefficient can both stay bounded.
