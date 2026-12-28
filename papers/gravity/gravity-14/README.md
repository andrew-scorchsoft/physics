# What noise hides about a horizon

**Gravity 14 · Version 1, 27 December 2026 · Research draft for review**

[Read the paper](noisy-shear-and-horizon-area.pdf) · [Source](manuscript.tex) · [Sampling code](../../../explorations/noisy-shear/sampling.py) · [Prior work](../../../explorations/noisy-shear/PRIOR-WORK.md)

In these models a horizon's area per unit transverse area tells us its entropy density. Both are proportional to the initial slope of a shear response. We know the mass, charge and chemical potential. Temperature would fix the area directly, so we leave it out.

## Two questions with different answers

**How well can a method work across a class of gravitational theories?** With absolute error $\delta$ in each response value before dividing by frequency, real oscillations give best worst-case absolute area error of order $\delta\log(1/\delta)$. Positive imaginary frequencies alone give order $\delta\log^2(1/\delta)$. Both results concern small noise, exact frequency settings and an unlimited time budget. The estimates use a number of readings growing logarithmically with precision.

The logarithms have classical precedents in the mathematics of differentiation. The [lower bounds](lower.tex) construct pairs of charged horizons that realise these limitations under the tests in [Gravity 12](../gravity-12/). Each pair shares an analytic action, which can be supplied to the observer. The action can change as the noise falls.

**What if the theory stays fixed?** Under the [regularity, scalar and radial assumptions](fixed.tex), only finitely many different areas are possible at those thermodynamic data. The proof allows several states to have the same area. The corollary allows several canonical neutral scalars to vary together. Its radial inequality is an explicit assumption. If the list of allowed areas is known, one precise enough reading distinguishes them. We have no general method for finding that list or bounding its smallest gap from below across actions.

## A worked example

With the radial cap and units in the paper, the two input horizons of G12 have areas 1 and 40000/38809. At $\delta=10^{-6}$ five real tones guarantee absolute error below 0.001508. Five Laplace probes give 0.010743. Both bounds are less than half the area gap. The [worked examples](tests.tex) also explain why a strain ramp can improve the normalised contrast while making the raw contrast worse.

## Reproduce the checks

From the repository root, use Python with SymPy, NumPy and SciPy, with assertions enabled.

```sh
python papers/gravity/gravity-14/check_fixed.py
python explorations/noisy-shear/check_sampling.py
python explorations/noisy-shear/check_spectra.py
OPENBLAS_NUM_THREADS=1 python explorations/noisy-shear/causal.py
python explorations/stable-shear/verify.py
python explorations/stable-shear/recheck.py
```

The symbolic checks cover the single-field equations, horizon chart, variation and compact bounds. The numerical checks use the G12 input splines before analytic replacement. They compare the wave and radial equations, and compare causal propagation with frequency integration. The existence arguments for analytic replacements and the full finiteness proof are mathematical arguments. No code here certifies them.

Build the paper from this directory with a standard TeX Live installation including Latin Modern, TikZ, titlesec and microtype.

```sh
pdflatex -halt-on-error -jobname=noisy-shear-and-horizon-area manuscript.tex
pdflatex -halt-on-error -jobname=noisy-shear-and-horizon-area manuscript.tex
```

Parallel AI agents worked on derivations, counterexamples, calculations and review. No outside specialist has reviewed the paper. The physical interpretation of the strict mode tests inherits the G12 assumptions. This is a model calculation with no new observational prediction.

## What remains open

[Gravity 15](../gravity-15/) has since proposed that nonnegativity of the scalar form can't replace the pointwise inequality in the finiteness result. What recovery rate can a prescribed set of ramps achieve with a time budget and errors in raw work?
