# What can finite shear readings tell us about a horizon?

Andrew Ward · 26 December 2026 · AI-assisted research draft for specialist review

[Read Gravity 09](finite-shear-readings-and-horizon-area.pdf) · [Underlying comparisons](../../../explorations/shear-gap/README.md)

**The puzzle.** Imagine that someone lets you take as many measurements as you like, provided you choose a finite list before they pick the physical model. They must then give you the model, the mass, the charge and the exact answers. Can you always work out the horizon area?

In this class of charged planar black holes, our proposed answer is **no**. The same model can admit two solutions with different areas that agree at every measurement on the list, including any finite number of derivatives you request. Even the chemical potential can agree. An exact continuous curve on any open interval does determine area if the matter laws are analytic.

The order of choices matters. The model can depend on your list. If you fix the analytic model first, almost every choice of three exact settings separates all unequal areas in this one-scalar class. For isolated solutions even one generic setting suffices. Knowing the temperature as well as the chemical potential settles the question immediately in our normalisation.

## What goes beyond the earlier work

[The earlier construction](../../../explorations/shear-gap/PAIRS.md) joined two laws across a vacuum using a finite number of matching derivatives. To make an exactly invisible change beyond a chosen depth, it used smooth functions that vanish throughout an open interval. An analytic function cannot do that unless it vanishes everywhere on its connected domain.

Sections 6 to 9 show how to continue both solutions while changing the law. We approximate the potential and the logarithm of the Maxwell coupling by polynomials, then restore a finite set of data exactly. This also preserves the two-reading example with an area difference greater than 10.48 percentage points of the reference. That particular pair differs in chemical potential, and we have no such quantitative guarantee for longer lists.

Section 10 applies [Sontag’s identification principle](https://arxiv.org/abs/math/0111135) to the one free boundary coefficient. Its three-reading result has a direct proof that allows nearby boundary data to fail before forming a horizon. Almost every means the exceptional triples have measure zero. Even if a measurement distinguishes two states mathematically, the difference could be too small to resolve in practice.

## Check the result

Use Python 3, SymPy, NumPy, SciPy, ReportLab and a standard TeX Live installation. Run from this directory with Python assertions enabled.

```sh
python identities.py
python ../../../explorations/shear-gap/lower.py
python ../../../explorations/shear-gap/crosscheck.py
python figure.py
pdflatex -halt-on-error -jobname=finite-shear-readings-and-horizon-area manuscript.tex
pdflatex -halt-on-error -jobname=finite-shear-readings-and-horizon-area manuscript.tex
```

- The symbolic checks cover eight local identities, including the scalar form, static constraint and near-vacuum expansion.
- The integer calculation encloses the limiting profiles and the independent integration checks the signs. The plot illustrates these limits. It is not a computed pair of polynomial potentials.
- The analytic law is obtained by existence arguments. No explicit polynomial coefficients or degree bounds are supplied. The code does not certify the shooting, stability or approximation theorems.
- The test concerns homogeneous scalar disturbances at fixed flux. The paper doesn't test finite-wavelength disturbances. [Later work](../../../explorations/stable-shear) argues, conditionally, that the ambiguity can survive them. Whether these solutions are preferred thermal phases is open.

## Review record

Separate agents worked on the analytic continuation independently and checked the boundary matching, endpoint regularity, perturbation inequalities and finite-sample argument. One reviewer flagged that keeping the seed value of the metric derivative at the horizon could let the chemical potential drift. Section 8 uses the candidate metric factor instead. A fresh review checked that corrected residual. Another reader checked the converse field equation and analytic horizon extension. No external specialist has reviewed the argument.

The search on 26 December 2026 covered arXiv, the web and indexed GitHub pages using 2612.01537, gravitational camera, charged black brane, minimum shear work, horizon reconstruction, analytic continuation, finite observations and nonuniqueness. We found no earlier example combining these conditions in that search. See the references in the paper for earlier results on equal mass and charge, finite observations and ill-conditioning. Priority remains uncertain.
