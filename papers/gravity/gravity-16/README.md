# Mode stability at every wavelength

**Gravity 16 · Version 1, 27 December 2026 · Research draft for review**

[Paper (PDF)](mode-stability-at-every-wavelength.pdf) · [Source](manuscript.tex) · [Prior work](PRIOR-WORK.md) · [Exact algebra](check_completion.py)

Can a wave that redistributes charge rule out the infinitely many horizon areas in [Gravity 15](../gravity-15/)? We give a conditional answer to D36. By choosing the parameters more tightly, we obtain a sequence in one analytic theory with **no exponentially growing source-free ingoing Fourier modes at any real wave number** under the [Gravity 12 reconstruction and boundary conditions](../../../explorations/stable-shear/jrr/).

The mass density, charge density and chemical potential agree exactly. Each area density is less than a quarter of the previous one. The local energy Hessian is positive definite. A temperature reading distinguishes the states. An absolute noise allowance in a common low-frequency band of dissipative shear lets infinitely many states fit the same zero record.

## Where the argument could fail

1. [The coupled energy](proof.tex) uses the Robin boundary term. Two exact derivative identities allow different bounds near the boundary and horizon. Section 5 controls the transition between them without sampling wave numbers.
2. [The existence argument](extension.tex) uses very small exponents and then very large boundary slopes. The inequalities have to remain strict for each label when the smooth geometry is changed to restore all of the analytic matching equations.
3. [Mode coverage](context.tex) depends on the earlier reduction modulo gauge and on the necessary endpoint conditions. Zero momentum has separate equations. A missing physical mode or a different source condition would require revisiting the conclusion.

This is a deliberately constructed existence example. It gives no proof of nonlinear stability, common decay rate, global thermodynamic preference or astrophysical prediction. No outside specialist has reviewed it.

## Reproduce

From this directory use Python 3.10+ with SymPy. The optional scan needs NumPy and SciPy. Building the paper needs TeX Live with Latin Modern, TikZ, titlesec and microtype.

```sh
python check_completion.py
python ../gravity-15/check_extension.py
python tail-scan/scan.py
pdflatex -halt-on-error -jobname=mode-stability-at-every-wavelength manuscript.tex
pdflatex -halt-on-error -jobname=mode-stability-at-every-wavelength manuscript.tex
```

The first command runs the original tensor checks and verifies the identities against their matrices. The [numerical search](tail-scan/) tested 707 discretised power segments with fixed zero left trace. It cannot test the full boundary problem. Neither script proves convergence of the analytic iteration.

## What remains open

D37 asks whether a potential bounded below forces finitely many areas. That restriction excludes the escape to zero area used here. It might still allow accumulation at a positive area.

**Follow-up.** [Gravity 17](../gravity-17/) gives a conditional counterexample to finiteness at positive limiting area, and a perturbation that restores finiteness in the stated class.
