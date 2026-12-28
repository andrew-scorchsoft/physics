# Infinitely many horizon areas

**Gravity 15 · Version 1, 27 December 2026 · Research draft for review**

[Read the paper](infinitely-many-horizon-areas.pdf) · [Proof source](manuscript.tex) · [Prior work](PRIOR-WORK.md) · [Algebra checks](check_extension.py)

[Gravity 14](../gravity-14/) showed that one fixed analytic gravity theory permits only finitely many horizon areas at given mass, charge and chemical potential if a particular inequality holds at every depth. D35 asks whether stability against spatially uniform scalar disturbances is enough by itself.

**The proposed answer is no.** We construct one analytic theory with one neutral scalar and a sequence of charged planar horizons. Every member passes the homogeneous scalar test, and the local energy Hessian can be positive definite as well. At every step the horizon area density drops by more than a factor of four. The mass, electric charge and chemical potential stay exactly the same. The temperature rises by more than a factor of four and is deliberately withheld from the observer.

## How one theory can contain all the solutions

1. [Cross the earlier field range and construct the next horizon](extension.tex). A steep scalar profile near the boundary crosses the part of the potential already used. We extend the geometry smoothly beyond it. Two inequalities let us reuse this construction and control every homogeneous scalar trial.
2. [Restore the old matches after analytic approximation](matching.tex). An analytic function cannot change on just one interval. We perturb the law globally, correcting all the finite matching conditions at each stage. The increments become small enough on growing complex discs for the limiting law to be analytic and every previously specified solution to survive.
3. [Check the local energy Hessian and measurement consequence](consequences.tex). With any nonzero absolute noise allowance in the dissipative shear response, infinitely many members are compatible with a zero reading at every frequency in the specified low-frequency band. The best worst-case relative error over this sequence is 100%. Absolute error can still be small.

## Scope

The potential becomes arbitrarily negative along this sequence. That is precisely where a physically motivated restriction on the theory might matter. A scalar-free competitor has more entropy at the same mass and charge for all sufficiently late members, but its chemical potential differs. The construction establishes local tests only. It says nothing about stability at every spatial momentum or the existence of a microscopic dual.

These are existence arguments. We have no simple closed expression for the final couplings, calibrated astrophysical example or new observational prediction. Parallel AI agents contributed to the derivation and independent checks. No outside specialist has reviewed the paper.

## Reproduce

From this directory, use Python with SymPy and a TeX Live installation including Latin Modern, TikZ, titlesec and microtype.

```sh
python check_extension.py
pdflatex -halt-on-error -jobname=infinitely-many-horizon-areas manuscript.tex
pdflatex -halt-on-error -jobname=infinitely-many-horizon-areas manuscript.tex
```

The script checks algebra in the reconstruction, scalar form, tail estimates, local susceptibility calculation and measurement bound. The limiting construction and the analytic arguments need mathematical review.

## Subsequent work

[Gravity 16](../gravity-16/) gives a conditional answer to the first question below for a sequence chosen with stricter parameter bounds. [Gravity 17](../gravity-17/) gives a conditional counterexample for the second. The original Gravity 15 paper is unchanged.

## What remains open

Does stability at every spatial momentum restore finiteness? Can a theory with a lower bound on its scalar potential still support infinitely many different areas at these fixed inputs?
