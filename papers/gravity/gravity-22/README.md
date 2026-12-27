# Charged horizons with identical response

**Gravity 22 · Version 1, 27 December 2026 · Research draft for review**

[Read the paper](charged-horizons-with-identical-response.pdf) · [LaTeX source](manuscript.tex) · [Literature search](PRIOR-WORK.md) · [Previous result](../gravity-20/)

**D57 asks whether bounded fourth derivatives restore finiteness. The proposed answer is no.** One tailored analytic action can realise an infinite sequence of charged planar horizon areas at the same mass density, charge density and chemical potential. Every positive derivative of the potential, the Maxwell coefficient and its reciprocal vanishes at both real infinities and has finite absolute integral. The bounds can depend on derivative order.

We can also prescribe the inverse charge susceptibility at fixed area on **each** of the listed solutions. For instance, all of them can have the value 3/4. That fixes the isothermal charge susceptibility at 3/2 and the ratio of fixed-charge heat capacity to entropy at 4/3 in our units. These equations follow from one extra independent response. The temperature and absolute heat capacity distinguish the solutions.

## What to check

1. [Target and contraction](target.tex). The interrupted D57 draft contained an integral equation and an exponential reference. We use electric curvature proportional to the small parameter k, keeping effects at order k² in the scalar energy.
2. [Incoming solution](join.tex). The centring integral matches the coefficient of the leading incoming error exactly. A weighted equation then propagates errors smaller than any power of k.
3. [Fixed-area response](static.tex). A variational calculation gives the limiting response 1 − 50/(40 + 9Λ). The constant in its denominator depends on a boundary contribution that would be lost by replacing the entire solution by the auxiliary target.
4. [Coupled modes](modes.tex). The old energy bound incurs a logarithmic loss at this scale. Keeping the gravitational part of an earlier total derivative avoids that loss.
5. [Exact response](match.tex). A two-parameter intermediate value argument gives a smooth solution. A local change preserving the mass integral supplies a fifth independent direction for the analytic correction.
6. [All derivative orders](bounds.tex). Moving the asymptotic electric coefficient at each finite stage makes the absolute integrals summable for any allowed list. The matching procedure preserves all five conditions at each label.

The coupled statement covers prescribed responses strictly between 67/92 and 1. For the homogeneous scalar form and the positive local thermodynamic Hessian alone, the interval is (1/4, 1). The construction gives a separate action for each chosen pair of lists. See Section 1 for the allowed areas.

## Reproduction

From this directory, use Python 3.10+, SymPy, NumPy, SciPy and TeX Live with Latin Modern, TikZ, titlesec and microtype.

```sh
python check_construction.py
python check_static.py
pdflatex -halt-on-error -jobname=charged-horizons-with-identical-response manuscript.tex
pdflatex -halt-on-error -jobname=charged-horizons-with-identical-response manuscript.tex
```

[Exact checks](check_construction.py) include [the wave algebra](check_energy.py) and inherited tests. [The numerical check](check_static.py) solves the original static flux problem on the auxiliary target and evaluates a trial energy by separate quadrature. It treats the short boundary interval as a jump. See the final page for the two grid sizes, truncations and results. Neither test constructs the infinite analytic law or verifies the whole proof.

The background and static argument use [Gravity 15](../gravity-15/). Exclusion of exponentially growing Fourier modes additionally assumes the physical reduction and endpoint conditions of [Gravity 16](../gravity-16/). Independent AI-assisted readings and calculations have checked the argument. No external specialist has reviewed it. We draw no conclusion about nonlinear stability, global thermodynamic preference or astronomical observations.

## Open questions

Can one extend the coupled result down to the thermodynamic threshold of 1/4? Would a common bound on the couplings in a complex strip instead restore finiteness? The proof identifies the estimates that would need to change.
