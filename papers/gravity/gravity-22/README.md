# Charged horizons with identical response

**Gravity 22 · Version 2, 27 December 2026 · Research draft for specialist review**

[Read the paper](charged-horizons-with-identical-response.pdf) · [LaTeX source](manuscript.tex) · [Version 1](https://github.com/andrew-scorchsoft/physics/blob/51d8a10ea2505c741a4009f5f4e9017c236fe3ad/papers/gravity/gravity-22/charged-horizons-with-identical-response.pdf) · [Gravity 20](../gravity-20/)

## What can an electrical measurement tell us about the area?

One tailored analytic action can realise infinitely many charged planar horizon areas at the same scaled energy density $E$, flux $Q$ and chemical potential $\mu$. Even the same fixed-area charge derivative can occur on every branch. Temperature distinguishes the areas because $4\pi T H_A=g=3E/2-Q\mu$.

The sharp response range for nonconstant scalar profiles with positive local energy Hessian and nonnegative constrained homogeneous form is

$$
\frac{\mu^2}{3E}<\left(\frac{\partial\mu}{\partial Q}\right)_h<\frac{\mu}{Q}.
$$

For fixed $Q,\mu,g>0$, **every sequence** of derivatives strictly inside this interval can be prescribed at the respective areas of any list allowed by Section 2. The construction also passes the coupled spatial form tests at every momentum. Excluding exponentially growing physical modes assumes the reduction, reconstruction and endpoint conditions of [Gravity 16](../gravity-16/). Every derivative of positive order of the scalar potential, Maxwell coefficient and reciprocal tends to zero and has finite absolute integral on the real line. The bounds may depend on derivative order.

With $Q=\mu=g=1$ the interval is $(1/4,1)$. Version 1 reached only $(67/92,1)$ with its sufficient coupled estimate. Setting the derivative to $1/3$ everywhere fixes the isothermal susceptibility at 4 and the heat capacity per entropy at 3. These are consequences of one additional measurement. Alternatively the isothermal susceptibility can grow as quickly as desired while temperatures approach a finite positive limit.

## Where to check the proof

1. [Necessity](necessity.tex), Sections 3–5. The lower bound follows from the Hessian. A constrained two-variable energy calculation gives a strict upper bound even if the scalar turns. A compatible constant scalar can saturate it.
2. [Target](target.tex) and [incoming solution](join.tex), Sections 6–12. Centring an electric profile selects an exact exponential reference. Matching the incoming coefficient permits repeated extensions along the field line.
3. [Static response](static.tex), Sections 13–15. Matching upper and lower variational bounds gives the limiting tuning law. The boundary interval changes its leading coefficient.
4. [Longitudinal trial and sufficient wave estimate](modes.tex), Sections 16–20. A constrained small-momentum trial recovers the thermodynamic threshold. Keeping the electric derivative square and redistributing the scalar energy controls all momenta above it.
5. [Exact matching](match.tex) and [analytic limit](bounds.tex), Sections 21–27. A mass-preserving change of the electric profile gives a fifth independent direction. It keeps each charge response exact after analytic approximation.
6. [Signed extension](contrast.tex) and [spectral interpretation](context.tex), Sections 28–30. With only the homogeneous test, any finite charge derivative below the upper endpoint can occur, including a list unbounded below. Below the threshold there is a negative longitudinal master eigenvalue at every sufficiently small nonzero momentum. No physical converse is assumed.

The proof uses background and static results from [Gravity 15](../gravity-15/). Independent AI-assisted calculations and reviews checked the inequalities, endpoint arguments, numerical limits and matching. No external specialist has reviewed this draft. It makes no claim of nonlinear stability, global preference or astronomical prediction.

## Research record

- [Regularity and identical responses](PRIOR-WORK.md)
- [Sharp interval and wave test](D61-PRIOR-WORK.md)
- [Signed responses, diffusion and the marginal case](SIGNED-PRIOR-WORK.md)
- [Original disproof attempts and outcome](D61.md)

The former D61 and D62 on this branch are D67 and D68 in the combined numbering to avoid overlap with Gravity 21. The original note filenames remain available. D57 and D67 close conditionally. D68 asks about a bounded complex strip and D69 about nonnegativity at exact Hessian equality.

## Reproduction

From this directory, use Python 3.10+, SymPy, NumPy, SciPy and TeX Live with Latin Modern, TikZ, titlesec and microtype.

```sh
python check_construction.py
python check_static.py
pdflatex -halt-on-error -jobname=charged-horizons-with-identical-response manuscript.tex
pdflatex -halt-on-error -jobname=charged-horizons-with-identical-response manuscript.tex
```

[Exact checks](check_construction.py) run the inherited identities, [version 1 algebra](check_energy.py) and [version 2 algebra](check_sharp.py). The [numerical check](check_static.py) solves the original static flux equation and evaluates the trial energy by separate quadrature on the auxiliary profile. It models the short boundary interval by a jump. Page 32 reports the grid sizes, truncations and values. These tests do not simulate the final action or formally certify the analytic proof.
