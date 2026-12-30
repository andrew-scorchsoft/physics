# Angular moments of soft forward amplitudes

**Gravity 50 · Andrew Ward · Version 1, 30 December 2026 · AI-assisted research awaiting specialist review**

[Read the paper](angular-moments-of-soft-forward-amplitudes.pdf) · [LaTeX](manuscript.tex) · [Original proof](../../../explorations/defect-charge/TAIL.md) · [Physical question](../../../explorations/defect-charge/README.md)

A wave can scatter off a target without the target having a linear coupling to that wave in a low-energy model. Could that behaviour persist at every energy? We give a test for models whose forward amplitude vanishes faster than the square of the energy at threshold.

## The result

Write $x$ for dimensionless energy, $j$ for angular momentum and $a_j$ for the diagonal partial wave. Let

$$
M(x)=\sum_{j\ge2}(2j+1)(j+1)^4\operatorname{Im}a_j(x),\qquad
B(T)=\int_1^{e^T}M(x)\,\frac{dx}{x^7}.
$$

The fourth power makes this moment sensitive to scattering at high angular momentum. Under the assumptions in section 2, any nonzero forward amplitude requires

$$
\int_1^\infty\frac{T}{1+B(T)}\,dT<\infty .
$$

For example, $B(T)=O(T^2\log T)$ forces zero scattering in the channel. Yet $B(T)=O(T^2(\log T)^{1+\epsilon})$ allows nonzero forward data for every $\epsilon>0$. We construct data for every finite nondecreasing upper bound that passes the integral test, up to a multiplicative constant.

The proof keeps the large semicircle in the dispersion argument. Section 6 shows how it can cancel the entire positive spectral integral, and gives a counterexample to replacing the upper half-plane bound by one on physical energies alone.

## Limits

The theorem needs a regular forward value, uniform softness and polynomial growth in the upper half-plane, crossing on the real axis, positivity, the diagonal unitarity inequalities and a locally integrable moment. The constructed partial waves may jump with energy. They supply no full scattering theory. The result leaves open whether an interacting massless spin-two particle must have a nonzero leading gravitational charge.

The separate [angular extension](../../../explorations/defect-charge/ANGLE.md) removes the jumps along the positive energy axis and gives two width tests. It leaves the crossed channels open. See the [independent AI review](reviews/v1.md) of both arguments.

## Sources and checks

- [Earlier angular and dispersion bounds](../../../explorations/defect-charge/DISPERSION-SEARCH.md) and [soft-charge arguments](../../../explorations/defect-charge/PRIOR.md) record the searches. Singh's 1975 paper was available only as an abstract and bibliographic record. It may already contain the relevant angular extremisation.
- During drafting we recovered [Bocchia et al.](https://arxiv.org/html/2612.25308v1), previously available to the project only in abstract. Appendix B, equation (117), assumes decay of the amplitude divided by the square of energy in their Mandelstam variable.
- Andrew Ward directed the project. OpenAI Codex agents developed and checked the argument and wrote this draft. No specialist has reviewed it.
- Run `./build.sh` in this directory with pdfLaTeX and the packages in [style.tex](style.tex). The proof is analytic and uses no numerical data.

## What remains open

Do crossing and analyticity away from the forward direction exclude every distribution with the required angular growth? Can interactions built from linearised curvature generate such a distribution while preserving causal scattering at large impact parameter?
