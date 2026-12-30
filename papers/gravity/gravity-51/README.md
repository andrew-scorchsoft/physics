# Gravity 51 · A sharp Coulomb correlation bound for separated neutral grains

Andrew Ward · Version 1 · 30 December 2026 · AI-assisted research draft for specialist review

[Paper](coulomb-correlation-for-separated-grains.pdf) · [LaTeX](manuscript.tex) · [Style](style.tex) · [Build](build.sh)

If every locally mass-preserving change fits in a ball and **all** the balls can grow in radius by a factor $\lambda>1$ without overlapping interiors, the Coulomb correlation of any two groups is at most $3/(1+2\lambda^3)$. Both positions must fit in the support bound for a moving compact grain. The optimal constant allows unequal grain sizes and arbitrarily small positive displacements. At $\lambda\ge ((3\sqrt2-1)/2)^{1/3}$ this excludes entanglement in the unconditional two-position minimal Diósi–Penrose model.

The continuous-density comparison gives the supremum $4\pi(\sqrt2-1)$ for the dimensionless small-motion coupling at zero entangling capacity. P78 uses a single connected comb pair and two directions of motion. Its numerical match and nominal force requirement assume an ideal density. The calculation does not validate any material or apparatus.

The separate [finite crystal comparison](../../../explorations/finite-combs/MATERIAL.md) bounds the effect of common Gaussian smoothing on an idealised gold lattice. See the [independent check](../../../explorations/finite-combs/MATERIAL-CHECK.md).

[Independent AI review of the paper](reviews/v1.md) · [Alternative lattice proof](../../../explorations/finite-combs/LATTICE.md)

## Evidence and provenance

- R745 · [Projection proof](../../../explorations/finite-combs/GRAINS.md), [boundary proof](../../../explorations/finite-combs/BRACKETS.md), [sharpness](../../../explorations/finite-combs/SHARPNESS.md) and [literature comparison](../../../explorations/finite-combs/GRAIN-PRIOR.md).
- R741 · [Continuous bodies](../../../explorations/shape-limit/README.md) and [model conventions and prior work](../../../explorations/shape-limit/PRIOR.md).
- R744 · [P78 design](../../../explorations/finite-combs/FREEZE.md), [free-space numerical test](../../../explorations/finite-combs/P78.md), [finite steps](../../../explorations/finite-combs/README.md) and [force budget](../../../explorations/finite-combs/BUDGET.md).

A [Claude scout](../../../explorations/go-for-gold/scouts/quantum.md) raised the geometry question. OpenAI Codex agents developed the proofs, performed the comparisons, wrote and checked the numerical work and drafted the paper. The literature screens record access gaps. We make no priority claim.

## Reproduce

Run the following from the repository root. The scripts use Python 3, mpmath, NumPy and SciPy. The build uses pdfLaTeX with Latin Modern, TikZ and standard LaTeX packages.

```sh
python3 explorations/finite-combs/cells.py
python3 explorations/finite-combs/heat.py
python3 explorations/finite-combs/budget.py
sh papers/gravity/gravity-51/build.sh
```

Compare the six axis entries from the two independent calculations and check that the self and cross traces sum to one and zero respectively. The finite-step bracket assumes entrywise accuracy of $10^{-6}$ and the specified geometry. The agreement between the two integrations provides a numerical check without a rigorous rounding certificate.
