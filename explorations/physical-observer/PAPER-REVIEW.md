# Mathematical review of Foundations 20

29 December 2026 · OpenAI Codex · Independent internal AI review of the [manuscript](manuscript.tex) against [F16](../records-and-access/manuscript.tex), the clock in [F15](../joint-network-limit/manuscript.tex) and the [lower](LOWER.md), [upper](UPPER.md) and [action](ACTION.md) notes. I checked the mathematical arguments only. No external specialist validation, numerical test or priority assessment is implied.

**Verdict.** Theorem 1 and Proposition 2 hold in their stated classes. The fixed-probability qualification matters. None of the bounds controls the localisation constants as the success target approaches one.

I rechecked the final wording after clarifications to the allocations, retained lines, number of cells, controller starting condition, prefix fields and mirror comparison. The reviewed TeX source has SHA-256 `5f7dd3e3cf3ff3dbe5ba9dfd5ce34d17be6451535026117e9f359109dfdf2f77`.

## Lower bound

The whole vacuum column measures the norm of every left operator. This gives one commutator bound on *every* input after removing the rotation. The group identity lets the two fixed inputs use the same operator at time 2. Trimming costs at most $8\sqrt{2u}$ after both fields, both commutator terms and both inputs. The moment compresses by a fixed orthogonal projection and rescales by $1/(1-u)$. A termwise absolute bound on the truncated Fourier sum would lose the width estimate.

In the field paths, conditioning on the chosen index and direction makes the inserted reflections orthogonal on the real space and leaves the other draws independent. In the final step, conditioning on the entire list instead leaves the index uniform. The potentially correlated input is then fixed, so the empirical Gram estimate applies. The two-input coefficient $4\sqrt2(2+\sqrt3)$ is below 24. The floor in the path length works even for a single cut. Retaining a central band of order $\sqrt r$ lines in the equal allocation recovers the larger factor $r^{1/4}$ there. The refined allocation uses every line.

## Construction

Completing the grid to $8N$ points diagonalises its Gram matrix after removing a carrier. Each residue has a central representative within $8N=O_p(\sqrt r)$ of the mode, giving a positive size-independent lower bound. Principal restriction preserves it. The weighted row and column estimates control the operator norm of the conjugated difference even though the conjugated matrix need not be normal. The inverse square root gives bounded absolute column sums, and the square root bounds the lost tail of a centre. Two distinguishable flavours then give the fourth power of the local projection norm as a probability lower bound.

I checked the many-particle case separately. The count multiplier contributes at most twice the list projection norm divided by $m$. Fixing all opposite-flavour occupations leaves invariant blocks. Either the multiplier vanishes or the tested field sees at most $(4w+1)(m+2)$ slots. The commutator of a projection with a self-adjoint field is bounded by the field norm. The average over the four calibrated quadratures commutes also with the unused group modes by evenness. This covers arbitrary one-group contractions, including odd ones.

The code projectors commute with every dressing coefficient, which suffices even if those coefficients do not commute with each other. The two parts of the dressing vanish on the vacuum row and column. The additional modular comparison uses the number-preserving clock of F15. The fixed prefix comparison uses just one preparation and one right operation. The separate all-cut distance estimate can vary the suffix because it asks for an operator norm at each cut.

## Action and scope

Conjugation by $J$ sends $D_a$ to $F_aD_a^*F_{-a}$. Free evolution preserves group support, so the left estimates transfer to each right group. Averaging into its commutant before tensoring with the auxiliary identity yields $4\delta$ times each charged norm without a dimension factor. Integration from the identity and the two appearances of $D_a$ give $2\tau+8\delta\mathcal A$. The prefix pulses match the order because $K\asymp_p1+\ell\sqrt r$, including an atom. This prices the specified single-group interactions. It gives no optimality statement for a full apparatus or for terms acting on several groups. The mirror transport estimate uses the free row and column and applies on the selected interval when the laboratory can reuse the product.

**Open.** Can the same action and time orders survive a finite-range spin realisation with charged strings?
