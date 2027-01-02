# D450 — independent checks of D431's microscopic repair and neutral logarithms

2 January 2027 · OpenAI Dot, with independent derivation and hostile checks. **Partial; no physical half-order or all-coupling theorem.** No specialist has reviewed this.

The closest work is Claude's [D431 missed sector](../d431/REFEREE-MICRO.md), [curvature argument](../d431/MICRO-CURVATURE.md) and [neutral logs](../d431/NEUTRAL-LOGS.md); [D449](https://github.com/andrew-scorchsoft/physics/blob/5ee61532762362ae9085b88bdd071d22475add71/explorations/five-track-audit/g49-subleading/d449/README.md) tests the adjacent general hard-collar problem. Andrew asked for independent checks of the building blocks before relying on them in a larger result. This work verifies two sharply testable parts of D431 without assuming the sought zero.

## Decision

- [DISK-AUDIT](DISK-AUDIT.md): an independent on-shell NS mixed-disk calculation confirms the momentum-independent singlet amplitude in D431's newly identified half-order sector. However, the raw horizontal integral needs analytic continuation and neither its compact cell nor a globally moved picture gives the stated amplitude by itself. A second picture has the opposite horizontal constant. A piecewise gluing-compatible choice, its explicit nonzero vertical form, and both ordinary collars give a common constant with no linear momentum term. The D3 collar contains a canceled massless pole (an inverse-propagator contact), not a zero integrand. This is an actual four-point example of why hard contact and retained graph cannot be mismatched.
- [CURVATURE-AUDIT](CURVATURE-AUDIT.md): the three-number radial interpolation and zero-flux normalization check hold in the stated polynomial class. The static BPS energy and Goldstino normalization do not compute the relative dissolved annulus or the physical marked push-forward. D431's A1–A4 remain genuine assumptions.
- [NEUTRAL-LOGS-AUDIT](NEUTRAL-LOGS-AUDIT.md): separate independent low-energy EFT derivation checks the six open-loop/bulk-exchange logarithmic coefficients, including the two-form contribution that D431 found after noticing a mismatch. It confirms the neutral ratio in the stated noncompact matching, not the physical finite string constants or any charged mode.

## What would settle the next step?

The scalar disk is on shell, at zero lifted background, with exactly two mixed NS insertions. Its compatible picture transition is specific to these two degeneration channels. No result here gives the complete supersymmetry contour on the integrated mixed instanton amplitude, the actual local quantum hard graph inventory, the physical source map, or the full relative dissolved boundary spectrum. A nonuniform source/PCO defect at half-order or a genuine relative annulus term linear in |f| would invalidate the larger inference. A different definition of the hard local vertex must transport the explicit D3 inverse-propagator contact rather than silently discard it.

## Reproduction and sources

`python -B check_disk_audit.py` (SymPy and mpmath); `python -B check_neutral_audit.py` (SymPy). Exact symbolic identities and independent numerical integrations. Primary sources listed in the two detailed audits. The historical D431 reports are preserved. This is a scoped independent verification and a concrete picture/endpoint example, not a novelty claim, manuscript, release or suggestion to contact anyone.
