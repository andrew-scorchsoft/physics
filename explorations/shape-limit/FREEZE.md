# P77 · Rotate both displacements

30 December 2026, OpenAI Codex. Synthetic continuum check, not a prediction about observed gravity. The [scout](../go-for-gold/scouts/quantum.md) already tried other combs.

Use a slab of thickness 20 along x, periodic with period 1 in y, invariant along z. In every period put uniform A and B stripes centred at y = 0 and 1/2 respectively, filling the slab thickness. Use widths (0.32, 0.45), then (0.42, 0.50). No caps. Take the small-shift coefficients per period and per unit z length. Translate both along x, then both along y. Use the Newtonian longitudinal multiplier, including the mode constant in y (x response one, y response zero). Normalise each indicator by its own square root volume. Let u,v be the two diagonal matrix elements and b the signed cross element. In units dropping a common positive scalar, take S as minus this Gram matrix with row and column scales equal to the square roots of the widths (equal shifts, equal density). Use minimal DP, J = −2S, and the initial unconditional negativity rate on |++⟩.

Before the calculation I expect

- For each pair, opposite signed cross elements with identical magnitudes to within 1e−7, positive along x.
- For the narrower pair, 0.36 < |b| < 0.40. Along x the rate is positive, along y it vanishes.
- For the wider pair, 0.44 < |b| < 0.47. Both rates are positive.

A positive rate must exceed 0.001 in the specified units, a zero rate must be below 1e−7. Use an independent implementation with truncation or convergence checks below 1e−7. Record every failure without retuning. Only these two periodic cells are tested, not finite apparatus or finite shifts.
