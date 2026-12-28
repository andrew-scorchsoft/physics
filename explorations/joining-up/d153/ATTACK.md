# D153. Can extra rotations repair the frequency spread?

**NUMERICAL**, 28 December 2026. Test a favourable reduced model, with a uniform transverse plateau and no noise. At each light-front fraction z the receiver rotates two species by exp(−izθA). With X the exchange matrix and Z the diagonal (1,−1), try a π/2 pulse about X, followed by π about each of −X/4 ± √15 Z/4. At z=1 both corrections are minus identity. Their signed generator sum cancels the derivative of the central rotation in the product. This uses five times the absolute area. A fixed finite area can be large.

For a uniform probability density on 1±δ, [attack.py](attack.py) integrates the remaining source probability by Gauss quadrature. It checks the trigonometric products by direct matrix exponentials and the single pulse by exact integration.

| Half width δ | One pulse | Three pulses |
| --- | ---: | ---: |
| 0.25 | 0.049842 | 0.014439 |
| 0.10 | 0.008184 | 0.000441 |
| 0.05 | 0.002054 | 0.0000283 |

A lower bound inferred from the single cosine would be unsafe. This calculation tests a candidate escape, without identifying the general field limit or certifying a particular laboratory budget. Even arbitrarily many pulses at bounded total area must be considered. A residual in this toy limit alone would not settle the decoder question.
