# Links tried

| # | Link | Quickest kill | Verdict |
|---|---|---|---|
| 1 | R89 (positivity) + R40 (Laplace equations): limits on the space of vacua | Someone has it, or the actual string coefficient breaks the bounds | **Survived.** See `README.md` |
| 2 | R59, R76 + R41, R45, P01: fewest runs for *any* gravity-entanglement test, and the best run length | Already published | Alive. Reasoned only, not calculated or searched. The number of runs is set by the relative entropy of entanglement of the state, so the best run should be shorter than the time to reach full entanglement |
| 3 | R46, P06 (horizon steps) + R45, R111: do steps stop a black hole destroying superpositions? | Already published | Half is published (Fahn and Pesci, 2507.16911 and 2507.18709, known to us through our own notes). Dropped |
| 4 | R35 + R85, R92: single-system tests up to third order cannot show gravity is quantum | Already known | The substance is known (1311.4558, 1308.4239; from search notes, not reopened). Dropped |
| 5 | R35 + R110, R111: classical waves copy graviton decoherence | Already known | True to second order, and known in kind. Dropped |
| 6 | R37 + R89: any heavy charged matter roughens extreme horizons | Follows from old results | Yes, from the Euler-Heisenberg terms. Nobody would act differently. Dropped |
| 7 | R43 + R85, P02: gravitational redshift as "watching" a clock | Clocks already rule it out | Two-level clocks do. R42's multi-level loophole escapes, and that is already in T05-101. Dropped |
| 8 | R86 + R46: a horizon as a finite, reversible go-between must hold a qubit | Is a horizon finite and reversible? | No. FALSE as a link |
| 9 | R38 + R40, R89: fewer dimensions at short distance against positivity | Does positivity cover the graviton's own propagator? | No. Dropped |
| 10 | R54 + R68, P10, P13: fat-graviton limit and blur window | Different data? | The same data twice. Dropped |
| 11 | R50, R52, A08 + R04: rotation-curve wiggles against dark forces | Strength of A08 | A08 has only 16% power, and the idea is published. Dropped |
| 12 | R115, R116 + R84: classical gravity in an inflating universe | A number for our universe | None: ours is not de Sitter. Dropped |
| 13 | R39 + R106 + R46 | Do they share an assumption? | None found. Dropped |
| 14 | R97 + D30: the fourth-order test | Can it be done quickly? | No. Left to D30 |

Rows 2 to 14 were killed or parked by argument and by reading our notes, not by a calculation.

## Failures inside link 1

- **"The space is non-compact in every dimension from 4 to 10, using tree level only."** FALSE as an argument: the string coupling is one of the moduli in low dimensions, so tree level cannot hold across the whole space. Now claimed for D = 9 and 10 only.
- **"Unitarity forces the emergent string rate for any duality group."** FALSE: for an infinite-area space there are positive solutions with rate 1/sqrt(72). Finite area is needed.
- **First version of `verify.py`** had half the right instanton term. A comparison with the published string minimum, 0.1389, and a direct lattice sum both caught it.
