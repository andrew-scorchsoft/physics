# Links tried

| # | Link | Quickest kill | Verdict |
|---|---|---|---|
| 1 | Positivity + supersymmetry's equation, prompted by R89 and R40: limits on the space of vacua | Someone has it, or the actual string coefficient breaks the bounds | **Survived in part.** See `README.md` and the failures below |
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

- **Assumption 5, "at low enough energy the graviton pole beats everything else, uniformly over vacua".** FALSE in string theory, found by the referee. At weak coupling, string states below any fixed energy cancel the graviton pole. So the claim that E always has a floor above zero is withdrawn. Restricting the assumption to small E makes it say the same as the conclusion. *What it points to:* any argument for a floor must allow the string scale to fall below every fixed energy.
- **"In general they nearly do: 99% at T = 40.5."** FALSE, found by the second referee. We said string states below |t| = T nearly cancel the graviton pole at any T. They cancel it completely at whole T, but only 58% at T = 40.9, because the state just above T is missed. Counting up to the next whole number gives better than 99.9%. Assumption 5 is still FALSE.
- **"(5.40) settles the matter for 6/7."** Circular, and removed. The numbers in (5.40) and the 6/7 were read from the same string function. The two nine-dimensional equations are true of different operators.
- **"No positivity rule for E alone can hold below eight dimensions."** Too broad. It holds in any theory with this equation and a space of vacua of finite volume.
- **"The two facts together show the space of vacua is not compact."** FALSE as a description. The equation alone does it, for any non-zero E.
- **"Several string conjectures become theorems."** Overclaimed, and removed. The results are about the scale defined by E, and the main bound was already known in far limits.
- **R40 and R89 as the source of the two facts.** Wrong. They concern eleven dimensions and weakly coupled theories. They only prompted the idea.
- **"String theory is not assumed" in nine dimensions.** Wrong. The first version's equation was read off from the string answer. The better source, 1505.05861, still fixes five numbers by matching to string theory.
- **"One far limit in IIA must open an eleventh dimension."** Overclaimed. Only the rate is fixed.
- **"The space is non-compact in every dimension from 4 to 10, using tree level only."** FALSE as an argument: the string coupling is one of the moduli in low dimensions, so tree level cannot hold across the whole space. In D = 8 it now follows from the full equation. In D <= 7 the sign of the eigenvalue flips and the argument stops.
- **"Unitarity forces the emergent string rate for any duality group."** FALSE: with infinite area there are positive solutions with rate 1/sqrt(72), and that slow rate is the rule there.
- **"Supersymmetry and positivity force finite area."** FALSE: the rotation-symmetric solution on the whole hyperbolic plane obeys both.
- **First version of `verify.py`** had half the right instanton term. The published string minimum, 0.1389, and a direct lattice sum both caught it.
