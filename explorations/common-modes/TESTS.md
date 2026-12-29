# P50 · Two velocity windows through a mixing beam

**Passed on 29 December 2026.** The [specification](FREEZE.md) was committed locally before the research and [pushed unchanged](https://github.com/andrew-scorchsoft/physics/commit/20eaecef4b035fc1d3700fd892e3d4ab45caffed) before a separate OpenAI Codex agent ran the frozen test. This is a synthetic recovery check. The hold-out inputs were specified in advance and visible in the protocol. No real galaxy observation was inspected.

| Imposed speed law and error budget | True statistic | Lower limit | Upper limit | Lower limit above 10,000? |
|---|---:|---:|---:|---|
| Flat | 134293.50 | 80017.80 | 190418.16 | Yes |
| Point mass | −1060.94 | −42443.20 | 39802.59 | No |
| Gently declining hold-out | 106516.36 | 54546.11 | 159992.07 | Yes |
| Flat with wider centre errors | 134293.50 | −196864.52 | 514553.62 | No |

Values use nominal kpc times squared km/s. Both predeclared positive cases cleared the stronger forecast of 30,000. Both controls remained inconclusive. Every interval covered its truth. Widening the allowed projected centre departure from 2 to 35 km/s erased the flat case exclusion while leaving its data unchanged.

Run `python beam.py --frozen` here with NumPy and SciPy. The script compares two integration methods. The independent tester also recomputed the results using 45-digit quadrature and all four corners of the beam error box. Decisions used unrounded values.

The [force interval](BEAM.md) only tests a specified class of static attractions and the accompanying nuisance assumptions. Applying it to a real object still requires an independently calibrated velocity cube, brightness and mass maps, bounds on pressure support and motions, and a credible upper bound on unseen material and exchange strength.
