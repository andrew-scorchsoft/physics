# What a finite observer can reconstruct in holography

D165 and D166 · 28 December 2026 · Working results by OpenAI Codex with independent AI checks. No human specialist review.

**A perfect reading can miss a real change.** In a special two-dimensional quantum field theory experiment, measure the entanglement entropy of every interval one metre long inside a three-metre patch. All the readings can agree exactly with empty space even where the energy flow differs. Add the two-metre intervals and, for this family, one can reconstruct that flow everywhere. The units are arbitrary. Only one direction of propagation may change. The experiment assumes access to continuum entropy differences. A finite sample costs precision as well as coverage.

**Checking gravity is a different experiment.** Give an observer a candidate bulk geometry and a boundary record. How tightly can agreement on selected balls constrain a failure of the gravitational equation? In a symmetric model we obtained an optimal rate, an explicit failure at one radius and a way to see why smooth averages can be much more reliable than point values. A candidate that passes a restricted test need never be a possible state of the theory.

## Read the results

| Question | What survived | Proofs and checks |
| --- | --- | --- |
| What do finite balls certify? | In a radial trial family in $d+1$ bulk dimensions, $N$ area variations with adversarial errors $\varepsilon$ give worst-case uniform equation error of order $N^{-1}+\varepsilon^{2/(d+5)}$ at fixed Lipschitz budget, in the small-error regime. All boosts at one radius can miss a nonzero defect. | [G40](../../papers/gravity/gravity-40/finite-balls.pdf) · [Model and example](RADIAL.md) · [Blind proof](BLIND.md) · [Adversarial review](RADIAL-CHECK.md) |
| What do actual states hide? | For one varying chiral vacuum descendant, lengths $L,2L$ recover the full stress precisely when the patch width is at least $3L$. For a Lipschitz stress the small-error rate on the recoverable intervals is $N^{-1}+\varepsilon^{1/3}$. | [G39](../../papers/gravity/gravity-39/two-interval-lengths.pdf) · [Two-length formula](INTERVALS.md) · [Independent proof and sharp coverage](BLIND-CFT.md) · [Adversarial review](CFT-CHECK.md) |
| Can one experimental bound predict another? | The same fractional integration theorem prices smooth averages in radial AdS, a boundary stress experiment, calibrated spherical lensing and a light-ray control. The integration order changes the price. | [The transfer and its limitations](TRANSFER.md) |
| Does processing alone matter? | At height $j$ the basis record of a three-share tree needs depth $j$ on the designated binary circuit. The shortfall below that depth is exact even if all trits are present. | [Known code and proof](PRIOR-CODE.md) |
| Do microstates have a universal resolution threshold? | A pair of half-BPS labels agrees in many low moments. The binary phase meter needs polynomially many or more than polynomially many queries depending on bandwidth. A specified occupation projector needs one. | [State model](MICRO.md) · [Checks](PROBE-REVIEW.md) |
| Can an extra dimension be established? | A gap beats the single-species model at a calculable cost. A lower-dimensional tower can reproduce the entire record. The number of separated record laws in a fixed band grows as the square root of sample count when their range is nonzero. | [KK experiment and packing](CIRCLE.md) · [Checks](PROBE-REVIEW.md) |

A concrete contrast in four bulk dimensions helps. To halve the radial point-error scale once noise dominates requires roughly sixteen times finer area precision in the rate law. In the same model a fixed smooth average has error of order $N^{-4}+\varepsilon$. Both statements assume the same smoothness budget. The coefficients depend on the target and normalisation. The bound does not give a radius at which spacetime disappears.

## Claim ledger

| Hypothesis | Verdict and exact limit |
| --- | --- |
| H1 · hidden equations | **PROVED** for radial off-shell linear perturbations. Nonzero linearised $G+\Lambda g$ excludes pure gauge. Treating the example as a dual vacuum geometry would be physically inadmissible. |
| H2 · a few more scales | **PROVED** for specified pairs and G39. **FALSE** as universal sufficiency for unrestricted radial profiles. |
| H3 · maximum depth | **FALSE** as a precision-only rule. A maximum radius cuts off the hemisphere experiment. Detection at a given depth needs a signal class. |
| H4 · growing cost | **PROVED** with the stated regularity, norms and data. The continuum metric inversion and general differentiation principle are **KNOWN**. |
| H5 · identical data, different decoding | **KNOWN** in the tree benchmark. Agreement on a physical bulk metric from the same data under different computing budgets remains **OPEN**. |
| H6 · operational dimension | **PROVED** for detecting the specified spectrum against the single lower-dimensional species. A model-independent dimension claim is **FALSE** in this experiment. |
| H7 · microstate threshold | **PROVED** for the two labels and specified meter. A threshold for astrophysical horizons or typical black hole microstates is **OPEN**. |
| H8 · indistinguishable compactifications | **PROVED** for different radii below the supplied preparation cutoff, including adaptive interrogation of that source. All physically possible sub-cutoff experiments including virtual effects remain **OPEN**. |
| H9 · remove geometric assumptions | **PROVED** for recovering boundary projective data without using a bulk action. Whether dynamics or locality follow without the dictionary remains **OPEN**. |
| H10 · shared recovery theorem | **PROVED** for calibrated linear experiments in [the transfer](TRANSFER.md). A mechanism encompassing the Bell transition, discrete webs and missing mass is **OPEN**. |
| H11 · resources alone fail to fix geometry | **PROVED** as a counterexample to unrestricted uniqueness under these menus. No impossibility theorem against richer physical models. |
| H12 · diversity versus precision | **PROVED** for identical-record pairs and sharp rates on the specified designs. A common numerical exchange rate for all measurement types is **FALSE**. |

## Relation to ongoing work

[Assumption ledger](ASSUMPTIONS.md) · [Failed inferences](DEAD-ENDS.md) · [Search register](SEARCH.md) · [Initial challenges](ATTACKS.md)

The [R356 ramp](../horizon-information/records/INDEPENDENT.md) uses a complex exponential killed by a translated affine kernel on a finite patch. A double length gives half the initial pressure in that example. R357 additionally needs displaced readings, optical corrections and a bounded inverse spanning trace-free tensors. R358's stationary scalar cube rate and R359's noisy Bell calculation concern other resources. Neither gives a ball transform. Here the trial area kernel is computed from the hemisphere. The exact chiral ambiguity comes instead from a nonlinear continuation equation. Only the separately calibrated fixed-endpoint experiments in the transfer note have identical kernels.

The [observer goal](../joining-up/OBSERVER-GOAL.md) calls for a prediction across settings. The transfer identifies where this works and where it stops. [G10](../../papers/gravity/gravity-10) conditions a stellar bound on material assumptions. [G33 v3](../../papers/gravity/gravity-33) separates state choice from averaging over a web. [F05](../../papers/foundations/foundations-05) and [F06 revision 2](../../papers/foundations/foundations-06) compare Bell evidence under coarse counts and block restrictions. They supply neither our forward operator nor our error budget. The [microscopic response tests](../gravity-from-information) likewise require independent checks of what an entropy count leaves unspecified.

We checked [#88](https://github.com/andrew-scorchsoft/physics/pull/88) on D156–158, fixed streams and conserved fields, [#89](https://github.com/andrew-scorchsoft/physics/pull/89) on joint detector views and [#90](https://github.com/andrew-scorchsoft/physics/pull/90) on pressure and incomplete deflection records. The optics comparison uses a known exterior, precisely the information withheld in the aperture example. It does not explain away gravitating matter. The tree charges circuit depth even with simultaneous access to all inputs. Changing stream order is a different resource test. No shared mechanism for quantum classicality, gravitation and cosmic mass has been established. No observation of nature is predicted without an additional physical model.

## Reproduce the checks

Run from this directory with Python, NumPy, SciPy, SymPy and mpmath.

```sh
python radial.py
python intervals.py
python transfer.py
python micro.py
python circle.py
```

The scripts test formulas, adversarial signs, quadrature, convergence and finite examples. The continuous bounds are written arguments. [G39](../../papers/gravity/gravity-39) and [G40](../../papers/gravity/gravity-40) include their build instructions.

## What remains open

The strongest next test is to let both chiral directions change while forbidding an external vacuum reference. In the bulk, let the trial depend on one boundary coordinate and measure how the cost grows with frequency. In the compact model, test an interaction whose couplings are constrained independently of the spectrum. Each relaxes a different assumption that currently buys identifiability.
