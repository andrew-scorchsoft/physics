# Four tests of what a horizon reveals

**Update, 28 December.** The [Gravity 31 supplement](../tests/sample-size.pdf) gives sharp spherical rates. [Gravity 34](../tests/short-pulses.pdf) answers the separate question of comparing identical inputs. [Proofs and checks](../tests/README.md).

27 December 2026 · [Plain-language guide](START-HERE.md) · [Original thought experiments](../ORIGINS.md) · [Previous results D81–86](../follow-up/README.md) · [Review and repairs](../independent-review/REPAIRS.md) · [Handover](LOG.md)

These are AI-assisted mathematical drafts. We have written proofs, separate adversarial readings and limited symbolic and numerical checks. No outside specialist has evaluated these additions. An unsuccessful priority search does not establish priority. We make no claim to a real-world detection or to a derivation of gravity from information.

## D95 · The sharp absorption law through final marginal mass

**[Gravity 29 supplement](final-absorption.pdf)** · [Parent](../follow-up/absorption/fixed-energy-absorption.pdf) · R259–260

Prescribe the positive energy $E$ of a spherical massless scalar pulse. Use the initial horizon radius as unit length. For duration $d$ the least possible fraction absorbed is the entry below divided by $d^2$ to leading order.

| Conditions | Stopped flux | Radiation field also returns |
|---|---:|---:|
| Immediate reading, no derivative ceiling (G29) | 9.86960 | 80.76291 |
| Immediate, fixed squared derivative ceiling $B$ with $E/B=1$ | 11.54920 | 84.89493 |
| Delay $s$ with $ds\to\infty$, including final marginal mass | 39.47842 | 157.91367 |

The upper construction for the last row cancels the slowly varying part of the outgoing wave in an energy estimate. Otherwise backscatter could cost as much as the leading minimum. The argument controls every finite time and passes to the increasing mass limit. It makes no claim of complete spacetime settlement. In the last row any fixed $B>0$ permits the same limit. A ceiling on the *scaled* quotient instead can force that row even at switch-off.

For $ds\to\gamma<\infty$ and a fixed unscaled ceiling $\int |f'|^2\le B$, the new term is $E u(1)^4/(2B)$ added to the G29 quadratic cost for a unit profile $u$. The incident input has a necessary exponential deficit on a time scale $1/d$ before switch-off. A linear ramp overpays by a factor $4/3$ on that term.

[All delays](settled.md) · [Inverse derivative and independent shorter-time route](tailproof.md) · [Endpoint proof](budgetcheck.md) · [Tail referee and unit-switch bridge](reftail.md) · [Endpoint referee](refbudget.md) · [Before](tailprior.md) and [after](lastprior.md) searches

## D96 · A finite change in relative velocity

**[Gravity 30 supplement](tidal-impulse.pdf)** · [Parent](../follow-up/collision-paper/retimed-pulses.pdf) · R261

The original crossing sits at the boundary of the controlled domain. Extend the quiet initial data by a fixed radial distance. A chosen infaller can then meet two identical translated pulses from one exterior. As the incident energy tends to zero across backgrounds in the same theory, a scalar-gradient invariant stays bounded while an angular tidal component reaches order $\epsilon^{-2}$ for a time of order $\epsilon^2$. The extra radial tide vanishes in integrated absolute value. The transverse impulse remains between positive constants. Its exact limiting strength is unknown.

Two fixed proper-time readings detect a decrease in relative velocity for initially comoving, infinitesimally separated particles. This is stronger than bounding a prescribed time average. It still requires a designed delay and a trajectory chosen to meet the crossing. It gives no finite-body or nonspherical stability estimate.

[Extension and encounter](detproof.md) · [Relative motion](kick.md) · [Adversarial check](refdet.md) · [Sign and transfer check](refkick.md) · [Before](detprior.md) and [after](lastprior.md) searches

## D97 · Causal order, a second light front and compactness

**[Gravity 31](second-expansion.pdf)** · [Definitions](geometry.md) · [Proof](orderproof.md) · [One sample](observer.md) · R262

A single labelled Poisson sample in a controlled four-dimensional neighbourhood can reveal whether the other front expands. We count events on the near side that have a specified number of successors before a marked slice. Inspecting the order within two far successors gives **zero** response to the missing first-order component. Counting comparable pairs within three gives $19/2730$ in the stripped convention, with positive response for every fixed larger count. With two mixed successors the closed chain gives $11/300$. Ignoring their order loses the signal.

The closed chain already occurs in [Homšak and Veroni's code](https://github.com/vidh2000/MSci_Schwarzschild_Causets/blob/72eebab99aa505c4a8ac0052c02713437684a0ee/src/cpp/embeddedcauset_bhmolecules.cpp#L872-L925). The ordinary defect and thinning method appear in an [unrefereed candidate](https://github.com/ipitchford/horizon-molecules-single-sprinkling/blob/v0.1.1-candidate/manuscript.tex). Our result concerns the missing curvature information. This justifies a separate paper with a direct application to the matched dusty and black-hole histories of Gravity 26. Different choices of slice can match all ordinary means through first order while leaving the other expansions opposite.

**Without a ruler.** Suppose the sample density is constant but unknown. For a fixed observation window of positive finite four-volume $V$ and expected count $\nu$, both integrated expansions divided by $V^{1/4}$ and area divided by $\sqrt V$ have mean squared error $O(\nu^{-1/3})$. Combining them gives a consistent estimate of $2m/r$ on a round symmetry sphere with a symmetry-invariant slice. A tolerance fixed in advance is missed with probability $O(\nu^{-1/3})$. No usable finite-density constant follows yet. A freely varying unknown density can mask even the sign, with exactly the same order law and intrinsic horizon metric.

[Unknown scale and counterexample](nodensity.md) · [Compactness](compactness.md) · [Implementation](estimate.py) · [Recalculation and matched pair](reforder.md) · [Fresh check](refmass.md) · [Initial](orderprior.md), [final](orderfinal.md) and [mass](massprior.md) searches

## D98 · A sharp finite test for signed focusing

[Theorem and proof](signed.md) · [Adversarial check and zero test](refsign.md) · [Numerical comparison](signed_check.md) · [Initial](signprior.md) and [final](lastprior.md) searches · R263

For positive radius intervals at fixed affine readings, with specified room on either side, an explicit convex minimisation over log radii and concave maximisation over weights decides whether a smooth radius can fit **every** test in the signed bound. For radii 2, 1, 2 at unit spacing with unit end collars the infimum of $Q$ is approximately 2.3965485. Every larger value works. Equality at a positive threshold fails. These are geometric statements. The hypothesis is a quadratic-form inequality with all smooth compactly supported tests. We impose no matter theory and construct no quantum state. Keep this as a technical extension to [the reversal problem](../reversal.md) until the allowed test functions have a more direct physical application.

## Reproduction

Run from this directory using Python with NumPy, SciPy and SymPy. The drafts use the Markdown proofs as sources, the G29 preamble, Pandoc 3 and Tectonic.

~~~sh
python budget_check.py
python tide_check.py
python rank.py
python mixed.py
python estimate.py
OPENBLAS_NUM_THREADS=1 python signed_check.py
python typeset.py
~~~

* Shooting and a 15-dimensional polynomial minimisation agree to eight decimal places in eight limiting absorption problems. Neither calculates the infinite-time coupled evolution.
* The curvature check derives the angular component directly from the metric. There is no simulation of the nonlinear geodesic encounter.
* Exact symbolic integration tests the cap moments and contrasts. The implementation checks two marked triples and 200 comparisons with exhaustive thinning on small synthetic orders. These tests check counting, with no claim of finite-density power.
* The scalar and full simplex calculations agree in five valleys. An independent mesh of test functions approaches the threshold from below. There are no certified rounding bounds.

## Next decisions

[D108](../../../DIRECTIONS.md#d108), on resolving the sign with realistic numbers of events, is done. [D107](../../../DIRECTIONS.md#d107) asks for the strength of the impulse, [D109](../../../DIRECTIONS.md#d109) restricts the smearing tests. Two follow-ups are done: [D135](../../../DIRECTIONS.md#d135) on the size of the extra reflection and [D136](../../../DIRECTIONS.md#d136) on unlabelled events. Nothing here establishes the emergence of the Einstein equations, a relationship between horizons and cosmic beginnings, or a mechanism for quantum evaporation.
