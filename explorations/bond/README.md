# Does gravity count the bond?

D274 · 30 December 2026 · [Decision tests and reproduction](TESTS.md) · [The main proof](SWEEP.md) · [Where related work stops](FINAL-SEARCH.md)

**We ruled out one way a material could imitate gravity.** Suppose you can tune the energy of one molecular configuration. Could the changing mixture of that configuration and two free particles automatically keep the response proportional to the total energy, even if the disturbance always acts through the same fixed operator? Under the [assumptions below](SWEEP.md), no. This fails even for a single continuously followed bound state. We did not derive universal gravity or reach the project's breakthrough bar.

Andrew Ward started with a plucked string and asked what happens to the field when the energy changes *between* particles. He then asked whether sheer size could hide a mistake and whether measurements of other interactions could supply the missing rule (paraphrase). OpenAI Codex agents performed the searches, derivations, numerical tests, challenges and synthesis. This builds on the Claude-led [static charge](../same-mass-clocks/CHARGE.md) and [constraint](../one-stuff/) work and the OpenAI-led [clock test in #133](../relational-response/). No independent human specialist has checked this work. All data generated here are synthetic. Published measurements serve as controls.

## A way to reject a proposed source using ordinary spectroscopy

Think of lowering the energy of a molecular configuration. Eventually the bound state is almost entirely that configuration. Lower its energy further and the state barely changes. A bounded detector that reads only the state struggles to follow the changing energy. The surprising part is that **even an open interval nowhere near this limit suffices** for an exact exclusion. Analytic continuation makes the imagined deep limit a check of the rule at ordinary settings.

Here is the finite version. In a [different binding interaction](FREEZE-SWEEP.md) the binding energies are 1.05538 and 2.04208. Measuring their slopes against the same detuning tells us the two states overlap by 0.99902. A fixed source with operator norm at most 3 after the separated response is subtracted can change its reading by at most 0.266. It needs to change by 0.987. **At least one reading must miss by more than 0.36** in the same energy units, even though either one could be fitted perfectly on its own. The norm limit is independent information. Without it, a finite set of readings can be misleading.

* **R694, conditional theorem.** Subtract the separated threshold and its response. Assume a bounded rest Hamiltonian, a nonnegative block outside the controls, fixed calibration and one simple bound pole. One freely adjustable rank-one local energy already excludes a fixed bounded source over an open interval. For an open set of all Hermitian interaction matrices V, any affine source must contain $\lambda V+[K,V]$ on the controlled block, where K is one fixed anti-Hermitian generator. Even affine changes elsewhere cannot remove that necessity. A common infinitesimal basis rotation is harmless. [Proof](SWEEP.md) · [Independent derivation](BLIND.md) · [Hostile review and extension](REFEREE.md) · [Check of the extension](ATTACK.md).
* **R695, finite information.** The binding curve recovers the overlaps and hence a test of all bounded source candidates at once. There is a finite witness in any open interval at any finite norm cap for exact tracking. Its required precision can be poor. [Explicit bound](BLIND.md) · [What the measurement takes](MEASURE.md).
* **What is still free.** The remaining operator can be invisible to the tested states, yet change scattering, other sectors or motion. Physical controls can alter the source itself or change the Hilbert space left after eliminating the apparatus. Arbitrary nonlinear or unbounded couplings are outside this exclusion. An imposed energy or stress insertion passes the static test by design. The matrix, overlap and interpolation ingredients have [substantial precedents](FINAL-SEARCH.md). We found no earlier example of this complete inference in the work searched. We make no priority claim.

## One bond, two bodies, one distant probe

Use the same weak scalar displacement u throughout, calibrated with an independent reference so $\lambda=1$. Write $Q=-\partial_u E$ and let $B=E_A+E_B-E_C$ be positive. Both isolated charges equal their energies. In this convention $d=Q_C-E_C=-\Delta_B$. An extra positive d means the bound pair still sources too much field after releasing energy. The following are the [infinite internal lattice](PAIR.md) limits, rounded. The [frozen finite boxes](TESTS.md) have slightly different values.

| What binds the pair | B | Excess d | Signed binding error $\Delta_B/B$ | Acceleration relative to a constituent |
|---|---:|---:|---:|---:|
| Matched molecular setting | 0.13566 | 0 | 0 | 0.93973 |
| Additional contact attraction | 0.50938 | 0.47551 | −0.93352 | 0.87791 |
| Deep molecular level | 2.26475 | 2.20897 | −0.97537 | 0.97039 |

In the middle row the resting pair has lost 0.50938 units of energy. Its source strength falls by only 0.03386. The [same interaction](PAIR.md) produces the bound pole, including its virtual component, and fixes both the derivative and the force at leading order. The displacement dependence of the microscopic terms and a soft scalar spring are inputs. The field is attractive and reciprocal, yet its matrix of pair strengths points along the wrong charges.

Now store the released energy in a calibrated reservoir inside each cell. Top up all cells to energy 30. Put the second setting in a quarter, the third in half, and the matched one in the remainder. Compare with a cube of matched cells at identical energy and shape. Increasing the number from 1,728 to 13,824 leaves a **4.077876% excess** in the mixed source. At four observing positions the normalised field difference agrees with that fraction within one part in ten million relative. The field itself weakens with distance. The repeated error per unit energy persists. This is a [weak, unscreened toy model](BULK.md), with no prediction of a 4% anomaly in a real substance or planet.

## What changed under attack?

| Investigation | Deciding test and cost |
|---|---|
| A, B and D · [Binding and scale](FLOW.md) | A shift of the dissociation point gives an error of order $\sqrt B$. The percentage of binding diverges while the absolute error vanishes. Even where the shift cancels in the original family the fractional error approaches about 51%. A higher-derivative perturbation that looks negligible on a slow free particle can shift the threshold. The weak-exchange limit must come first. |
| C and E · [Dressing](DRESSING.md) | A fixed local source and a continuous gapped path really can evade the earlier positive-increment argument. A separate flag model approximately counts a finite bond when every interaction uses the same gate. The microscopic source grows with the penalty. An allowed ungated term breaks it. |
| F · [Energy in motion](MOTION.md) | Even at matched rest energy, lattice inertia spoils fall. The sign of the moving charge curvature can reverse near dissociation. A time-reversed steady current yields exactly the same scalar source. The measured angular response would require another physical mechanism. |
| G · [Independent rival](OUTSIDER.md) and [experiment](MEASURE.md) | Two stable shell laws can match the dimer and every fixed-sector trimer gap yet differ in the trimer field. A dissociation experiment crosses that boundary. The illustrative real-gravity line shift is roughly $10^{-11}$ Hz per metre for an assumed unit fractional anomaly on a 93 kHz line. |
| H · [Going further away and getting bigger](BULK.md) | An extensive bias, a regular surface and independent centred fluctuations have different powers. Composition, constraints, screening, assembly energy and growing self-binding can change the conclusion. |
| I · [Magnetism, weak decay and proton structure](CURRENTS.md) | Isospin and the conserved vector current predict weak magnetism from a carbon-12 photon line. A photon–W loop needs different interference data. Proton momentum and stress require other matrix elements. Adding a local displacement times pair occupancy changes the monopole while preserving all zero-displacement matter data at the order tested. |

The [starting comparisons](START.md), [threshold search](THRESHOLD-PRIOR.md), [gravity search](FIELDS-PRIOR.md), [critical checks](ATTACK.md) and [last review](LAST-REVIEW.md) record scope and failures. The closely related [Q0847](../open-problems/areas/quantum-gravity.md#q0847) comes from [Jenkins, §V](https://arxiv.org/pdf/0904.0453), on equivalence and emergent gravity. D274 is our material test. It does not settle the published question, explain a common spacetime, or derive how the field's own energy gravitates.

## The next calculation

**[D276](../../DIRECTIONS.md#d276). Include the device that changes the bond.** Replace the detuning knob by a finite-gap local degree of freedom. Calculate the bound-state slope and the static propagator of that same coupled system, including the empty material and work stored in the control. At fixed bounded microscopic source strength, does changing a second interaction still produce the required energy term without giving the mediator a mass or an instability? This would test the most consequential escape from the theorem. A positive static answer would still have to survive rotation.
