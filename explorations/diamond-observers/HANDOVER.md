# What the results spend and what to try next

28 December 2026. Start with [the comparison](README.md). Results R420–426. Directions D161 (direct route parked), D178 (model questions answered), D184–186 (open). No observational claims. The mathematical case for specialist attention is strongest for the spin contact.

## Dependency and assumption ledger

| Step | What we put in | Result or counterexample |
|---|---|---|
| State and evolution → records | Hilbert spaces, Born probabilities, two input laws, same apparatus, Hamiltonian, charge and clock | [CURRENT](CURRENT.md) bounds every permitted readout. Moving the comparison upstream changes the input. An off-diagonal pointer would itself have to be implemented. |
| Records → distinguishability | At least one legal readout, unconditional scoring, hard resource cap | [CHAIN](CHAIN.md) proves a bound even with arbitrary neutral processing. A terminal parity strategy exists. Exact equality after independently randomising phases differs from an exponentially small gap. |
| Indistinguishability → operational equivalence | Same settings, deadlines, error tolerance and repetitions | Exact zero for every allowed test identifies an equivalence class. Approximate closeness need not be transitive. [Two copies](COPIES.md) can regain a relational phase. A second copy is not a free ancilla. |
| Operational equivalence → classical predictions | One fixed rival, here a mixture of two branches | The mixture predicts the accessible binary outcomes within the gap. A small Bell subsystem in an arbitrarily large environment defeats a universal claim. No classical process for all interventions, irreversible loss or objective collapse follows. |
| Classical records → inferred geometry | Calibrated clocks, rays, state-to-metric dictionary and measurement errors | [D139](../gravity-from-information/DEPENDENCIES.md) gives indistinguishable transfers with different responses. Neither an admissible entropy formula nor an optimal detector chooses a metric. |
| Inferred geometry → field equation | Couplings, matter, response, an action or a sufficiently strong replacement | [RESPONSE](RESPONSE.md) gives a traceful test. A quadratic-curvature competitor can preserve an Einstein vacuum branch. The [mixture obstruction](../horizon-information/laws/mixtures.md) also rules out identifying a fixed mean area with one-copy relative entropy for arbitrary mixtures. |

Acquisition spends exchange time or phase interaction. Storage of the ladder reference and local occupancy are separate limits. Processing and neutral memory are deliberately relaxed in the upper bounds. A bounded, causal neutral readout is exhibited for the chain with extra latency. Energy spacing calibrates charge but the current norm is not a thermal cost. Accuracy is an acceptance gap, not a probability of collapse. A detector with a fixed deadline and a fixed number of preparations can therefore fail in this class even with a favourable reference. Neither the deadline nor a bound on the resources of every possible observer in a universe has been derived.

## Where we put the next effort

1. **Spin contact, D184.** Strongest mechanistic result and directly programmable. The leading coefficient survives arbitrary allowed exchanges and records. The [closest work](CHAIN-PRIOR.md) already contains the familiar speeds, mirrors and tilts. Optimise a finite schedule with the phase reference prepared separately. A fixed-gap schedule beating the tapered lower bound would refute the model calculation. A constant gain over the mirror only refutes finite optimality, as already demonstrated. Check the response at odd lengths with a compensated reference. Charge collection in a second timing experiment.
2. **Transfer, D185.** Strong mathematical control problem, weaker claim to a shared physical cause. At a fixed scaled deficit, compare a phase estimate plus a corrected pulse with a coherent sensor. Count the phase-dependent part of preparation and every feedback branch. A free estimate invalidates the test. Look for a protocol-independent envelope at an odd threshold. [Precedents](PRIOR.md) · [initial screen](PHASE-PRIOR.md) · [final search](PRIOR-FINAL.md).
3. **Gravity, D186.** Largest possible impact and largest missing physical input. Use the two-radius covariance with the same dressed clock, angular smearing and radial regulator on both cuts. A residual common divergence, a change under gauge transformations of the full apparatus, or a count that presupposes the dynamics it is meant to select would kill that approach. Only try a history saddle after including its null sheets and joint. [Search](COUNT-PRIOR.md). The [traceful response benchmark](RESPONSE.md) remains a design, not a tested prediction.

The first parallel round retained the contact and sensor because each has both a converse and a construction. The unexpected divergence redirected the diamond work to a second blind calculation and an annular observable. We dropped a dynamics-free four-volume count and a universal cost from state size. We also dropped a standalone claim for the optimal reference state, the two-copy escape, the polynomial extremum, or a power of the propagation tail. All have close precedents. Nothing here upgrades or downgrades G10 or G36. No finished paper is claimed. N221 is worth developing as a focused paper after checking the strongest overlap and the physical clock with a specialist.

## Coordination and reproduction

Started at b9f7d5c4 after #89 and #91, claimed both questions at a48567f9. Incorporated #93 and #92. The corrected [F05](../../papers/foundations/foundations-05), [F06](../../papers/foundations/foundations-06) and [budget assumptions](../observer-budgets/ASSUMPTIONS.md) limit what can be inferred from count noise and partitions. [G23](../../papers/gravity/gravity-23), [G33](../../papers/gravity/gravity-33), [G35](../../papers/gravity/gravity-35) and [G38](../../papers/gravity/gravity-38) impose their own noise, locality or energy assumptions. None supplies a current cap. We left D168, D169 and the quiet-web work alone.

The [G21 two-pose construction](../detector-threshold/TWO167.md) can recover a quadratic sample rate without a useful finite margin. The [D177 follow-up](https://github.com/andrew-scorchsoft/physics/pull/95) tests that margin. [F07 and F08 on the record branch](https://github.com/andrew-scorchsoft/physics/pull/94) concern multipath bias and preservation of records. Here no branch record must survive. The conditioning on a common drive or source is still essential. See the cross-domain comparison in [SENSOR-BLIND](SENSOR-BLIND.md) and the [observer goal](../joining-up/OBSERVER-GOAL.md).

Run from the repository root using Python with NumPy, SciPy, mpmath and SymPy.

```sh
python explorations/diamond-observers/check_chain.py
python explorations/diamond-observers/test_sensor.py
python explorations/diamond-observers/check_current.py
python explorations/diamond-observers/check-centre.py
python explorations/most-entangled/checks/referee-4-planewave.py
python explorations/most-entangled/checks/referee-4-desitter.py
python explorations/most-entangled/checks/referee-5-forms.py
python tools/build.py
python tools/check.py
```

The direct ladder density matrices include unmatched charge sectors. Reflected images and path diagonalisation agreed within $1.1\times10^{-15}$ for 80 sizes. Sparse propagation at half-lengths 64, 256 and 1,024 gave packet overlaps squared 0.943, 0.957 and 0.979. A grid linear programme agreed with the first six plateau constants within $5\times10^{-8}$. These are diagnostic checks. The earlier plane wave and de Sitter ratios returned one to displayed accuracy and the four symbolic form residuals vanished. See [finite improvements](FINITE-CHECK.md), [sensor and ladder review](REFEREE.md), [shape and domain check](EDGE-CHECK.md), [blind radius check](EDGE-BLIND.md) and [original blind challenge](BLIND.md). The sensor tester saw the frozen candidate bound but had no charge proof. The two gravity attempts were isolated until the blind calculation. AI replication cannot establish priority or replace external specialist review.

**Open for handover.** Keep the prespecified P20 and P22 results separate from retrospective checks. Next compare attainable exchange time with full time to one neutral pointer, with all links and switch rates declared before optimisation.
