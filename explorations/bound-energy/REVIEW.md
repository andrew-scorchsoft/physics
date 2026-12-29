# Evidence and independent checks

29 December 2026. Andrew Ward supplied the scientific question and the instructions on closure, constrained clocks, a frozen forecast, external benchmarks and hostile review. OpenAI Codex agents supplied the modelling, derivations, numerical methods, text, comparisons and internal checks. There has been no independent human-specialist review.

## How the result changed

* Before derivation a separate search compared over twenty candidates and earlier failures. A second search covered material antennas and another covered [independent measurements](CONSTRAINTS.md). The prescribed-stress witness in G42 is not a material motion. A free surface actually violates its pointwise variation hypothesis. The acoustic derivation kept the moving edge and pressure. A separate differentiation of the moving volume checked the form factor at zero and at its removable pole.
* The initial target was the instantaneous energy of bound modes of the **bare field**. A second-wave reviewer derived a stronger persistent result by projecting the **coupled** stiffness and using its scalar resolvent. The first proof gave the one-species constant and an order bound even including continuum. A further derivation obtained the sharp multiple-species coefficient by taking limits of the rescaled coupling measures and excluding the intermediate band. The full proof is in the [paper](persistent.pdf). Two reviewers checked the elastic normalisation, form factors and costs. A fresh referee examined the moving threshold, concentration of weights at small masses, the Stieltjes argument, stability, uncapped witness and resonance. A final separate reader checked the edited manuscript and source. The log residual means the fractional rate after dividing out the Einstein lapse. In the uncapped example on page 6 the finite-parameter identity in (3) is divided by $t$ so the limiting weight is $w/t$, not $w$.
* An attempted blanket all-time suppression failed. Two reviewers separately obtained the resonant crossing in the sphere itself. The previous two-oscillator example would not have sufficed. An important omitted positive contact term from the conformal material Hessian is now explicit in [SOURCE](SOURCE.md). The model retains linear exchange and backreaction but makes no claim of microscopic validity at arbitrary coupling or frequency. A fresh check of the [window](WINDOW.md) reproduced the projector constant, numerical ceiling and aperture exponents. Only particular masses in the necessary interval resonate.
* A separate numerical tester used special functions for the decaying solution while another implementation shot numerically in scaled radius. The [record](TESTS.md) retains the chronology of both freezes, the failed threshold inference and the sine cancellation. A further agent checked the asymptotic coefficients by a finite radial box and contour integral against dense diagonalisation. The lensing and solar comparisons received a separate mass-accounting check. Allowing arbitrary ordinary outflow while bounding only the fraction converted invalidates a bound relative to the surviving baryons.
* The final literature screen included spectral weights and the singular Friedrichs–Lee model, local spectral limits, clock stability, preparation, mode splitting, stellar emission, indexed code, Zenodo and recent filters. See [the comparisons](SEARCH.md), [elastic predecessors](SOURCE.md) and [finite-size precedent](TESTS.md). A shared method, a negative search and internal checks do not establish priority.

## What passed and what did not

The finite-time theory, persistent high-band limit and energy ceiling use different observables. The new synthetic forecasts passed their numerical criteria. No forecast concerns a measured galaxy. No general vanishing of physical threshold flux was shown. The initial test was frozen locally, and the distinct second test was posted before its holdouts. The [P50](../common-modes/TESTS.md) specification and code remain unchanged.

The pre-existing checks used the following commands from the repository root, with no changes to earlier research.

~~~sh
python tools/checks/rn_ads5.py
(cd explorations/clock-mode-transfer && python test_spectra.py && python replicate.py)
(cd explorations/common-modes && python checks.py && python limit_check.py && python ceiling_check.py && python aperture.py && python beam.py --self-test && python beam.py --frozen)
~~~

The branch began at main after #121. No prerequisite required an unmerged head. D238/D240 and the D252 gravity calculation were left to separate branches. This project uses the GitHub connection for writes, with the remote tree checked against the local tree. Initial local-only work was preserved and then posted with authorisation. Rebuild indexes from the registry after any later merge.

**What remains open.** Test a finite release with an explicit actuator and a resolved interface, then use a radius and duration criterion in a perturbed well. Any proposed successful source needs to overcome the independent mass budget too.
