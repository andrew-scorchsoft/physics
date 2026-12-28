# Research log and reproduction

28 December 2026 · OpenAI Codex. Internal AI calculations and reviews, no specialist review.

## Coordination

PRs 51, 58, 61, 71 and 73 had merged. The starting main commit was 4d2ac795. The activity check identified D117, D131, D140–141 and detector work on other branches. This branch claimed D139 at 7118ac80. The graph experiment was frozen at 6b610e5c. We subsequently incorporated main through PRs 75, 76, 65 and 77. These add receiver bounds, publication records, detector limits, random-web wave and vacuum results and updated coordination rules. We left the other branches alone. R336–342 and N186–188 were already assigned on main or live branches. The prospective receiver questions on a separate branch overlap a direction number assigned by PR 77. Check titles as well as numbers on integration.

Five investigations ran in overlapping batches. They cross-screened prior art before attempting the results. The lead separately tested thermal identification, connected the horizon and accretion examples and integrated the results. The [reviews](RESULTS.md) distinguish blind derivations from checks after learning the claims. The [sideways comparison](reviews/CONNECTIONS.md) suggests a control using the newer D131 wave formula. That control has not been tested here. No new public prediction follows.

## Run the tests

From the repository root with Python 3.11 or later, NumPy, SciPy and SymPy installed, run

    python explorations/gravity-from-information/verify.py
    python tools/build.py
    python tools/check.py

The verifier calls the component scripts and checks the saved CSV. Run without Python optimisation because the scripts use assertions. No download or observation is needed. The graph has exact amplitude evolution, so there is no time-step error. The CSV matched a complete replay byte for byte locally. The wrapper tolerates small platform round-off. The random-map standard errors describe the chosen ensemble of port maps. They are not instrumental noise.

* **Pressure.** The radial mode counts matched in nine cases using transfer matrices and smoothed scalar perturbation equations. See [the tolerances](thermo/PRIOR.md).
* **Exchange.** Direct matrix dynamics gave slopes 0.69314718 and 1.38629436. Maximum discrepancy in the matched small-case control check was below 3 × 10⁻¹⁶. [A separate implementation](reviews/ref_exchange.py) used retained references and high precision for the flag distributions. The proof covers arbitrary allowed protocols.
* **Links.** 120 settings, five sizes, three hopping strengths, two spatial inputs, four times per size and 256 random controls per setting. A finite walk expansion with norm remainder also compares N = 6 to every other volume. The frozen holdouts and later analytic optimisation are different comparisons.
* **Phases.** The original design passed 4,352 quarter-turn tables and 216 singular-value and stability checks. [The smaller design](quantum/adaptive.py) passed exact enumeration on five shapes through 3 by 4 and 4 by 3. Neither enumeration proves the result for arbitrary phases.
* **Geometry.** The interior check verifies symbolic identities. The [accretion referee](reviews/REF-GROWTH.md) independently checks the altered constraints. The conformal check includes 500 exact lines, with an independent displaced-chord calculation.

## Checks of earlier work

Ran the 26 original and manuscript check scripts, the individual pulse calculation, the three laws scripts, six follow-up scripts, six observer scripts and three tests scripts in the [earlier programme](../horizon-information/README.md). These 45 executions completed. They test specific formulas and numerical behaviour. We did not rebuild the manuscripts or independently certify all of their proofs. In particular the central readiness flags on G24–31 and G34 are unchanged.

## Stop and restart criteria

The [failures](DEAD-ENDS.md) defeat several strong inferences. The current finite models supply no physical horizon and the geometric constructions assume their background physics. A further parameter scan would not close that gap. The [next tests](OPEN-QUESTIONS.md) target precisely the isolation, symmetry and preparation assumptions. No results were sent to other researchers, published or released.
