# D140. The energy carried by a detector control

28 December 2026. [D117](../d117/README.md) could collect a pair by giving each cell a free register. Can local matter supply that control?

**Partial answer.** Consider a pulse of fixed size and duration acting on a free scalar field. At each point take its control from a region of radius r, with a bounded strength and local matter operators of norm at most one. If two different inputs have to produce distinguishable coherent outputs to sufficiently high accuracy, the sum of the two runs' matter energies integrated over time must grow at least as the inverse square of r. That includes correlations with the field. This charges the energy being carried, without identifying it with work or radiation.

* [Plan and attacks](PLAN.md) and [initial literature search](PRIOR.md). The [numerical test](smear.py) optimises one local shift. Applying a single-region bound repeatedly loses a power in the final energy estimate.
* [Array estimate](ARRAY.md) and [application to a controlled displacement](GATE.md). The positive-generator comparison builds on Shaibat. Keeping cross terms with locality gives a stronger bound on an arbitrary weighted spatial array, even for different operators at every point.
* [Independent calculation](BLIND.md) and [referee checks](REFEREE.md). The single-time observable has a matching example. The additional representation variant of the independent argument is not relied on. [Final comparison](FINAL-SEARCH.md) records precedents and search gaps.

**What remains open.** The result assumes a weak field equation and a fixed positive-energy vacuum representation. It leaves finite-size devices and unbounded matter currents open. A matching example for an average does not deliver a coherent label to an output port. This is why the original hardware question stays parked. No observational prediction follows.
