# Specify what an observer can do

28 December 2026. Definitions and synthesis. The [restricted measurement](CLASSICAL-PRIOR.md) and [statistical](../horizon-information/records/PRIOR.md) foundations are established. The tests in this folder change feasible protocols while tracking the conclusions that survive.

## A finite experiment

A hypothesis $u$ supplies a preparation and responses to interventions, including temporal correlations. In a static experiment this may just be a density operator. For dynamics specify the conditional law under each permitted sequence of interventions, or quantum channels with retained environment. Give the observer an initial state and independent random seed, a directed acyclic graph of laboratory events with places and times, instruments at nodes, classical messages and quantum wires on edges, and a bit returned at a designated event. An instrument is a family of completely positive maps summing to a channel. The outcome selects a branch. Here the causal order is supplied.

Fix a budget vector $b$ and hardware. Charge every branch unless explicitly averaging. Separate the cost of designing an instrument from running one.

| Resource | Admission rule for the protocol |
| --- | --- |
| Resolution and precision | Specify spatial profiles, temporal bandwidth or integration windows, placement grid, directional and setting errors, outcome bins, saturation, noise and worst calibration drift. A continuum of translations is an idealisation. |
| Samples and disturbance | Limit fresh preparations, copies per trial, observations and duration. Reusing a field after measurement requires its update law. |
| Energy and references | Fix free Hamiltonians, admissible input, reference and battery states, energy budget and interaction set. For example require energy-conserving dilations including the battery and cap its initial available energy and replenishment. Distinguish a mean bound from an absolute cap. No universal conversion to gate count. |
| Locality and collective access | Limit simultaneous supports, gate arity, sites feeding a response, block overlaps, passes, feedback, ancillas and jointly accessible copies. Distinguish a coherent wire across a cut from a large gate within a block. |
| Storage | Cap distinguishable classical states by $2^c$ and coherent dimension by $2^q$ at specified cuts. Count persistent labels, control and external logs. Declare any free reread, external reference or preshared entanglement. |
| Computation | Fix gate library, fan-in, connectivity, operation count, circuit depth, address model, passes and output precision. Charge data-dependent control. Specify any free schedule, compiled look-up table or oracle. |
| Communication and causal reach | Specify edges, capacities, transmission times and shared resources. Outcomes outside the output event's past cannot influence its decision unless an earlier record already entered. Require independent setting generation and no cross-talk for Bell claims. |

Write $\Pi_b$ for the admitted complete protocols. A processor is included, so recording all output bins does not grant an arbitrary subset test for free. For specified simple hypotheses use

$$
 d_b(u,v)=\sup_{\pi\in\Pi_b}|p_u^\pi-p_v^\pi|,\qquad
 p_u^\pi=\Pr_u(\pi\text{ outputs }1).
$$

With costless output reversal and equal priors, optimal success is $(1+d_b)/2$ as a supremum. Exact equality defines an equivalence relation by the triangle inequality for each test. Nested increases in resources refine these classes. Approximate equality need not be transitive (a single Bernoulli reading with probabilities $0,0.4,0.8$ at tolerance $0.5$). Closeness does not guarantee equality of states, future dynamics, or robustness under composition. Repetitions must be charged afresh.

## What counts as classical?

Choose a single model class $\mathcal C$ with specified settings, independence relations, causal responses and permitted disturbances. For a Bell experiment use local strategies. For contextuality require the stipulated operational equivalences to be respected by underlying distributions and response functions. For histories require a joint process for the permitted interventions. These requirements differ. A classical program with global access to every setting and unlimited shared data could sample any finite table. That is a vacuous comparison.

Define the approximation error and the advantage of a single robust rejection test by

$$
 a_b(u)=\inf_{v\in\mathcal C}d_b(u,v),\quad
 r_b(u)=\sup_{\pi\in\Pi_b}\left(p_u^\pi-\sup_{v\in\mathcal C}p_v^\pi\right).
$$

Then $r_b\le a_b$ by testing any one comparator. A positive $r_b$ excludes a family, while small $a_b$ gives a common approximation to arbitrary slack. Zero infimum gives an actual representative if the family's image is closed in this distance. Do not exchange the optimisations without additional hypotheses. A single inconclusive experiment proves neither statement. For adversarial error, include allowed calibrations on both sides and require a uniform gap. For an observable target, bound its diameter on each feasible fibre of the transcript map as in [D156](STRIP.md).

**Nontrivial example.** In [the late-index experiment](STREAM.md), $a_b$ tends to zero for every analyst with $Tm=o(n)$, including quantum processors. The same white-noise local model works for all. A larger classical analyst gets $r_b\ge1-2\alpha$ with the very same acquisition rule when $T$ and storage suffice. This is an approximate classical description relative to a named observer and record. Decreasing memory alone need not make $d_b$ exactly zero. An analyst can bet on a particular index when able to retain and compare one selected bit.

**Exact example and failure.** For $n\ge2$ the equal superposition of all zeros and all ones and its incoherent mixture agree on every proper subset by tracing out a single orthogonal branch label. Restrict each fresh preparation to local product experiments on a proper subset. One fair branch variable and local responses reproduce the entire menu. With all sites accessible, the mean product of local X signs is one versus zero, giving a one-copy gap of $1/2$ on even parity. A single setting alone does not exclude every local model. A visible Bell pair tensored with any number of spectators refutes universal convergence to locality. See [historical comparisons](CLASSICAL-REVIEW.md) for further limits and counterexamples.

**What embedding adds.** The communication graph gives clocks, past cones and a geometry for a device with specified carriers. A missing reference frame can remove measurements. An abstract decoder with instant access to a spatial slice has a different budget. Embedding supplies no energy cutoff, preferred partition, distribution over observers or reason information must be irreversibly lost.

**Open.** Can the late-index effect persist when the analyst can choose a sensing schedule or move the relevant comparison upstream? Can we derive a budget and its scaling from a separately tested detector model?
