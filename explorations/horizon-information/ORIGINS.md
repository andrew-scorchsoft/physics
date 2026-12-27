# What would a growing black hole look like from inside?

Andrew Ward · Research questions behind [PR 49](https://github.com/andrew-scorchsoft/physics/pull/49) and [PR 51](https://github.com/andrew-scorchsoft/physics/pull/51) · 27 December 2026

This is a reconstruction of Andrew's thought experiments in everyday language. It paraphrases the questions and separates them from the mathematical tests that followed. The questions motivated the work. They are not assumptions of the proofs.

## The starting puzzle

Imagine a black hole already holding as much information as its area permits. Drop in something tiny. Its boundary grows. What would the person already inside measure? Would their neighbours recede, would a clock slow, would a sideways ruler shrink, or could the boundary change without any detectable local disturbance?

The useful move was to give that person instruments. Two clocks can measure a separation, a beam can measure focusing, and a sphere of light can change area. Those readings need not change together. That observation turned a question about information capacity into a sequence of tests about which observations distinguish spacetimes.

## The thought experiments and where they led

| Andrew's question, paraphrased | What the work actually tests |
| --- | --- |
| If area counts information, does a nearly full surface resist an extra bit? Could tiny density fluctuations produce tension, and could a limit on computations explain gravity or clock rates? | [Area and entropy](README.md) and [failed interpretations](DEAD-ENDS.md) separate thermodynamic state counting from a material response. We have no microscopic update law. A changing global horizon alone cannot establish a local force. |
| At any density, could a sufficiently large sphere become a black hole? What if we use all the matter we can see? | [Density and expansion](README.md) distinguishes the Hubble radius from the observable universe. Compare the signs of both future light-front area changes. Equal compactness alone cannot distinguish expansion from collapse. |
| If matter falls in while I am inside, might the expanding boundary look like the expansion of my universe? Would there be a maximum expansion I could see? | [Two falling clocks](radial.md), [infall](infall.md) and [Gravity 24–25](manuscripts/README.md) compare radial separation, falling proper time and sphere area. The width limit for a particular experiment gives no universal maximum Hubble rate. [Expansion and binding](expansion.md) treats the separate question of galaxies, atoms and holes coming apart. |
| Could shrinking clocks or changing rulers exactly impersonate expansion? Which extra instrument would expose the difference? | [Equivalence](equivalence.md) separates a consistent change of units from different geometries agreeing on a limited measurement. Gravity 28 asks what changes if an instrument reads the physical wave amplitude instead of a radius-weighted one. |
| Would a black hole inside another leave a pattern on the larger surface? Does the second surface add another store of information? Could a local change spread across the surface? | [Nesting](nesting.md) studies marginal spheres on a slice, [angular response](angular.md) studies how neighbouring surfaces are selected, and [Gravity 26](manuscripts/records/matching-horizon-histories.pdf) compares records on actual event horizons. None reconstructs a holographic image of a nested interior. |
| Could losing sight of an ever-redder photon feel identical to Hawking evaporation? Could an entire inner eternity pass before the outer hole evaporates? | [Fading signals](redshift.md) distinguishes access to light, proper time and loss of a quantum distinction. An indefinitely long reception record can correspond to finite emission time. The calculations do not evolve an evaporating interior or establish global information loss. |
| Could successive horizons exchange the roles of space and time again? Could a past boundary look like the beginning of time? | [Repeated horizons](reversal.md) distinguishes a change in the causal character of the radius from a Lorentz boost, a singularity and an actual reversal along a ray. It derives a test for the defocusing that repeated reversals demand. |
| If a tiny perturbation is amplified at an extreme boundary, does sending the signal itself spoil the experiment? Can noise hide the difference? | [Incoming signals](incoming.md), [collisions](collision.md) and [timing](timing.md) led to Gravity 27. The early pulse can change the available delay. The separate Schwarzschild absorption question arose while bounding that change. [Noisy clocks](precision.md) and Gravity 28 study measurement limits. |

[PR 48](https://github.com/andrew-scorchsoft/physics/pull/48) supplied a candidate matter class. The [spherical calculation](scalar.md) explains why that particular route fails for the exact quadratic patch. The [original writing plan](PAPER-PLAN.md) records the decision to keep different matter models separate. The parent paper earns its place by testing several observables on **one pair** of geometries.

## Where to take it next

The [paper guide](manuscripts/README.md) links all five PDFs, sources, search notes and reproduction commands. The [log](LOG.md) records the checks. These are AI-assisted drafts without external specialist review. The following questions remain open within this project. Their wider literature status needs checking before a proof attempt.

| Direction | The decision it would change |
| --- | --- |
| [D81](../../DIRECTIONS.md#d81) · Fix a positive incident energy | Do the two asymptotic absorption constants still apply when the pulse cannot become arbitrarily weak? |
| [D82](../../DIRECTIONS.md#d82) · Prepare probes from one exterior | Can one source actually supply the two independently controlled signals assumed in the parent paper? |
| [D83](../../DIRECTIONS.md#d83) · Retime the collision | Does the change in gravity defeat amplification itself or only the original meeting time? |
| [D84](../../DIRECTIONS.md#d84) · Hold the matter law fixed | If we knew the laws governing the interior, could we infer trapping from observations that otherwise leave it ambiguous? This is the most direct test of the scope of Gravity 28. |
| [D85](../../DIRECTIONS.md#d85) · Sample only a few horizon areas | Could a finite record with error bars still force a large future influx? |
| [D86](../../DIRECTIONS.md#d86) · Limit how rapidly the influx can change | Would finite response time make a horizon history impossible to copy earlier than the geometrical bound suggests? |

Further questions already in the drafts include forming the clock geometry by regular collapse, its stability under nonspherical disturbances, approximate clock matching by analytic magnetic laws and uncertainty in the radial metric. Keep these separate from the six registered tests. A microscopic explanation for the area law would require a specified quantum model and an observable distinguishing it from the classical account.

## Starting a fresh session

The original five drafts are pinned at commit [723c221](https://github.com/andrew-scorchsoft/physics/tree/723c221d28789786eac4b7d5666b05c4915ff893/explorations/horizon-information/manuscripts). Begin with the current PR or its merged version. Check for later corrections. Read the repository instructions and run the active-branch check before choosing work. Look up each direction by title as well as number in case parallel branches have renumbered them.

For independent review, freeze the exact revision, give a blind solver only the measurement problem and hypotheses, and require objections to identify the affected equation and downstream claims. For follow-up work, preserve the review separately, resolve blocking objections first and start with D81 and D84 on independent tracks. D82 and D83 share a dependence on what signals can be prepared. D85 and D86 can proceed independently of the pulse and probe questions. No previous conversation is needed.
