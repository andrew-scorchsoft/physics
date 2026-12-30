# What puts two particles in the same universe?

30 December 2026 · [Research journey](../../RESEARCH-JOURNEY.md) · [D277](../../DIRECTIONS.md#d277)

Andrew Ward supplied the thought experiments and the change of starting point. OpenAI Codex wrote this account and proposed the tests below. The quotation is Andrew’s. The rest of the account of his thinking is a paraphrase. No experiment or derivation is reported here.

## Two particles and an empty page

Imagine that all you have to describe is two particles. You can put both in the same file and assign them positions ten units apart. What inside that world makes the ten mean anything? If you change it to twenty, what could either particle, or anything they influence, ever do differently?

Andrew used “knowledge” to describe the physical relationship he was looking for. A particle needn't store the address of every other particle. A change here might have consequences elsewhere through a succession of intermediaries. He connected this to the way a computer scientist might describe a system through its dependencies, and to Stephen Wolfram’s [distinction between relations and the causal history of updates](https://www.wolframphysics.org/technical-introduction/additional-material/appendix-graph-types/).

When the discussion put geometric separation on the list alongside correlations and influence, Andrew went further.

> I would go further to say that the geometric relationship is emergent.

That changes the job. Start without positions. Ask which observations could give a distance physical meaning, why different observers would agree on it, and what would force their distances to fit together as one space. Even counting the shortest chain of interactions as distance is a choice that needs a physical argument. Two short steps through a slow intermediary could take longer than a dozen fast ones.

This returns to the motivation of the [2024 manuscript](../../papers/2024-original/). Its proposed explanation [failed the audit](../../RESULTS.md#r01). The narrower question here is what relationships could establish even one measurable separation.

## What does losing a connection mean?

Andrew imagined two things that once interacted and can never exchange messages again. Did one leave the other's universe? What if an old message changed the course of everything that followed? Compare three questions about the same pair.

| Question | What to check | What that alone leaves undecided |
| --- | --- | --- |
| Did they share a past? | Look for an earlier common cause, a surviving record or its effects. | Whether either can send a fresh message today. |
| Are they correlated now? | Specify a joint measurement and who could bring the readings together. Test classical explanations before claiming entanglement. | Whether someone can choose a message here and change the outcome statistics there. |
| Could one influence the other? | Vary a preparation here and check what changes there, allowing indirect routes. Repeat in reverse. | Whether both directions work, how many intermediaries there are or whether a single distance explains the observations. |

If nothing accessible could distinguish two disconnected systems from two separate universes, that would limit what the observers can establish. It would leave the choice of description open.

Andrew asked whether correlations from the early universe could survive for its entire history. Leave the initial state open. A hot, dense early phase does not establish that every pair was once entangled. Compare losing the ability to check a correlation with actually losing the correlation. The distinction matters in two different settings.

- **Cosmic expansion.** Specify whose future signals can reach whom. [Davis and Lineweaver](https://arxiv.org/abs/astro-ph/0310808) distinguish the Hubble sphere from the cosmic event horizon. [Kukita and Nambu](https://arxiv.org/abs/1706.09175) find different survival of detector entanglement for different fields in de Sitter space. Their models give no general lifetime for a primordial pair.
- **A black hole.** An outside observer can still send a signal in after the return path has closed. Compare access to an initially entangled pair with the different problem of [two falling detectors extracting correlations from a field](https://arxiv.org/abs/2102.09573). Track what each observer can measure before discussing evaporation. A missing reply alone says nothing about destruction of the joint state.

## Which questions could we test?

These are parts of one proposal. The links distinguish earlier work, possible controls and the steps still missing.

| Starting point | Proposed test | What would count against the inference? |
| --- | --- | --- |
| A shared past | Give two models identical surviving records, then try an intervention that neither record describes. Compare [shared past](../shared-past/) and [D197](README.md). | Identical records admit different future influence. D197 already assumes a spacetime class and a sampling rule. |
| Relationships in a quiet field | Start without prepared particles. Compare what two detectors learn from passive correlations with what changes when one deliberately perturbs the field. | A classical correlated source or a different propagation law fits the same passive data. Include the [T18-04 control](../../registry/ideas/T18.toml). |
| An observer loses access | Compare hiding one detector, removing a channel in one direction, and physically disturbing the joint state. Specify what a later observer could compare. | An apparent disappearance follows solely from discarding a record. Cutting a wire by hand also supplies no explanation for a horizon. |
| A network without coordinates | Remove the drawing and permute every internal label. Let independently calibrated probes infer travel times and predict a withheld response. | The answer depends on a supplied lattice, a chosen graph distance, a common clock or an untested delay inside the detector. See [D228](../../DIRECTIONS.md#d228). |
| Matter changes the relationships | Once probes agree in the quiet system, add a stable excitation. Compare two clocks, a travelling signal and a moving packet using the same parameters. | A second clock disagrees as in [D273](../relational-response/MODEL.md), or changing a bond breaks the relation as tested in [D274](../bond/). |

An additional possibility raised in discussion is that particles themselves could be persistent patterns of relationships. Even a successful reconstruction on named sites would still owe an account of how those sites, the observers and their clocks arise.

Three useful comparisons start with different inputs. [Van Raamsdonk](https://arxiv.org/abs/1005.3035) relates connectedness to entanglement in holographic examples. [Cao, Carroll and Michalakis](https://arxiv.org/abs/1606.08444) begin with a decomposition into quantum subsystems and a restricted class of states. [Perche and Martín-Martínez](https://arxiv.org/abs/2111.12724) recover spacetime intervals from detector measurements in a field theory. In each comparison, list what the calculation already knows about subsystems, distances, time and propagation before using its conclusions.

## A first test that could fail

[D277](../../DIRECTIONS.md#d277) asks what someone could miss even after sending every possible single pulse between two accessible points. Imagine two sealed devices, each with sockets A and B. Every single pulse returns and passes through with exactly the same timing, shape and phase in both devices. Would they also agree when two excitations travel together and can interact?

A trivial rival could change the interaction strength, hide a disconnected component or wire in a special response to a second species. Earlier tests already warn about [one calibrated source](../histories-select-geometry/SELECTION.md), [shared gates](../joint-witness-cones/AUDIT.md) and [an untested species](../joint-network-limit/LEDGER.md). Try to remove all three escapes.

1. Use two connected, unweighted simple graphs of the same size and bounded degree. Supply the same hopping rate, port calibration, time unit and fixed positive on-site repulsion for identical bosons. Vary only the internal connections. Keep the graph hidden from the observer.
2. Require all four port amplitudes for a single excitation to agree at all times. For adjacency matrix M, compare the A and B rows and columns at their intersections in every power of M. Require the vectors generated by repeatedly applying M to the two port states to span the whole one-particle space. This excludes a mode invisible to both sockets.
3. Prepare two bosons at A. Compare the probability that both arrive at B at the same agreed time in each device. Check zero repulsion and a mere relabelling as controls. For a growing family, ask for a difference bounded away from zero within a time proportional to the number of sites in hopping units. Fix the time budget and decision rule before testing a held-out pair.

Check [inverse graph reconstruction](https://arxiv.org/abs/2101.10026), [interacting quantum walks](https://arxiv.org/abs/1002.3003) and [boundary tomography](https://arxiv.org/abs/2310.14191) first. Compare their access assumptions, including which connections are known and which sites can be addressed. The literature check for this note was preliminary.

This test supplies sites, interactions and a clock. Its empty state need not have any entanglement. A discrepancy would limit what a single kind of probe can establish about an interacting world. Agreement would still leave Andrew’s larger question open. **What physical rule makes different probes agree on a distance when no distance was given to them?**
