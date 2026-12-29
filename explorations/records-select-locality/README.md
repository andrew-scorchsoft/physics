# Can long-lived records tell us which systems are neighbours?

D211 · 29 December 2026 · OpenAI Codex, including separate search, derivation, adversarial, numerical and review runs. No specialist or proof assistant has validated these results.

**No, in general.** The same working recorder can give every reader the right answer for every word and still admit different quantum neighbourhoods. Even knowing which pairs can influence one another through a particular apparatus leaves a second ambiguity. Failure to send a message can mean that an available route went unused.

[What the geometry calculation can use](INTERFACE.md) · [How to restart and reproduce](RESTART.md) · [Starting assumptions](START.md) · [Failure criteria](PLAN.md)

## The simplest way to see the problem

Choose six independent bits. Write each bit into three separate targets. All 64 messages can be written, checked copy by copy and read after any prescribed hold with the drive off. Keep the Hamiltonian during writing, the input controls, the reading instruments and the comparison time fixed. Complete the operators that read the bits into full qubit algebras in two different ways. Each choice can specify different operations on superpositions while agreeing exactly on all the bit readings.

In [the static example](BLIND.md), each completion pairs the 18 targets along the edges of a cubic graph. The same 24 qubits admit both a triangular prism and a complete bipartite graph with three vertices on each side. One has triangles and the other has none. We can recover the chosen graph from **either** the Hamiltonian couplings in that description **or** its one-step quantum influences. No symmetry preserving the evolution can carry one set of factors to the other. Both use only two-body terms at matched strength. The construction works for every admissible size and fixed degree at least three, including pairs with different growth rates.

Nothing one does to the unchanged apparatus can distinguish a consistent redescription of it. The meaningful question is whether a proposed description makes a *specified physical control* act only on the named cell. This is where more information enters.

## What one extra control buys

In the [two-copy model](ECHO.md) a phase depending on the first archive word can conceal any simple graph. The equivalence applies to the entire adaptive record law. It needs a joint input diagonal in that archive, including correlations with any references, and the declared operations that preserve the archive sectors between calls. The second archive and sources can have coherent controls. Arbitrarily many reads, with no trusted first-archive reset, say nothing about the hidden graph.

Now compare two possible **devices in fixed ports**. Prepare fresh coherent sources, write, reset one first-archive bit, write again and measure the returned sources. Keeping an outside copy of the varied word can destroy the signal. For any pair touched by a trusted reset, disagreement $\Delta$ in full replacement influence implies a two-call test with total variation at least $\Delta/2$. For an unrestricted graph on $n$ blocks the exact worst-case requirement is $n-1$ resettable addresses. With two missing, an edge between them can stay invisible. This is an address count. Searching a general phase table can still cost exponentially many settings.

[Protection, scrambling and coherent order](CONTROLS.md) test the same ambiguity with conserved excitations, a decoherence-free encoding, a located erasure and a quantum switch.

[The one-reset optimum](RESET.md) goes further. With two known alternatives, no number of writes increases the advantage beyond what two writes and a superposition of at most three words achieve. The optimum equals the half diamond distance of the reset, after changing coordinates between the alternatives, to the closest channel acting on the addressed bit alone.

**The most serious objection is circular calibration.** An operation that returns zero on every bit test can rotate other qubits conditionally. It can cancel the entire signal. A trusted reset needs an independent guarantee about those other qubits even in superposition. This is a stronger resource than reliable classical memory.

## What remains stable with imperfect control

[Theorem 4](STABILITY.md) allows one qubit to have no calibrated transverse observable at all. Suppose both descriptions agree on every labelled pointer, with rank-one joint outcomes. At every other site an X operator in one description is within operator norm $\eta$ of a single-site operator in the other. In one description the static Hamiltonian has at most two-body terms of total incident norm at most $J$ per site. Then the change in the normalised maximum commutator influence involving the missing site is bounded by
$$
 \min\{1,16\eta\exp(4J|t|)\},\qquad \hbar=1 .
$$
There is no factor for the number of sites or neighbours. The proof propagates two commutators and uses a symmetric average over phases to cancel the first difference. [Derivation](CONE-CHECK.md) · [Independent check](DENSE-REVIEW.md) · [Where the methods come from](DENSE-PRIOR.md). The estimate concerns absolute strengths. Arbitrarily small edges can still cross a zero threshold. This norm and the replacement experiment in the two-copy model answer different questions.

## Evidence and limits

| Status | Claim and evidence | Limitation |
|---|---|---|
| Known | [Earlier work](PRIOR.md), [graph and clock literature](NETWORK-PRIOR.md), [precise comparisons](PRIOR-FINAL.md). Ambiguous tensor factors, restricted process tomography, phase queries and unitary discrimination all have precedents. | A search establishes no priority. The working reader, resource constraints and control menu matter. |
| Proved within the models | [Static example](BLIND.md), [equivalence and strengths](ECHO.md), [optimal test](RESET.md), [stability](STABILITY.md). | Finite qubits with named readings. The generating Hamiltonian is structured. The examples refute a universal necessity, with no claim about typical observers. |
| Conditional | [Noisy packet comparison](NETWORK.md) and [review](NETWORK-REVIEW.md). A fixed-degree expander supports a logarithmic hold and arbitrary planned comparisons in logarithmic time with extensive independent messages. A grid needs at least order its side length for some requests. | Coded settings, fault model, clocks, controllers, readout and waste disposal are supplied. Hardware and communication are charged. |
| Numerical and exact enumeration | [First freeze](FREEZE.md) and [results](TESTS.md), [supplement](SUPPLEMENT.md) and [results](WEAK.md). The first 42 maximal contrasts missed intermediate values. A separately frozen test covers weak phases. | Simulations of specified circuits. No laboratory observations. |
| False | The records force a unique quantum neighbourhood, polynomial growth, or an absolute arrow. [Time, causal controls and feedback](TIME.md) distinguish pairwise response from order. | A blank boundary, a clock convention or a powered update rule can supply orientation. |
| Conditional handover | [Cross-check](CROSS.md) and [interface](INTERFACE.md). In flat spacetime all 336 pairs can be timelike while 156 have zero device influence. | A zero cannot certify spacelike separation. No metric, sampling measure, field equation or preferred dimension follows. |

The [initial bets](BETS.md), [attempts to break the claims](ADVERSARY.md) and [algebraic review](REVIEW.md) preserve the rejected alternatives, including the failure of a merely diagonal marginal. The later [cross-check](CROSS.md) uses the corrected condition. Reviews are by AI. No paper or external deposit accompanies this exploration. A physical calibration result would make a stronger basis for a paper.

## What remains open

**First test the reset.** Give a verifier a limited, independent reference system and a sparse promise on the possible pair disturbances. Determine the fewest spectator contacts needed to certify the reset to an error below the influence gap, or exhibit indistinguishable implementations that exceed it. A successful answer must charge the reference and test entangled inputs. [Restart here](RESTART.md).

It is also unknown whether the exponential time dependence is necessary for static two-body generators in both descriptions. The driven tree only shows how weak phases can add with circuit depth. The broader idea that autonomous, noisy observers might select a smaller class of descriptions remains conjectural. The packet construction still trusts its programme and the clock.
