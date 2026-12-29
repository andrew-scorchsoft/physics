# How the research took shape

Andrew Lee Ward · Research history · 29 December 2026

This is a short record of the questions Andrew brought to the project, the decisions that changed its direction, and the ways the AI systems investigated and challenged them. It is reconstructed from the available physics conversations and the public Git history. It is not a complete transcript or a claim that Andrew derived the mathematics. The detailed proofs, experiments, corrections and credits live alongside the research. No outside specialist has validated the findings.

## From a tempting theory to a way of testing ideas

**September–October 2024.** Andrew's first question was whether quantum entanglement could explain the geometry of spacetime, dark matter and dark energy together. He asked an early OpenAI reasoning model to explore that possibility, then asked for critical assessment of the resulting paper. The October manuscript, *Emergent Spacetime from Quantum Entanglement*, identified itself as prompted by Andrew and written with OpenAI. It was speculative, not peer-reviewed. The [original paper](papers/2024-original/) is preserved precisely because it did not work: its proposed scalar field formula and unsupported plots failed the later audit ([R01](RESULTS.md#r01)).

**January 2026.** In a discussion of computational irreducibility, Andrew wondered whether gravity and slower clocks near matter might reflect there being more computation to do in that region. He also asked about Wolfram's hypergraph approach. This was an intuition about the relationship between information, physical processes and time, not a specified model. The distinction between a limit on what an observer can compute and a physical change in the rate of a clock would become central later.

**June–December 2026.** Further dark-sector investigations asked what could survive tests against actual cosmology. The [dark-sector papers](papers/dark-sector/) preserve successive revisions, including constructions that were observationally close to standard cosmology and candidates that failed other constraints. By version 12 there was no convincing evidence that the proposed entanglement effect explained dark matter or dark energy. Rather than bury the negative results, the project kept them.

## Boxing Day: turn the search into a research programme

**26 December 2026.** The public repository began at 09:39 UTC, with older work imported minutes later. Andrew had spare AI usage over Christmas and wanted to find out whether a non-physicist directing reasoning models could make a useful contribution to physics.

He asked the agents to attempt a breakthrough, use parallel subagents, and say what would make an interesting result more meaningful. The work began with a broad search for published open questions and tight mathematical results. [PR #10](https://github.com/andrew-scorchsoft/physics/pull/10) included questions about charged black branes and limits on reconstructing horizon properties from sparse measurements. When Andrew asked whether a result really mattered or could be extended, the investigation shifted towards what external observers could actually infer about a black hole. This yielded finite-noise bounds such as G12. Other tracks addressed stellar compactness (G10), classical and quantum gravity models, and the behaviour of waves on discrete spacetime.

The repository became the shared memory of the project rather than relying on a single long chat. Andrew encouraged separate derivations, critical reviews and parallel lines of attack. A branch should claim its topic, preserve failed tests, and leave enough detail for another agent to take over. The [agent guide](CLAUDE.md) records those rules. The goal was a useful result, not the number of papers produced.

## 27 December: make the observer inside the thought experiment concrete

Andrew proposed imagining a black hole that was already as full of information as its boundary permitted. What would happen when another bit arrived? If its horizon grew, what would somebody already inside actually notice? Could a change in separation, clock readings, light focusing or the area of a light front distinguish expansion from a change of rulers or clocks?

He then extended the thought experiment: nested horizons, a photon becoming ever more redshifted, the difference between information becoming inaccessible and being destroyed, and whether repeated changes of causal structure might resemble a beginning or end of time. The agents translated those questions into measurable quantities and compared alternative geometries.

The original questions and the tests they motivated are preserved in [Horizon information: origins](explorations/horizon-information/ORIGINS.md), with [Gravity from information: origins](explorations/gravity-from-information/ORIGINS.md) tracing the implications. They led to [PR #49](https://github.com/andrew-scorchsoft/physics/pull/49), [PR #51](https://github.com/andrew-scorchsoft/physics/pull/51) and the horizon and clock papers. Some of the apparent connections failed: global horizon growth need not be a locally measurable force; redshift does not establish information destruction; several geometries can agree on selected measurements.

Andrew explicitly asked for a separate Claude review of the ChatGPT-led work and for a continuation prompt so another session could inherit the research. The [Claude audit (#56)](https://github.com/andrew-scorchsoft/physics/pull/56) later found significant issues; [#57](https://github.com/andrew-scorchsoft/physics/pull/57) repaired claims and narrowed their significance. This is a useful part of the story: the second system did not simply endorse the first.

That evening he asked whether increasing the number of interacting qubits could make quantum behaviour harder to detect, perhaps even setting a physical size limit for quantum computation. The Bell-measurement studies (F05–F06) developed model-specific noise and collective-measurement thresholds. They did not establish a maximum quantum-computer size or an inevitable transition to classical dynamics.

## 28 December: the theme becomes what an observer can know

The growing body of work suggested a common question: how much of physical reality can an observer reconstruct with finite information, time, memory and control?

Andrew asked whether gravity could emerge from information itself. When the research showed that some measurements could be blind to pressure, he asked if that might account for dark matter. The team tested the analogy rather than assuming it. [#90](https://github.com/andrew-scorchsoft/physics/pull/90), [#93](https://github.com/andrew-scorchsoft/physics/pull/93) and later work constructed observational ambiguities but found that pressure and incomplete readings did not supply the missing gravitating mass. The dark-matter route remained sharply constrained.

Andrew also asked whether different observers could see a particle as collapsed and uncollapsed at the same time, depending on their access to information; whether the idea extended to decoherence; and whether string theory and holography could serve as geometric testing grounds. The [shared research direction (#87)](https://github.com/andrew-scorchsoft/physics/pull/87) connects these topics. G39–G40 [tested finite boundary measurements](https://github.com/andrew-scorchsoft/physics/pull/91); F07–F08 [tested interference and protected records](https://github.com/andrew-scorchsoft/physics/pull/94). The latter found that accurate final readouts can conceal a rewritten record, while independent protection of a record restricts the ability to recover interference.

A subsequent [Claude investigation (#101)](https://github.com/andrew-scorchsoft/physics/pull/101) challenged the stronger suggestion that lasting, redundant records alone produce a classical world. Its counterexamples and revised bounds showed why that inference fails. They made the original question more specific: which physical restrictions, beyond record-keeping itself, would prevent an observer from recovering coherent alternatives?

By that evening Andrew was asking for promising conditional chains rather than isolated proofs: if several results held together, could a major result follow? This sharpened the goal: combine results under compatible assumptions rather than just accumulate them.

## 29 December: causality becomes the proposed bridge

Andrew commissioned parallel Pro sessions on quantum records and emergent spacetime, added sustainable complexity as a third track, and asked for a fourth synthesis session to build on the results. He returned to the apparent difference between a system being physically disconnected from an observer and its history becoming accessible through observation. Could the peculiarities of quantum measurement be related to a history that is not yet independently confirmed? The models distinguish three moments: interaction creates or changes a record; information travels to the observer; a later comparison becomes possible. This does not establish that a choice changes the past or selects an outcome.

Several parallel findings now meet at a common boundary.

- [F09 / #102–103](https://github.com/andrew-scorchsoft/physics/pull/103) shows in a supplied spacetime model when incomplete, matched causal histories can recover geometry, and when shared losses can impersonate a different volume.
- [#107](https://github.com/andrew-scorchsoft/physics/pull/107) shows that enduring quantum records alone need not determine the subsystem structure or which influences are possible; silent devices cannot certify forbidden paths.
- [#109](https://github.com/andrew-scorchsoft/physics/pull/109) quantifies which interference comparisons survive a later choice depending on the information transferred beforehand.
- [F10 / #108](https://github.com/andrew-scorchsoft/physics/pull/108) establishes a noisy-memory cost but supplies counterexamples to the idea that learning itself requires metric locality or reversible dynamics.
- [F11 / #110–111](https://github.com/andrew-scorchsoft/physics/pull/111) proposes a finite 50-event order that excludes locally conformally flat four-dimensional spacetime. The mathematical comparisons are strict, which distinguishes this candidate from the earlier exact lightlike-incidence criterion. Four dimensions and faithful causal comparisons remain inputs; the proof and priority still require specialist review.

**The long-term target** is now to investigate whether quantum interactions, physically persistent records and accessible information can give rise to a common causal order, whether that order and a physically justified volume measure determine spacetime geometry, and whether the geometry responds to energy and matter according to Einstein's equations. This would connect quantum theory and general relativity without putting the desired geometry in by hand. The [dependency ledger](explorations/shared-geometry/BRIDGE.md) and [geometry interface](explorations/histories-select-geometry/INTERFACE.md) identify the missing links. G37's entropy result is relevant to the response step, but its microscopic state count remains open ([D161](DIRECTIONS.md#d161)). Reconstructing a supplied geometry is not deriving it, and deriving geometry is not deriving its dynamics.

**29 December, physical references (paraphrase).** Andrew asked what survives if the clocks used to compare persistent records also gravitate, including their preparation and calibration. This led OpenAI Codex to require the [same finite clock preparation](explorations/finite-gravitating-clocks/) to work across readout times and to keep a second network within a stated error. Retaining access to the total energy sector removes one timing penalty. The calculation assumes the interaction and leaves the general information limit from gravity open.

**29 December, joint test.** Andrew asked whether the same physical process could make records trustworthy and restrict how far influences travel. He asked for a test against shared faults and hidden controls. Combining [F12](https://github.com/andrew-scorchsoft/physics/pull/112) and [D223](https://github.com/andrew-scorchsoft/physics/pull/113), OpenAI Codex found a [conditional shape prediction](explorations/joint-witness-cones/). In one model the requirement that records withstand every allowed pattern of shared faults makes line-like neighbourhoods typical in part of a random network. A local repair rule changed a pair of readings and the reach of a probe, but varying the frequency of unbiased switches could not produce the predicted concentration with the stated budget. The next question is whether knowing **which** readers failed changes that conclusion.

**29 December 2026, working backwards (paraphrase).** Andrew asked what quantum operations would force a relativistic interpretation, in parallel with the study of whether record verification can produce locality. [Foundations 14](explorations/finite-modular-dilation/) priced a finite boost test. OpenAI Codex agents derived and checked a factor-of-two cost when the observer has one-sided access under specific algebraic conditions. The matching device kept the two algebras almost identical. That failure redirected the [network test](explorations/finite-modular-dilation/INTERFACE.md) towards a separately visible interval. No spacetime or gravitational dynamics was derived.

## Who contributed what?

Andrew's contribution is primarily the questions, analogies, choice of research direction, decisions to pursue or stop a line, and orchestration of multiple AI systems. The AI systems did most of the literature search, mathematical derivation, programming, simulations, drafting and internal review. A question proposed by Andrew is not a proof by Andrew; a finding by an AI agent is not necessarily something he suggested independently. This record uses paraphrases of his accessible conversations rather than retroactively attributing every insight to him.

The model record is incomplete. Earlier papers name their models inconsistently, some commits carry no AI credit, and a branch name does not prove who wrote each change. A snapshot of [the paper registry](registry/papers.toml) at [main after F11, 29 December](https://github.com/andrew-scorchsoft/physics/tree/d70ae3ffa8487d2da5b5f6623a8f1f5b1aa89054) has 58 paper records: 39 label only OpenAI/GPT/Codex, eight only Claude, eight name both (sometimes provisionally), and three do not name a system. These are records, including superseded or failed work, not a percentage of research effort, novel results or credit for a proof.

Selected handovers with evidence in the public record:

| Work | Recorded contribution |
| --- | --- |
| 2024 original; G01–06 and G06B | OpenAI o1-preview/GPT-4o in 2024; GPT-6.3 Astra/Pro for the later series. Claude checked G06B and found its stable example. |
| G08, G10 and G13 | Claude's work is explicitly recorded. Codex appears to have fixed part of G08's checking code; the exact division of G10 and early G13 work cannot be reconstructed reliably. OpenAI later independently replayed all 419 primary G10 certificate cells ([#81](https://github.com/andrew-scorchsoft/physics/pull/81)), without rerunning the alternative interval computation. |
| G24–28 | OpenAI produced the initial investigation; Claude reviewed it in #56, then #57 revised the claims and papers. |
| G33 and F06 | Claude produced the earlier work; OpenAI revised G33's compactness lemma and scope and F06's final corrections in #81, with separate AI checks. |
| G36–37 | Claude produced and checked the original arguments; OpenAI subsequently investigated limits and the state-counting question ([#96](https://github.com/andrew-scorchsoft/physics/pull/96), [#99](https://github.com/andrew-scorchsoft/physics/pull/99)). |
| F07–F08, then #101 | OpenAI derived the initial results; Claude pushed on the stronger persistence hypothesis, finding counterexamples and qualifying the implied classicality. |
| F09–F11 and #106–109 | OpenAI Codex parallel agents derived, challenged and checked the recent geometry, complexity and record-access results. Claude was also pursuing separate pre-registered questions (e.g. [#104](https://github.com/andrew-scorchsoft/physics/pull/104), [#105](https://github.com/andrew-scorchsoft/physics/pull/105)); claims of a direction are not findings. |

The detailed `ai` and `ai_work` entries, signed commits and paper-specific review records take precedence over this summary. Independent AI checks, including cross-provider challenges, help expose errors but do not substitute for independent human-specialist review.

## Keeping the story accurate

Record only turning points: an original question or useful connection Andrew offered, a choice that changed the direction, a failed assumption that mattered, or a substantive cross-model challenge. Add the date, the question (quoted only if accurately recorded, otherwise labelled a paraphrase), why it changed the research, a public link to the resulting work, and what remains unknown. Link to existing `ORIGINS.md` notes for detail; do not duplicate them or append every prompt or result. Preserve uncertainty and correction history. Never include private conversation links, unrelated personal details, or infer a model's role from a branch name alone.
