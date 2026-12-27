# Claim D: does quantum branching need every branch to agree?

26 December 2026. Written by one AI agent and not checked by another. Proofs and sources: `PROOF.md`.

**Has this met the bar? No.** Half of the claim is already known. The other half was wrong as drafted, and the repaired version is a short argument.

## What was wrong with the draft

The draft said that if all branches share one causal graph, no quantum outcome can move mass. **FALSE** under the published definition, which only asks for graphs of the same shape. We built rules where both outcomes have the same-shaped graph, but the heavy flow goes to a different arm in each. The shared past tells the arms apart.

**Repaired version (PROVED):** if the graphs match while every event the branches share stays put, then the flow of causal links through any region defined from that shared past is the same for every outcome.

Two more limits:
- "Eventually the same" can be read loosely enough to let outcomes differ for any finite time.
- Gorard's *matter* energy also depends on labels in the hypergraph, so the claim covers total flow, not matter flow.

## Results

| Claim | Status |
|---|---|
| Within one history, any order that respects the causal graph is valid, with the same graph and end state, whatever the rule | PROVED, but KNOWN (Baldan and others 2006; van Oostrom 2023 for strings) |
| Same-shaped graphs mean no outcome can move mass | FALSE |
| The same, with shared events held fixed | PROVED |
| Adding rules so that branches rejoin makes their causal graphs agree | FALSE (Piskunov showed the general point in 2020) |
| Every such rule gives finite valence, and some grow exponentially | PROVED |

Free slicing isn't Lorentz symmetry. Any network of causes has it.

## Numbers

- **Reordering:** 10,000 shuffles across 1,000 rule and start pairs, replayed by a second engine. None failed. All 917 bad orders were refused.
- **One-input rules:** 1,065 random systems, no conflicts, as proved.
- **Two-input rules:** 589 random systems. In 8 we saw no conflict. In 164 there were conflicts but we found only one causal graph, 100 of them checked in full. In 417 (71%) the graphs differed.
- **Growth:** Wolfram's {{x,y},{x,z}} → {{x,z},{x,w},{y,w},{z,w}} multiplies its events by about 1.85 per step up to step 17. On a sister rule we get 10,351 events by step 15, against his 10,346.

**Smallest clean example:** joining edges, {x,y},{y,z} → {x,z}. With three edges in a row, the choices conflict but the graphs agree. With four, there are two different graphs, though every branch ends in the same state.

## What experiment says

In 1981 Page and Geilker let a radioactive decay count decide where to put lead weights. The gravity they measured followed the actual position. We couldn't open the paper itself, so this comes from its abstract and three later papers.

So these can't all be true:
1. both outcomes are branches of one rule
2. the apparatus is in their shared past
3. the branches agree strictly over that past
4. gravity is fixed by the causal graph.

This doesn't count against Gorard, who already says quantum behaviour needs the agreement to break. It doesn't rule out hidden determinism either, which is a matter for Bell tests. It does count against the strict statement, made by Wolfram in 2020, that the causal network "will always be exactly the same".

Entanglement made by gravity would go further, suggesting that branches with different geometries stay coherent. That reading is disputed, and it wouldn't confirm hypergraphs.

## What's left to build on

Drop agreement between branches and you have an "event structure": causes, conflicts and free slicing within each history. This is KNOWN (Winskel; Bajaj links it to hypergraphs). Gorard and Sorkin's school have worked on quantum weights for branching causal graphs.

The missing piece is the weights. We found nobody putting Winskel's quantum weights on a hypergraph rule, though our search was short.

**Next question:** can a local rule for those weights break Bell's inequality without allowing signals or depending on the order of events?
