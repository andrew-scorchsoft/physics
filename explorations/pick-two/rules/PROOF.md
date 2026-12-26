# Claim D: proofs, counterexamples and sources

26 December 2026. Written by one AI agent. No separate agent has checked any of it.

## 1. Setting

A **rule** replaces some hyperedges matching a left-hand side by those on its right-hand side. Names that appear only on the right are new nodes. As in Wolfram's and Gorard's models:

- **(a)** Each hyperedge is made once, and used at most once in a history. An edge that a rule "keeps" is counted as used up and made again.
- **(b)** Whether a rule can act depends only on the hyperedges it uses. There are no "only if such an edge is absent" conditions.
- **(c)** A new node is named by the event that made it.

An **event** is a rule plus the ordered list of hyperedges it uses. A **history** is a sequence of events, each allowed when its turn comes. Its **causal graph** has a link a → b when b uses a hyperedge made by a (Gorard 2020, Definition 11). Two events **conflict directly** if they use a common hyperedge. A history is **complete** if nothing that stays possible is put off for ever.

A **slice** is a set of events that contains the past of each of its members. The **flux** through it is the number of causal links leaving it.

## 2. One history can be sliced freely, whatever the rule

**Theorem 1 (PROVED here; KNOWN in substance).** Take a finite history with causal graph G. An ordering of its events is a valid history if and only if it respects G. All such orderings have the same causal graph and the same final hypergraph.

*Proof.* By (c), what an event makes depends only on the event, not on when it happens. So the maker and the user of each hyperedge are fixed by the set of events, and so is G.

Suppose the ordering respects G, and take the turn of event e. Each hyperedge t that e uses is either initial or made by an event d with d → e, so t has been made. In the original history only one event uses t, and that is e, so t is still there. The labels on t are the original ones, so the match still holds, and by (b) e can act. The final hypergraph is everything made or initial that no event uses, which doesn't depend on order.

Conversely, if a → b and b comes before a, then b needs a hyperedge that doesn't exist yet. ∎

**Infinite histories.** Every event has finitely many ancestors. The same proof covers any ordering in which each event has finitely many before it. An ordering such as "all of the left half for ever, then the right half" is a limit of valid histories, not one itself.

**It needs (a) and (b).**
- If kept edges are only read, not remade, a reader and a later remover have no link between them, yet can't be swapped. In our tests 531 of 5,050 reorderings then failed. Baldan and others handle this with an extra relation, "asymmetric conflict".
- With an "only if absent" condition, an event can spoil another without any link between them.

**Who has it already.**
- Baldan, Corradini, Heindel, König and Sobociński, *Processes for Adhesive Rewriting Systems* (2006), Theorem 19: in an occurrence grammar there's a derivation "applying all the rules in any order that respects asymmetric conflict". Their setting includes graph rewriting.
- van Oostrom, *On Causal Equivalence by Tracing in String Rewriting*, arXiv:2303.15783, sections 3 and 4: formalises "Wolfram's notion of causal graph" for strings, and shows the graphs (with their end strings attached) are "unique representatives of permutation equivalence classes".
- Rideout and Sorkin, gr-qc/9904062, build the same freedom into causal set growth as "discrete general covariance".
- Wolfram (*A Class of Models*, arXiv:2004.08210, section 6.6) still builds and slices a causal graph "even if we do not know that a rule is causal invariant".

**What it doesn't give.** Any finite network of causes can be sliced freely, including one with an obvious preferred frame. So this is freedom to choose a time order. It is not Lorentz symmetry.

It also can't choose between conflicting events. Causal invariance does something else: it makes that choice not matter.

## 3. All the histories together

**Proposition 2 (PROVED here; KNOWN).** Take all events reachable from a given start. Order them by causal links, and say two events conflict if some ancestors of theirs (or they themselves) conflict directly. This is Winskel's prime event structure. Its finite configurations are exactly the event sets of finite histories.

*Proof.* Ancestors are finite in number and conflict passes to descendants by definition. A history's event set contains the past of each member and has no conflict. Conversely, take a finite set with both properties and any ordering that respects the links. At each turn the needed hyperedges have been made, and nothing else in the set uses them, so the event can act. ∎

Bajaj (arXiv:2409.01006, sections 3 and 4.1) already sets hypergraph rewriting beside Winskel's event structures.

## 4. If all branches share a causal graph, what must agree?

**Proposition 3 (PROVED, one line).** If two causal graphs are isomorphic, any quantity defined from the abstract graph alone is the same for both.

This is weaker than it sounds. "How much flux ends up on the left" isn't such a quantity, because "left" has to be picked out by something.

**Counterexample 4 (Claim D as drafted is FALSE under the literal definition).** Gorard's Definition 12 asks only that the graphs "eventually become isomorphic as directed acyclic graphs". A rule can meet this while the choice moves the flux.

Use one-place hyperedges with fixed labels. Start from ROOT, D, E.
- ROOT makes two arms. The short arm takes 1 event to reach A, and the long arm takes 3 to reach B. These events happen in every history, so they're the shared past. It has no symmetry.
- A and B then each meet one of D and E. That's the only choice.
- A+D: two single-link steps, then n double-link steps. B+E: n single-link steps.
- A+E: two single-link steps, then n single-link steps. B+D: n double-link steps.

After ROOT, the two branches give these arms:

| | short arm | long arm |
|---|---|---|
| A+D, B+E | 1+2 events, then n doubled | 3 events, then n single |
| A+E, B+D | 1+2 events, then n single | 3 events, then n doubled |

The graphs are isomorphic: swap the arms. But relative to the shared past, the doubled flux follows the short arm in one branch and the long arm in the other. `examples.py` lists every history for n = 3 and confirms this.

It also happens in ordinary one-rule systems. For {z,z},{x,z} → {z,p},{q,x} from {0,0},{1,1},{1,1},{1,1},{1,0}, all 12 histories have the same graph and the same end state. Yet a shared event has a consequence in some histories and none in others.

**Definition.** A system is **strictly invariant over the shared past** if, for any two complete histories, there's an isomorphism of causal graphs that leaves every event they share where it is.

**Theorem 5 (PROVED: the repaired claim).** In such a system, any quantity defined from the causal graph together with marked shared events is the same in any two complete histories that contain those events. (Count parallel links if flux does.) This includes the flux through any slice defined from those marked events, such as "all events within n links of the apparatus".

*Proof.* Let φ be the isomorphism. It carries the marked events to themselves, so it carries a set defined from the graph and those events to the set with the same definition in the other history. It preserves the number of links leaving that set. ∎

**What "eventually" can mean.** The papers don't settle this. Gorard (arXiv:2004.14810, after Definition 9) says the graphs "are not guaranteed to be isomorphic after any finite number of update steps", and calls the property "a limiting statement".

| Reading | What follows |
|---|---|
| Complete graphs agree over the shared past | Theorem 5: no outcome moves flux |
| Complete graphs agree in the abstract only | Counterexample 4: flux can move |
| Unfinished histories can always be extended to agree over the shared past | Lemma 6: two outcomes are two stages of one spacetime |
| Graphs agree once finite early parts are dropped | Outcomes can differ for any finite time, so experiments only bound how long |

**Lemma 6 (PROVED).** Let H1 and H2 be finite histories with extensions K1 and K2, and let φ: K1 → K2 be an isomorphism fixing the events H1 and H2 share. Then H1 and φ⁻¹(H2) are both slices of K1.

*Proof.* H2 contains the past of each of its members in K2, and an isomorphism preserves this. ∎

So under that reading a difference in flux between outcomes is only a difference between two slices of one graph.

**Lemma 7 (PROVED; used for infinite runs).** Let the depth of an event be the length of the longest causal chain ending there. If no event of depth ≤ d is still possible, the part of the graph up to depth d never changes again. Isomorphisms preserve depth. So if two histories differ there, their complete graphs are not isomorphic. ∎

This settles "differ". Agreement up to depth d only means that we found no difference.

**Completion.** Gorard's way round the problem is to add rules x → y, y → x until all branches can rejoin (section 2.2). That gives confluence of states. It needn't give agreement of causal graphs:
- D → X, or D → Y1,Y2 with Y1 → Z1 and Y2 → Z2.
- Add X ↔ Z1,Z2. Every branch can now rejoin.
- The graphs still differ at depth 2: one event there in one branch, two in the other. By Lemma 7 that's permanent.

Piskunov (*Confluence and Causal Invariance*, Wolfram Physics Bulletins, 16 November 2020) had already shown that "neither of them implies the other". Under the last reading in the table the completed system does agree, since both graphs end in the same endless chain.

**Physics stored in labels.** D+L → L', D+R → R' has two outcomes and one causal graph (a single event). So outcomes can differ in the hypergraph while the causal graph agrees. This matters for two reasons.
- Gorard counts matter energy by the causal links "associated with the evolution of elementary particles (i.e. nonplanar tangles)" (2004.14810, just after eq. 102). Which links those are is read from the hypergraph. So Claim D holds for total flux, not automatically for matter flux.
- He also derives spacetime curvature from the causal graph. So under Theorem 5 the *geometry* is the same for every outcome, even if labels put the matter in different places. Gravity would then ignore where the matter went.

## 5. Examples

**Smallest clean example (PROVED by listing all histories).** Rule {x,y},{y,z} → {x,z}, joining two edges in a path into one.
- 3 edges: two histories that conflict over the middle edge. Both graphs are a chain of 2 events. **Conflict, but the graphs agree.**
- 4 edges a, b, c, d: five histories, all ending in the same single edge. One joins ab and cd, then the results: two separate events feeding a third. The other four are chains of 3. **The graphs differ, though the end state is the same.** The first history can be run in 2 orders and each of the others in 1, as Theorem 1 says.
- After the first two events, the first has flux 2 and the others have flux 1.
- n edges: histories are ways of bracketing n factors: 1, 2, 5, 14, 42, 132, 429 for n = 2 to 8. The different graphs number 1, 1, 2, 3, 6, 11, 23. These are the Catalan and Wedderburn–Etherington numbers, as they should be, which also checks the code.

The even smaller {x},{y} → {x} on 4 hyperedges behaves the same way. No smaller one-rule system with differing graphs turned up in our random search (`survey.py`, which stops after 8 minutes, so its totals depend on the machine).

**One-input rules never branch (PROVED).** With a single one-input rule, only one event can use a given hyperedge, so there are no conflicts.

## 6. Growth

**Proposition 8 (PROVED).** For any rule with at most L inputs and R outputs, an event has at most L links in and R out. So every such causal graph has finite valence.

*Proof.* Each input was made by at most one event, and each output is used by at most one. ∎

Faster than polynomial growth is common. {x} → {x},{x} gives a binary tree with 2^t − 1 events after t steps (PROVED). The rule {{x,y},{x,z}} → {{x,z},{x,w},{y,w},{z,w}} multiplied its events by about 1.85 per step up to step 17 (NUMERICAL).

This fits Claim B's "finite valence, not finite dimension" corner. It says nothing about Lorentz symmetry.

## 7. Experiment

We couldn't open Page and Geilker's paper: the publisher's page blocks automated access. We used its abstract (from INSPIRE) and three papers that describe it.

- **Abstract:** "An experiment gave results inconsistent with the simplest alternative to quantum gravity, the semiclassical Einstein equations. This evidence supports (but does not prove) the hypothesis that a consistent theory of gravity coupled to quantized matter should also have the gravitational field quantized."
- **Kent, arXiv:1304.4981, section III.A:** a decay count decided which of two configurations heavy lead balls (about 1.5 kg) were placed in by hand. A torsion balance showed the field of the configuration actually chosen.
- **Huggett, Linnemann and Schneider, arXiv:2205.09013, section 3.2:** the balance "always deflected, with equal frequency in each direction". The conclusion depends on how quantum mechanics is interpreted. A collapse theory escapes it.
- **Giulini, Großardt and Schwartz, arXiv:2207.05029, section 3.2:** semiclassical gravity "is incompatible with a no-collapse interpretation".

**What follows (PROVED as logic; its use rests on the assumptions).** Suppose:
1. both outcomes of the decay count are complete histories of one rule from one start
2. the apparatus is in their shared past
3. the system is strictly invariant over the shared past
4. the gravitational field at the balance is fixed by the causal graph relative to the apparatus.

By Theorem 5 the field is the same for both outcomes. The balance showed it isn't. So at least one of the four is wrong.

**What doesn't follow.**
- It doesn't refute Gorard. He writes that "relativistic evolution requires confluence, while quantum mechanical evolution requires non-confluence", and gives up assumption 3 in its strict form.
- It doesn't refute a model where only one outcome was ever possible and just looked random. That denies assumption 1. Aaronson (quant-ph/0206089, section 3.2) deals with that case through Bell's theorem, for rules acting on a definite graph.
- We only ever see one outcome per run. That the other was also a branch comes from quantum theory.
- It isn't special. Any device that moves a mass after a quantum event would do. Page and Geilker measured the gravity directly.

It does bite on the strict version. Wolfram wrote in April 2020 (*Finally We May Have a Path…*) that causal invariance implies the network of causal relationships, "which is all that's relevant when one's inside the system", "will always be exactly the same". Read strictly, that leaves nothing for a balance to show. His technical paper is looser: "strict causal invariance is not ultimately needed" (section 8.12).

**What gravity-made entanglement would add.** Page and Geilker is also explained by an ordinary random choice between two geometries. Entanglement made by gravity would suggest that branches with different geometries stay coherent, so a list of causal graphs with ordinary probabilities wouldn't be enough. It wouldn't confirm hypergraphs. The inference is also disputed:
- Trillo and Navascués (arXiv:2411.02287) find entanglement in a model with classical gravity.
- Aziz and Howl (*Nature* 646, 813, 2025; seen only through its critics) claim the same.
- Marletto, Oppenheim, Vedral and Wilson (arXiv:2511.07348) reject Aziz and Howl's claim.

## 8. What's left without invariance across branches

An event structure: links, conflicts and free slicing inside each history. It has no rule for how likely each branch is, and that's where all the quantum physics would have to go. A weight that depends only on the *set* of events respects free slicing automatically.

Who's already there:
- **Winskel**, *Probabilistic and Quantum Event Structures* (2014): puts operators on events, with independent events commuting, and gets weights on configurations. He compares it to consistent histories.
- **Joachim, de Visme and Haar**, arXiv:2508.14531: quantum Petri nets that unfold into quantum event structures.
- **Rideout and Sorkin**, gr-qc/9904062: random growth of causal sets, with order-independence and a "Bell causality" condition "similar to that from which one derives Bell's inequalities". So that classical version can't be expected to give quantum correlations.
- **Srivastava and Surya**, arXiv:2603.25503: the quantum version is still unfinished. Two natural forms of quantum Bell causality collapse to commuting operators.
- **Gorard**, arXiv:2011.12174, section 6: branches made of different causal graphs, weighted by a decoherence functional, and compared to quantum sequential growth.
- **Wolfram**, *Expression Evaluation and Fundamental Physics* (2023): "branchlike" events are ones that conflict.

We found nobody putting Winskel's quantum weights on the event structure of a hypergraph rule. We searched the web and arXiv on 26 December 2026 for event structures, occurrence nets, unfoldings and Petri nets together with Wolfram models. That search was short.
