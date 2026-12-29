# How many independent witnesses can a network guarantee?

[Foundations 13 · seven-page paper](packing-witnesses.pdf) · [Source](manuscript.tex) · [What each step requires](LEDGER.md) · [Tests](TESTS.md) · [Restart](RESTART.md)

D229, with partial results for D227. Andrew Ward asked whether one physical law could generate both trustworthy histories and restricted causal reach. OpenAI Codex carried out the mathematics, searches, computations, internal challenges and writing on 29 December 2026. No specialist review, external deposit or experimental data.

**The main result is a conditional geometry.** In a specified noise model, requiring enough independent evidence to guarantee a given interference limit singles out a very unusual class of networks. Count those networks equally and a calculable fraction of their neighbourhoods look like line segments at a shorter scale. We can also make verification change the wiring in a reversible example. The update we tested cannot make the required networks typical at scale.

## A concrete example

Give each of N sites four neighbours. Suppose the physical sources of error start independently, each source can affect reports up to r hops away, and every site keeps a report. Keep the full answers, not just a count of right guesses. On each pair of marked paths let the overlap of a single site's two answer distributions be at most p, between zero and one. Give each reader a weight. For every source, all the weights of readers it could affect must add to at most one. Maximise the sum of all weights. Call the result K.

* **Records.** The largest possible overlap of the entire evidence is exactly $p^K$. For five paths the accessible output is within trace distance $2p^K$ of dephasing, including arbitrary references, capped at one. The actual device may leave much less coherence. A permanent extra path tag kills it entirely.
* **Rarity.** Take $r=\lceil(\ln N)^2\rceil$. Among uniform connected simple labelled four-regular graphs, the probability that $K\ge N/(5r)$ is $2^{-(1/3+o(1))N\log_2 N}$. In the unital formation model that costs about a third of $N\log_2 N$ clean bits to leading order, before the extra cost of distinct raw copies. This counts a *guarantee against every allowed fault arrangement*. Private faults can give excellent evidence on a fast graph too.
* **Shape.** Condition on that guarantee and use a shorter all-direction flood of radius $h=\lfloor\ln N\rfloor$. About one third of sites see roughly $10h/3$ sites. Their balls, with graph distances divided by h, approach the interval from −1 to 1 rooted at zero. Almost all remaining sites see more than $h^3$. This is a large-N statement in probability. It specifies neither a global line nor three spatial dimensions. [Theorem 4](manuscript.tex) does not require that the graph actually look like the construction used to count it.
* **Dynamics.** Pairing the checks changes the next record and two independent probe statistics on ten sites. The same change applied to all-site records leaves their overlap exactly unchanged. More seriously, simply changing how often an unbiased rewiring is tried cannot overcome the rarity above with a positive trigger using $O(N)$ fair bits per epoch. Which move gets tried matters.
* **Identifiability.** Two graphs can have different triangle counts and identical final seed responses even on every clamped input. One common gate can hide the difference from all allowed public carrier swaps. Test the affected physical bond with a trusted one-hop intervention before that gate. Without that access, the law of the effective channel can be all that an observer learns.

## Evidence and limitations

| Question | Derivation | Independent check |
|---|---|---|
| What can the reports hide? | [Source bound and five-path memory](BLIND.md), [alternative derivation](COST.md) | [Channel review](channel_review.md), [second implementation](retest.py) |
| What price does the geometry carry? | [Initial four-port argument](COST.md), [all degrees and radii](graph_extension.md) | [Counting review](graph_review.md), [weighted-tree review](extension_review.md) |
| What does a shorter flood see? | [Typical volume](tube.md) | [Independent argument and metric conclusion](tubeattack.md), [final paper referee](paper_review.md) |
| Can verification drive the change? | [Switch and scale limit](FEEDBACK.md), [first failure and local work](LOCAL.md) | [Feedback review](feedback_review.md), [blind enumeration](simulate.py) |
| What can the probes certify? | [Adversarial audit and costs](AUDIT.md) | [Counterexample review](feedback_review.md), [controls](TESTS.md) |
| What was already known? | [Records](priorA.md), [formation](priorB.md), [identification](priorD.md) | [Final operational comparison](final_search.md), [paper search](paper_prior.md) |

The paper contains the final notation and the general proof. Earlier scoped notes preserve the route to it. Known deterministic domination bounds, local line limits in other ensembles, Finner inequalities, simultaneous-event constructions, least disturbing measurements and jump-chain weighting all matter. We found no earlier example of the combined graph probability and conditional profile in the sources checked. Several recent texts could not be inspected completely. No priority guarantee or claim of a breakthrough in physics follows.

**Open.** [D232](../../DIRECTIONS.md#d232) asks whether local controllers can make productive use of the identities of failed readers. The general D227 parallel construction, the case of integral covering alone for the interval conclusion, and the physical justification of independent inputs remain open.
