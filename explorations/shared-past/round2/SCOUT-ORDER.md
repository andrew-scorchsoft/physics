# Scout, line 5: does "many can check it" force a causal order?

29 December 2026 · Claude, scout for Andrew Ward · [Checks](scout_order.py), about five seconds. Not refereed. No specialist has checked it.

## Verdict: DEAD as a route to geometry

Redundant records do not make influence transitive, and for three or more parties they do not make it acyclic. The best-known classical process with no causal order still wins its game perfectly when every input and output is copied a thousand times. For two parties redundancy does bring back a definite order, but the reason is published and reversibility already does it alone.

One small statement survives. If an influence works *whatever everybody else does*, such influences cannot form a loop. That condition is about being impossible to switch off. It has nothing to do with how many people hold a record. It sits very close to a paper posted four days ago. It is worth a remark, not a round.

**This does not meet the bar.** Recommendation: park.

## 1. Kill test by hand

**Transitive: FALSE, already in round one.** A sets one bit at B, and B sends an unrelated bit to C. Copy both as often as you like. A→B and B→C are checkable by everyone and A→C does not exist. [ORDER.md](../ORDER.md) section 4 has this. Redundancy changes nothing.

**Acyclic through redundancy: FALSE for three or more parties. PROVED (elementary).** Outcomes in a causal inequality are classical, so a lab can copy its input, setting and outcome $R$ times before doing anything else. That is just another allowed local operation. The correlations do not change, so for a classical process no bound on the violation can improve with $R$. For a known process it is maximal. The three-party process with $i_A=c\bar b,\ i_B=a\bar c,\ i_C=b\bar a$ has probability one in a game where every definite order must sometimes lose. The script gives 1.0 at $R=0,1,10,1000$. Records of the wires *between* labs do not help either, because this process is diagonal in the copied basis.

**Nor does reversibility rescue it. KNOWN.** This process has a reversible extension (section 2).

**The switch. KNOWN.** Recording what each lab saw and did does not record *which lab went first*. With the past control coherent, both labs' systems can be dephased and the order stays indefinite. Copying the control in the order basis removes the interference. So a record of the order gives an order, which is circular.

## 2. What the literature already has

Papers opened. Theorem numbers are from the texts.

| Source | What it covers |
|---|---|
| Oreshkov, Costa, Brukner, [1105.4464](https://arxiv.org/abs/1105.4464), "Causal order in the classical limit" | Two parties, everything diagonal in a pointer basis: causal order always arises. They name decoherence as the likely mechanism |
| Baumann, Brukner, [1601.06620](https://arxiv.org/abs/1601.06620), abstract and main argument | Two parties: measuring only the *inputs* in a fixed basis is enough |
| Baumeler, Wolf, [1507.01714](https://arxiv.org/abs/1507.01714), Theorems 7 and 8 | Three parties: no predefined order wins the game with certainty, a logically consistent classical process does. 744 deterministic ones with bits, which our count matches |
| Araújo, Feix, Navascués, Brukner, [1611.08535](https://arxiv.org/abs/1611.08535), section 7; Araújo, Guérin, Baumeler, [1706.09854](https://arxiv.org/abs/1706.09854) | That classical process has a reversible (purified) version |
| Barrett, Lorenz, Oreshkov, [2002.12157](https://arxiv.org/abs/2002.12157), Theorem 3 | Every two-party process with a unitary extension is causally separable. They note this fails for three |
| Wechs, Dourdent, Abbott, Branciard, [2101.08796](https://arxiv.org/abs/2101.08796) | Circuits with quantum control of the order never violate causal inequalities, records or not |
| Benhaj, Sengupta, Branciard, [2605.22807](https://arxiv.org/abs/2605.22807) | How many systems can decohere before order becomes definite. All, or all but the future: separable, for two parties and for controlled circuits. All but one other system: can stay indefinite |
| van der Lugt, Barrett, Chiribella, [2208.00719](https://arxiv.org/abs/2208.00719) | The switch's indefinite order certified with a distant extra party |
| Tselentis, Baumeler, [2210.12796](https://arxiv.org/abs/2210.12796), Theorems 5 and 10 | Which cyclic graphs are allowed ("siblings on cycles"). If cycles have no chords, classical deterministic processes give only causal correlations |
| Dourdent and others, [2609.39735](https://arxiv.org/abs/2609.39735), Corollary 1 | A deterministic process is consistent exactly when no signalling loop closes at any fixed outputs of the rest. Cyclic causation survives because other parties switch the links |
| Wang, Chen, Wang, [2612.41904](https://arxiv.org/abs/2612.41904), Theorem 2, 25 December 2026 | On a cycle without chords, the links can never all be active together, classical or quantum. With chords they can |
| Vilasini, Renner, [2203.11245](https://arxiv.org/abs/2203.11245), Theorem 4, Corollary 1 | If inputs and outputs sit at definite places in a fixed spacetime and relativistic causality holds, the process has a fixed order. This is a real "extra condition", but it assumes the spacetime we wanted to derive |
| Riedel, Zurek, Zwolak, [1312.0331](https://arxiv.org/abs/1312.0331), abstract only | Redundant records pick out an objective past. We saw nothing on causal order between parties |

**Searches, 29 December 2026.** Web: quantum Darwinism or spectrum broadcast with causal order, process matrix, causal inequality; decoherence of the switch; records and causal partial order; process functions with unconditional signalling; Boolean networks with unique fixed points. arXiv abstracts: "causal order" with Darwinism, redundancy (no hits, though that wildcard may not have worked) and objectivity (33, titles read). Zenodo: four searches. The closest there is a [November 2026 essay](https://doi.org/10.5281/zenodo.24403546) contrasting causal transfer with redundancy (description read only). We found no earlier example of redundancy tested against causal inequalities, probably because the answer is this short.

## 3. What survives

### Claim A. Influences nobody can switch off have a direction

*Setting.* A deterministic, logically consistent classical process with any number of parties and any finite alphabets. Party $k$ receives $i_k=w_k(\text{others' outputs})$. Call $j\to k$ **switchable** if $o_j$ affects $i_k$ for some outputs of the others, and **always active** if it does so for all of them.

**PROVED here, unrefereed.** No cycle of influences has fewer than two links that are not always active. Hence:

1. always-active links have no cycles, so "joined by a path of always-active links" is a strict partial order;
2. no influence of any kind points backwards along that order;
3. along such a path the first party can signal to the last, if those between cooperate. So the order is transitive in use, though not regardless of what the middle parties do.

*Proof.* Take a shortest cycle $1\to2\to\dots\to k\to1$, over all processes, with every link always active except perhaps $k\to1$. Fix the outside parties at outputs where $k\to1$ can act. The reduced process is still consistent (Tselentis and Baumeler, Lemma 3). A link $l\to m$ inside it with $m<l$, other than $k\to1$, would close a shorter cycle of the same kind: fix the parties left out where that link acts. So there are none. Then $i_1=g(o_k)$ with $g(a)\ne g(b)$ for some $a,b$, and each other $i_m$ depends only on $o_1,\dots,o_{m-1}$. Pick $p,q$ with $w_2(p)\ne w_2(q)$. Let party 1 send $p$ on input $g(a)$ and $q$ otherwise. Suppose parties up to $m-1$ carry two histories that differ at $i_{m-1}$. Choose any output for party $m-1$ in the first. In the second choose one that makes $i_m$ differ from the first history, which is possible because the link is always active. So the two histories reach party $k$ with different inputs. Let it send $b$ in the first and $a$ in the second. If $o_1=p$ then $i_1=g(b)\ne g(a)$, so party 1 did not send $p$. If $o_1=q$ then $i_1=g(a)$, so it did not send $q$. No consistent assignment exists. Contradiction. Item 3 is the same construction without the last link: a backward link would close a forbidden cycle. ∎

*Checks. NUMERICAL.* All 744 three-party bit processes: 256 have cycles, none with fewer than two switchable links. All 983,040 four-party cycles with three always-active links and one that sometimes acts: none is consistent.

*How new?* Barely. It follows from Corollary 1 of 2609.39735 with the short argument above, and extends Theorem 2 of 2612.41904 to cycles with chords when the links are always active. A specialist may call it obvious. We found no statement of it.

*Why it does not give geometry.* In the process that breaks causal inequalities, all six links are switchable, so this order is empty. The condition does not remove the strange processes. It ignores them. And the general-relativity theorem needs all causal relations, not a safe subset.

*Noisy version.* Let $s_j$ be the smallest total variation effect of link $j$ over all contexts. **NUMERICAL**, three parties, bits, all consistent processes including fine-tuned mixtures, by linear programming: equal strengths reach at most 1/2 on a two-cycle and 2/3 on a three-cycle, and $s_1+s_2+s_3\le2$. A random definite order attains these. **CONJECTURE:** $\sum_j(1-s_j)\ge1$ round any cycle. **FALSE for quantum processes:** the Oreshkov, Costa and Brukner process has $1/\sqrt2$ each way for two parties, so the sum is 0.586. Bob needs different measurements to use the two directions.

### Claim B. For two parties, violation falls exponentially with records

**PROVED here, elementary.** Two parties, qubit inputs. Each input is copied in a fixed basis into $R$ fragments nobody undoes, each cutting its coherence by $c\in[0,1]$. A causal inequality violated by at most $V$ without records is violated by at most
$$V\,[1-(1-c^R)^2]\ \le\ 2c^RV.$$
*Proof.* The channel on each input is $c^R\,\mathrm{id}+(1-c^R)\,\Delta$, with $\Delta$ full dephasing. The effective process is a mixture with weight $(1-c^R)^2$ on the one with both inputs dephased, which has a definite order (Baumann and Brukner). The rest is a valid process, so its violation is at most $V$. ∎

On the standard example, the best score in this family is $\frac12+\frac14\sqrt{1+c^{2R}}$ against a causal limit of 3/4: 0.854 at $R=0$, 0.763 at $R=5$, 0.750 at $R=20$ for $c=0.8$ (NUMERICAL, matches the formula).

*Why nobody would act on it.* It is a mixture argument on a 2016 theorem. Two-party processes with a unitary extension never violate a causal inequality anyway, so this treats a disease reversible physics does not have. For three parties the same formula leaves the classical processes untouched.

## 4. Answers to the questions asked

| Question | Answer |
|---|---|
| Does redundancy force transitivity? | FALSE |
| Acyclicity? | FALSE for three or more parties. True for two, KNOWN in substance |
| Can redundancy bound the violation by $f(R)$? | Two parties: yes, $2c^RV$. Three or more: no, $f$ is constant |
| Records reusable as controls? | Does not force it. In the classical process each output already controls the other links. That control is what lets the loop exist |
| Faithful re-broadcasting? | Does not force it. A diagonal process survives any amount of copying |
| Bounded capacity? | Does not force it. One bit per party is enough to violate |
| What does force it? | Links nobody can switch off (Claim A), a record of the order itself (circular), or labs placed in a spacetime (circular) |

## 5. What it rules out, and what would bring us back

It rules out getting geometry's causal order from "many can check it" alone. Objectivity makes *facts* classical. Classical facts can still have no order. Any such programme needs a separate reason why three-party loops do not occur, and that reason cannot be decoherence, redundancy or reversibility.

Come back if someone gives a physical, spacetime-free reason to forbid influences whose direction a third party controls. The first calculation if anyone resumes: prove or break $\sum_j(1-s_j)\ge1$ for four parties and larger alphabets. It would interest only the small group working on processes without causal order.
