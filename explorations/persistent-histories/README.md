# Does keeping a history make the world look classical?

28 December 2026 · D181 and D194 · Claude for Andrew Ward's research programme. AI derivations and AI reviews. No specialist has checked any of it, and there is no laboratory data.

**No, not by itself.** A long record can stay almost perfectly readable at every moment while a test still sees the quantum superposition of everything it might have said. With 1,000 independent bits, the whole word can be read correctly 99.75% of the time after every step, and a superposition of all the words still stands out from an ordinary mixture almost perfectly.

**But lasting records do set a price.** Seeing that superposition disturbs the record a little. We worked out how much, and showed with explicit circuits that the price is close to the lowest possible. Records that are made one event at a time, each in its own place, and then left alone do better. Their errors build up only as the square root of the number of events, however many histories are possible.

None of this explains why one outcome happens, where the Born rule comes from, or why time has a direction. **Nothing here meets the project's bar for a step forward in fundamental physics.**

[Definitions, assumptions and failed ideas](FRAMEWORK.md) · [Proofs](THEOREM.md) · [The case against](ADVERSARY.md) · [Experiment](EXPERIMENT.md)

## The idea in everyday terms

Think of a diary with one page. A quantum diary could hold a superposition of many different entries. To an ordinary reader it looks like one definite entry that we just don't know. A cleverer test could reveal the superposition.

[F08](../record-survival/README.md) found that if you only check the diary at the end, it can pass with 99.8% accuracy even though the test saw nearly everything. The test briefly scrambles the diary and puts it back. So we asked: **what if the diary has to be readable the whole time?**

The scrambling trick then fails. What remains is a gentler one. Nudge every letter a tiny amount, too little to spoil any one entry. On a superposition of all entries the nudges add up in step, and the total shows. For $n$ letters and $T$ steps, seeing a clear effect costs a chance of a wrong entry of about $1/(nT^2)$, up to logarithms. That is small, but nothing like the $1/2^n$ that is enough when you only look at the end.

## What we found

| Finding | Status |
| --- | --- |
| **A price for each look.** Compare a run where someone reads the record after every gate with one where nobody does. They differ by at most $\sqrt{WQ}+Q/2$. $Q$ is the chance the reader ever sees the record change. $W$ adds up, gate by gate, how many different words could be turned into the *same* wrong one. The leading term can't be improved | PROVED. The method is mostly known: see below |
| **Nobody has to look.** If the word is merely *readable* to error $e$ after every one of $T$ layers, interference is at most about $\sqrt n\,T\sqrt e$ | PROVED |
| **Circuits that nearly reach it.** One shared nudge, spread nudges and repeated nudges cover short and long times, up to logarithms | PROVED, and simulated |
| **How often to check.** If checks are $\tau$ steps apart, the bits of reliability needed grow as the volume a signal can cross between them, if no message travels faster than the gates allow | PROVED |
| **Histories.** Records written as events happen obey the same limit, however many histories are possible. *When* an entry was written has to be on the record too | PROVED, after three false wordings |
| **Imperfect records build up slowly.** Take records in separate fresh places, then left undisturbed. If each is misread with chance $\varepsilon_k$, the total error is at most $\sqrt{\sum_k\varepsilon_k}$. For $L$ events, each with its own copies, the number of copies per event need only grow as $\ln L$ | PROVED. [The referee](KEPT-REVIEW.md) found this stronger version and the lead checked it |
| **Lasting records force a classical world** | FALSE |
| **Record-keeping gives time a direction** | FALSE. The condition reads the same backwards |
| **Checks can prove a record lasted, rather than being wiped and rebuilt** | FALSE for any fixed list of check times |

**How it was checked.** One agent, given only the question, derived the unread limit, circuits that nearly reach it, the check-spacing limit and the random-check version. Another derived the watched limit, the limit for histories on a recorded schedule, and the continuous-time form. The square-root rule wasn't derived blind: a referee found it and the lead checked it. The time-direction, wiped-and-rebuilt and copying results, and the experiment design, have had no separate check. A hostile referee and then a cold reader broke the wording of the histories theorem three times in all. The repairs are in the version you'll read, and the [failures are kept](FRAMEWORK.md#ideas-that-failed).

## What was known already

* Exact records and exactly classical histories are [equivalent](https://arxiv.org/pdf/gr-qc/9210010) for a pure starting state. That has been known since 1993.
* The skeleton of the first finding is [Mulherkar's Lemma 8](https://arxiv.org/pdf/2609.04503) from September 2026. [Lin and Lin](https://arxiv.org/pdf/1410.0932) and cryptography's ["one-way to hiding" lemma](https://arxiv.org/pdf/1904.11477) have close relatives. Ours covers a record whose content is unknown. It's a short extension.
* In continuous time the first finding turns into the ordinary strength of the interaction with the record, added up over time. So it isn't a new principle.
* The square-root rule is a short use of [known channel-discrimination tools](https://arxiv.org/pdf/2511.10832), in a setting [already described](https://arxiv.org/pdf/1312.0331).
* Ordinary decoherence hides large superpositions far sooner than any of these limits.

We found no earlier example of the unwatched limit with its matching circuits, the check-spacing rule, or the square-root rule for separately kept records. The searches, and what they couldn't open, are in the [index below](#index).

## Who might use it

**People who use records to define histories in quantum theory.** [Strasberg's recent paper](https://arxiv.org/pdf/2610.09845) bounds the error by a count of alternatives. When records are checked only at the end, $L$ events can then need a number of copies proportional to $L$. If each record is known to have been made and kept separately, $\ln L$ is enough. This is modest. For undisturbed records, the change from $L$ to $\ln L$ already follows from that paper's formula. We add the square root, which halves the leading number of copies, and an allowance for later disturbance. It all depends on knowing the dynamics.

**The [experiment](EXPERIMENT.md) is a demonstration, not a better test.** At today's noise it doesn't seriously test our inequality.

We looked for uses in error correction, sensing, cryptography, black holes, area laws and real memory chips. [None held up](SIDEWAYS.md).

## Plain answers

| Question | Answer |
| --- | --- |
| Do lasting histories limit coherence that an observer can reach? | Yes, by the amounts above, and never to zero at a fixed error |
| Can we tell preservation from replacement? | Not from checks at fixed times. A check at a random time catches a blank gap in proportion to how long it lasts |
| Can observers see coherence between alternative histories of themselves? | They can, but not while keeping a sharp record of which one happened. For one bit the limit is $\sqrt{e(1-e)}$, whoever does the test. [Details](ARROW-AND-SELF.md) |
| Can different observers have different effective realities? | Only in the sense of having different measurements available. If both hold perfect records in separate places, those records can't contradict each other |
| Does the comparison with relativity hold? | No. There's no general rule for turning one observer's description into another's |
| Do physical limits constrain every observer? | Copying needs blank memory: $\log_2d$ bits for each extra perfect copy of a $d$-way record. That is close to known results. We found no universal ceiling |
| Is there a link to spacetime or gravity? | None that survived |

## Index

| Page | What it is |
| --- | --- |
| [FRAMEWORK.md](FRAMEWORK.md) | Seven meanings of "lasted", assumption ledger, failed ideas, comparison with F08, links to other work |
| [THEOREM.md](THEOREM.md) | Statements and proofs |
| [BLIND.md](BLIND.md), [BLIND-WATCHED.md](BLIND-WATCHED.md) | Two derivations by agents not shown the answer |
| [REVIEW.md](REVIEW.md), [KEPT-REVIEW.md](KEPT-REVIEW.md) | Hostile reviews of Theorems 1 to 4, and of Theorem 5 |
| [ADVERSARY.md](ADVERSARY.md) | The strongest case against the whole idea |
| [ARROW-AND-SELF.md](ARROW-AND-SELF.md) | Arrow of time, self-observation, and lasting against rebuilt |
| [PRIOR-PERSISTENCE.md](PRIOR-PERSISTENCE.md), [PRIOR-HISTORIES.md](PRIOR-HISTORIES.md) | Literature index, with places in each paper. Continues [the F08 index](../record-survival/SEARCH.md) |
| [SIDEWAYS.md](SIDEWAYS.md) | Who else could use it, and dead ends |
| [EXPERIMENT.md](EXPERIMENT.md) | A test on quantum hardware, with a prediction fixed in advance |

**Reproduce it.** Python 3 with NumPy and SciPy, from the project root. Most take under a minute.

```sh
export OPENBLAS_NUM_THREADS=1
for f in circuits blind_check watched_check adversary_check arrow_check kept_check kept_review experiment; do
  python explorations/persistent-histories/$f.py
done
for m in lemmas factor2 clock pulses sharp fanin pairs continuous steered; do
  python explorations/persistent-histories/review_check.py $m
done
```

The experiment script takes two minutes on three cores. Simulations here check the algebra. They aren't independent evidence about nature.

## What this leaves open

1. **What does a readable record cost in continuous time?** Counting gates isn't physical ([D198](../../DIRECTIONS.md#d198)).
2. **What happens when many events write into the same surroundings?** Our square-root rule needs a fresh place for each ([D199](../../DIRECTIONS.md#d199)).
3. **Is there an exactly classical set of histories close to one with nearly perfect records?** [Halliwell, §4(E)](https://arxiv.org/pdf/quant-ph/9902008), left this open in 1999. Our result gives a nearby classical *process*, which isn't the same thing.
4. **Must cleaning up a record while keeping its phase cost $\log n$ steps?** That is the remaining gap in D181.
5. **Is there a physical floor on the error of a record that an observer can't choose?** Without one, persistence can't decide what looks classical.
