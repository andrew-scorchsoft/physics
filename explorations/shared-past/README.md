# Does a shared, checkable past force agreement about causes?

> **Scope correction, 29 December 2026.** The headline below assumes the observers can compare *phases* between record values. If each record is held in a conserved quantity such as energy or charge, and they share no phase reference, then each can read their own record perfectly and messages still reveal nothing. That lock is [Verstraete and Cirac's, from 2003](https://arxiv.org/abs/quant-ph/0302039). Applying it here is our own reading and hasn't been refereed ([search](round2/SEARCH-CLOCKS.md)). So "readable" alone doesn't remove the protection. It isn't a natural protection of the past either. It is a missing resource, well known to people who link distant atoms, and [a few runs that share a phase can supply it](round2/NATURAL-LOCKS.md).

**Decision · 29 December 2026.** **Not a past the observers can read.** If observers can read their own records, comparing notes can uncover an influence every one of them had missed, and with many alternatives the records barely change. Protection returns when each record is locked with a secret its keeper doesn't hold, and then it is exact: $G\le D_{\rm rec}+4\delta(1-\delta)$, however many alternatives there are. It needs no quantum link between the parties. None of this meets the programme's bar, and no metric, dimension or gravity follows from it.

[Theorem and proof](THEOREM.md) · [Message protocols that break the conjecture](MESSAGES.md) · [Device and prices](DEVICE.md) · [Causal order](ORDER.md) · [Key leakage, D254](LEAKAGE.md) · [Tests](TESTS.md), [second test](TESTS2.md) · [Prior work](PRIOR.md), [final search](FINAL-SEARCH.md) · [Reviews](REVIEW.md), [second](REVIEW2.md) · [Reproduce or continue](RESTART.md) · [Round two](ROUND2.md) · [Round three](round3/PLAN.md)

Andrew Ward asked whether the physical conditions for a durable, checkable past also force independent observers to agree about which events could have influenced which. He asked for the decisive test at the moment they meet. Claude agents did the derivations, attacks, tests, searches and writing. No specialist has checked any of it.

## What round two added

Andrew asked for the open questions, and anything else promising, to be pursued in parallel. Four results stand after hostile review. None meets the bar.

1. **Dating an event helps to expose its causes.** Secret clock offsets hide an influence. But if both keepers can date the event to a fraction $f$ of the packet, messages find any balanced influence with certainty, and each record misreads at most about $2.34(f+1/M)$ of the slots on average. [Statement, proof and limits](round2/DATED.md), [test](round2/TESTS3.md). For ordinary laboratory clocks the offset doesn't change between runs, so [a few runs give it away](round2/MEDIUM.md).
2. **Messages can't match separable measurements.** For any number of rounds, a nearly perfect test by messages costs a record error of at least $1.7\times10^{-4}M^{-2/3}$. Separable measurements reach $2.24/M$. [Proof](round2/LOWER.md), [referee](round2/REVIEW7.md). The best protocol costs $0.71/\sqrt M$.
3. **A small phase reference has a price.** If records are held in a conserved quantity and a keeper's share of the reference has $R$ levels, a certain test costs that record at least $1/R$, when the later audit conserves the charge too. [Proof](round2/REFERENCE.md), [referee](round2/REVIEW6.md).
4. **A side result about black holes.** A charge held split along the sphere outside a non-spinning, uncharged hole loses coherence at the rate it would in uniform acceleration at the same proper acceleration, at every radius. The same holds for a bar turned between two directions, but not for a single split mass. [Reason and proof](round2/WHY-HORIZON.md), [referee](round2/REVIEW4.md). The electric sum has been implicit since [Teukolsky's 1973 thesis](round2/SEARCH-HORIZON2.md).

**So the answer has shifted.** Readable records don't force agreement about causes at first sight. But the ability that makes a past shared, being able to say when things happened, is also what makes its hidden influences cheap to find. That holds in this model, with the signal's holder helping.

## What round three added

Item 1 assumed that the holder of the signal has a perfect clock. Andrew asked us to test that, and then asked: isn't the clock itself an observer?

1. **Nobody needs a perfect clock.** The signal's holder can read its slot as a wave, and its clock error drops out. If the two keepers' clocks *disagree* by an unknown amount within a fraction $f$ of a flat packet, messages miss the influence with chance of at most about $14f$ and each record misreads at most $6f$, for every balanced influence. They needn't be right about the time, only about each other. Finding the influence needs no clock at all if the records may be destroyed, which is known. The guarantee is weak: it beats full hiding only for $f$ below about 0.03. [Proofs](round3/CLOCK.md), [referee](round3/REVIEW8.md).
2. **A clock is half of an observer.** A record says "my clock read 4", and the clock says what 4 means. Together they know the time, and neither does alone. The clock becomes a witness in its own right only if the event changes it differently depending on when it happened. A public, classical clock doesn't by itself settle when an event happened. A trace of the event must get out. Mostly known parts, put together. [Note](round3/CLOCK-OBSERVER.md), [referee](round3/REVIEW9.md).

**In one line:** finding a hidden cause and keeping your records takes a past that observers agree on, not one they have right.

## One example

A particle takes one of twelve slots. Alice and Bob each keep a separate record of which one. Someone upstream may or may not have flipped a hidden sign on half the slots. That is the influence.

* **Before they meet,** Alice knows her slot. Bob knows his, and it matches. Neither record holds any trace of the sign. Nor do the two together.
* **When they meet and bring the particle too,** the three together can read the sign perfectly. The influence was there by the seal time $T$. They only learn of it later.
* **The price.** With a joint quantum test, a named slot is misread afterwards 9.5% of the time. With phone calls only and labels they can read, the best protocol we have costs [about 21%](round2/PROTOCOLS.md), from its formula. (Earlier versions said 33%, then 23%.) With labels locked by keys neither holds, it costs 50%, and does so for any number of slots.

## One table, one machine

$M=12$ equal slots, balanced sign with half-period opposite, two perfect rows written by F20's contact, the same seal time and the same signal. $G$ is the gap for the hidden sign on all runs, with no postselection. $\delta$ is the address error, worst case over latch settings unless stated.

| Who compares, and how | Result | Status |
|---|---|---|
| Alice, Bob, or both rows without the signal | $G=0$ | PROVED |
| Signal plus all rows but one, that row untouched and reading wrongly 1/64 of the time | $G=1/64$ | PROVED |
| Messages, labels **locked** by independent secret shifts on every run | $G=4\delta(1-\delta)$, so $G=1$ costs $\delta=0.5$ | PROVED, matched |
| Messages, labels **readable**, originals kept, shifts only on calibration runs | $G=0.286$ at $\delta=0.024$. $G=1$ at $\delta=0.206$ (0.333, then 0.233, in earlier versions) | PROVED upper limits on the cost |
| Messages, labels readable, audited only when all labels agree | $G=1$ at $\delta=0.0952$. The surviving records can be **rebuilt copies** | PROVED, matched |
| Joint quantum test, labels locked or readable | $G=1$ at $\delta=0.0952$ | KNOWN, our own R413 |
| Same machine, one extra record nobody holds (its error 1/64) | $G\le1/64$ even for the full joint test | PROVED |
| Late-only control, the sign sent after $T$ | sealed systems have $D(T)=0$ | by construction |

For large $M$ the readable-label costs of $G=1$ fall as about $0.71/\sqrt M$ by messages and $1.17/M$ jointly. The locked cost stays at one half.

**What kind of record matters.** A record that only says "something arrived" is not disturbed at all. Nor is a coarse record whose blocks each contain equal numbers of both signs. Only a record that separates the interfering alternatives conflicts with the test. F20's packet test sees occupation, so it is a different task: its 31/32 readout gap survives here and says nothing about the sign.

## What this does to the conjecture

1. **Agreement is real but weak evidence.** Records that are independent given the event limit what pooling adds about anything carried *by* the event ([bounds](ORDER.md)). They say nothing about an influence carried *between* the event's alternatives.
2. **The failure is physical, not a matter of poor instruments.** F20's own write contact turns the sign into a joint property of the signal and all rows. Reading a row in the other basis gives up the slot and yields that row's share of the key.
3. **Finding nothing never proves there was nothing.** One unnoticed extra record hides the influence even from the full joint test, and no named or quiet run reveals that record.
4. **"Order" depends on who is asking.** Two machines with the same routing look identical to every group lacking the outside recorder and one of Alice or Bob. The full visible group finds opposite one-way signalling for sign settings. This is a difference in what can be *detected*. Both machines carry influence both ways. It is not two causal orders for one world.
5. **The records survive because the runs differ.** On a run that reveals the sign there was no definite slot to preserve. Alice and Bob still agree afterwards. Only someone holding a key or a separate witness could notice a change, and a separate witness would have hidden the sign.

**The weakest assumption that has to fail.** Protection needs all of: two original records, secret and independent shifts that nobody present knows, use of those shifts on the influence runs too, and no shared entanglement. Drop any one and we have a protocol with $G=1$, for a suitable balanced sign, at a cost that vanishes with $M$. Observers who can read their own past have already dropped the second.

## Predictions

[P57](FREEZE.md) and [P58](FREEZE2.md) were pushed before testing. The [tests](TESTS.md) used separate programs. **One conjecture failed.** We expected message-only protocols never to beat $4\delta(1-\delta)$ at four slots. An explicit one reaches 0.200 at $\delta=0.05$, against 0.19. That was part 6 of P57, scored separately; its other parts passed.

[P58](TESTS2.md) then tested the locked version. All four items passed. At six slots and error 0.1 the best gap is 0.360 from above and below. Without the shifts on influence runs it reaches 0.551, just over the frozen 0.55. That second number was a low-risk prediction, since our formula had already fixed it. The tester had read the proof. Everything here is synthetic.

## Failures kept

| Idea | Outcome |
|---|---|
| Good address records forbid the joint test | FALSE. The cost falls as $1.17/M$ |
| Two independent originals, audited in the worst case, stop message-only tests at a rate independent of $M$ | FALSE. [Ask before erasing](MESSAGES.md) gives $G=M\delta$ at small $\delta$ |
| A public transcript that hides the address is enough | FALSE. A secret key shared by the holders defeats it |
| The joint test needs $\log_2M$ entangled bits | FALSE as an entanglement claim. Private classical bits do as well |
| Linear stability for every packet with public labels | FALSE for uneven packets. [Counterexample](STABILITY.md) |
| Trace distance of a leak controls its effect | FALSE. Equal distances give gains of 0.0001 and 0.49 |
| Two models with opposite causal order | Overstated. Opposite *detectable signalling* |
| D254 has a new sharp formula | Mostly KNOWN. Its value is a one-shot coherence quantity of [Regula et al.](https://arxiv.org/abs/1711.10512) |

## What it leaves open

* **D270.** Timing an event between the ticks of a public clock can give away when it happened, unless the clock has a finer hidden hand. What is the least energy that keeps the moment secret? This is the one most likely to turn the clock question into a law.
* **Clocks that run at different rates.** Everything here treats a clock as set wrong, not as running fast or slow. Not started.
* **D267.** Near a charged black hole, light and gravity mix. Does the match with uniform acceleration have a version for the true mixed waves?
* **The message price.** Its exponent is between 1/2 and 2/3. We think 1/2. [What blocks a proof](round2/LOWER2.md) is written down. Parked, because only specialists would use the answer.
* D261 and D262 are answered, as far as we took them, in [round two](ROUND2.md).

**Verdict against the brief.** Not gold: the theorem is an information-and-disturbance lemma whose key does essential work, and it doesn't derive a causal order. It is a fair silver: an exact two-receiver trade-off that holds for any number of alternatives, tied to F20's contact, with a construction for each dropped premise, and a clear negative for the original intuition. Specialists in local state discrimination and quantum records could use the lemma and the message protocols.
