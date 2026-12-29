# Round two: does nature lock its own records?

29 December 2026 · Claude, lead, for Andrew Ward. Claim and plan, written before any of this work. Round one is in the [decision note](README.md). Andrew asked us to explore the two open questions, and anything else in this area that might lead to a breakthrough, with many agents in parallel.

**The bigger question it feeds.** Round one put the lock in by hand. If physics supplies it, "which causes can observers ever establish?" becomes a question about clocks, horizons and geometry, not about a rule we made up.

## Lines

| Line | Question | What would kill it |
|---|---|---|
| 1. Clocks (D261) | Does an unknown clock origin lock two records, and what shared reference unlocks them? | The records' own medium gives away the relative shift, or any reference good enough to check the records already unlocks the test |
| 2. Messages (D262) | With readable records and messages only, what does certain detection cost: M^(−1/2), M^(−1) or between? | A protocol at 1/M, or a proof that the square root is best. Either one settles it |
| 3. Bulk meeting point | Holography says some events in the bulk need boundary regions to share correlation. Is a joint-only influence the same thing, and does it say when a geometry has a meeting point? | Our bounds follow from the connected wedge theorem or nonlocal computation bounds, or add nothing to them |
| 4. Horizon as the unseen recorder | One record nobody holds hides an influence for good. A horizon or the gravitational field keeps such a record. Which influences does that put out of reach? | It restates known horizon decoherence with no new consequence |
| 5. Order from what many can check | If an influence counts only when many observers can each check it, must the relation be a partial order, as geometry needs? | A simple counterexample, or a known theorem on classical causal structure |
| 6. Sideways | A fresh agent asks what round one changes elsewhere | Nobody would do anything differently |

## Rules for this round

* Lines 3 to 6 are scouts. Each does its search, then its kill test. Only survivors get more work, a direction number and a prediction.
* Lines 1 and 2 start with a full search next to numerical kill tests. No proofs until the search reports.
* A separate referee reads the unrefereed notes of round one, MESSAGES and STABILITY, because line 2 builds on them.
* Not touched: D260 and D263, which another session has claimed, and the gravitational clock, halo and D239 programmes.

## Progress

| Line | State, 29 December 2026 |
|---|---|
| 3. Bulk meeting point | **Dead as asked.** Shared entanglement can replace a meeting, so success certifies nothing ([note](round2/SCOUT-BULK.md)). A lead about what messages can read inside a connected wedge is parked |
| 5. Order from checkability | **Dead.** A three-party loop survives any number of copies ([note](round2/SCOUT-ORDER.md)) |
| 6. Sideways | 20 of 21 ideas killed ([note](round2/SIDEWAYS.md)). One goes on as line 7 |
| 7. Many branches | Taylor and McCulloch ([2308.04494](https://arxiv.org/abs/2308.04494)) test whether branches of a quantum state have split by comparing them in pairs. Can every pair be hard to interfere while the whole state is easy to undo? **Dies if** some pair is always cheap, if their paper already limits the claim, or if someone has answered it. **The principle is KNOWN** ([search](round2/SEARCH-BRANCHES.md)). One appendix step fails, but little rests on it. Defended by [a second agent](round2/BRANCHES.md): their rule holds for every state up to a factor set by the smallest branch weight, and up to a factor 2 if groups of branches replace pairs. **Closed as a remark** |
| 1. Clocks (D261) | **Kill condition met for ordinary laboratory clocks** ([note](round2/MEDIUM.md)). An unknown offset is the same on every run, so a few runs give it away. What is left is single-use clocks that are never compared. For partly known offsets ([note](round2/PARTIAL-SHIFTS.md)), a perfect test costs each record an error of about the uncertainty as a fraction of the whole packet. So keepers who can date the event can also find the influence cheaply. **That now has [a proof for every balanced sign](round2/DATED.md), and [P61](round2/TESTS3.md) passed.** The hiding principle is KNOWN since 2003. We found no earlier example of the price against record error ([search](round2/SEARCH-FINAL.md)) |
| 2. Messages (D262) | A [better protocol](round2/PROTOCOLS.md) brings the price to about 0.71/√M, still a square root. A written argument says no protocol does better if only one holder measures the phase. Two-way phase measurements are open. We found no earlier answer ([search](round2/SEARCH-MESSAGES.md)). **A written proof says messages can't reach 1/M at all**: the error is at least of order M^(−2/3) for any number of rounds ([proof](round2/LOWER.md)). Separable measurements reach 2.24/M, so the *ratio* of the two grows with M, while both go to zero. [The referee](round2/REVIEW7.md) found no error and proved the separable side for every even M. [A hunt for a protocol that beats 1/2](round2/PROTOCOLS2.md) found none. [An attempt to prove 1/2](round2/LOWER2.md) gave only a conditional theorem that nobody else has checked. **Parked**: the exponent between 1/2 and 2/3 is open, and what blocks a proof is written down |
| 4. Horizon | **Dead as a limit on causes.** Alternatives with equal outside fields leave the horizon no first-order record, and the general statement is published ([note](round2/SCOUT-HORIZON.md)). One surprise goes on as line 8 |
| 8. A black hole and a uniform acceleration | The slow electric noise along the sphere outside a Schwarzschild hole appears to equal that of uniform acceleration with the same proper acceleration, at every radius. The same may hold for tidal gravity. The lead checked the sums behind it with [separate code](round2/horizon_ident.py). **Dies if** it is published, if a calculation blind to the claim disagrees, or if the gravity case fails when done from the horizon field directly. **A reason has been found** ([note](round2/WHY-HORIZON.md)): slow fields along the sphere see the same hyperbolic space in both cases, and in vacuum only the horizon pulls. [Castiñeiras and Matsas](https://arxiv.org/abs/gr-qc/0002072) called this an open question in 2000. [A blind calculation](round2/BLIND-HORIZON.md) found the same equality for light and for the trace-free tide along the sphere, by direct integration as well as in closed form. Other tidal components depend on how the laboratory is held, so "a mass split along the sphere" needs care. [The search](round2/SEARCH-HORIZON.md) found no earlier statement for light or tides at every radius, but could not open Gal'tsov (1982), which may contain the light case. [The referee](round2/REVIEW4.md) confirms the law, with its absolute size, for a split charge and for a bar turned between two directions. It is false for a single split mass. **The electric case has been implicit since Teukolsky's 1973 thesis** ([search](round2/SEARCH-HORIZON2.md)), so ours is a closed form and a new reading of a known sum. Gal'tsov (1982) and Hartle (1973) are still unopened |
| 1b. Conserved records | **Opened by the search for line 1** ([note](round2/SEARCH-CLOCKS.md)). Records held in a conserved quantity can be read by their keepers and still hide the influence from messages, if no phase reference is shared. The hiding is KNOWN (2003). What is the largest gap at record error δ with a shared reference of size R? **Dies if** any reference good enough for the test already gives the unrestricted cost, so the three quantities never trade. **As a natural lock this is textbook** ([note](round2/NATURAL-LOCKS.md)): remote atomic links already need a shared phase, and a few runs with a fixed phase and a known setting unlock it. The three-way trade is real ([note](round2/REFERENCE.md)): with R charge levels in a keeper's share of the reference, a certain test costs that record an error of at least 1/R. [The referee](round2/REVIEW6.md) confirms it for an audit that conserves the charge, and it is false if a phase standard arrives first. [The search](round2/SEARCH-REFERENCE.md) found no theorem that contains it. A short lemma from known parts |
| Referee | [Both unrefereed notes stand](round2/REVIEW3.md), with corrections made in place. The 12-slot price by messages is 23%, not 33% |

Andrew merged round one (#129) before this round began, so round two goes in a separate pull request.

## Outcome

Closed on 29 December 2026. Nothing met the bar. The [decision note](README.md#what-round-two-added) gives the four results that stand. [Papers we couldn't read](round2/UNREAD.md) lists what might change the credit.

**Kept but not refereed, so not to be built on:** Theorem C and Lemmas 6–8 in [LOWER2](round2/LOWER2.md); Theorems 10 and 11 in [PROTOCOLS2](round2/PROTOCOLS2.md), read once by another agent; the radiation floors near a horizon (Claim F) in [SCOUT-HORIZON](round2/SCOUT-HORIZON.md); the clock and energy numbers in [MEDIUM](round2/MEDIUM.md); the extension of Theorem 9 in [REVIEW5](round2/REVIEW5.md).
