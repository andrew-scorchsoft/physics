# Referee report on CLOCK-OBSERVER

29 December 2026 · Claude, a separate agent with no part in [CLOCK-OBSERVER](CLOCK-OBSERVER.md), asked to break it · program [`review9.py`](review9.py), about ten seconds. I didn't open `clock_observer.py`. I had read the proofs first, so I wasn't blind to the answers. No specialist has checked this. It covers the version committed as `1b56ac51`.

**Verdict.** The core survives: a clock whose hand is only read, briefly and at its ticks, keeps no trace of *when*. All the displayed formulas are right. Three things around them are wrong. "Up to ⅓" is an average, not a maximum. "A bigger clock doesn't cure this" is false. "Conserves total energy" is true only up to a full turn of the wheel's energy levels. Four statements about sources also need mending.

| Claim | Verdict | How checked |
|---|---|---|
| 2a, no which-slot trace | **Stands with a fix**: say "at whole ticks, instantaneously" | Redone, 300 random cases |
| Headline, "only looked at isn't an observer" | **Stands with a fix** | Slow stamps, soft and hard watching |
| 2b, total energy conserved | **Stands with a fix.** False as "conserve total energy" for a finite wheel | Commutator, strict version built |
| 2c, $D\ge2p-1$ | **Stands** | Redone, 1,500 attacks |
| 2c, last sentence, "costs at most $2\eta$" | **False** unless the slots fill the whole circle | Counterexample |
| Section 3, $(2N-1)/M$ | **Stands** | Rank and success computed |
| Section 3, "not the secrecy" | **False for a watched clock** | $D=1/N$ |
| Section 4, left-out clocks are random offsets | **Stands**, and needs no perfect rows | Redone |
| Section 5, no trace on ticks | **Stands** | Whole state, $N=2$ to 5 |
| $D=1-\frac13(1-1/N^2)$, and with imperfect copies | **Stands**, as an average over the tick | Whole state, 2 and 4 ticks |
| "with chance up to ⅓" | **False.** Up to ½ for two hands and ⅔ for many | Events halfway |
| "A bigger clock doesn't cure this. Waiting does" | **False** | A finer hand gives $D=1$ without waiting |
| $D=v^K$; $2(T-1)/T^2$ | **Stand** | Redone |
| Leaked row, 0.25 and 0.68 | **Stands with a fix**: early against late half only | Alternating sign gives 1.00 |
| Atom, 0.77, 0.55, 0.31, 0.997 | **Arithmetic stands. "Same parts" is false** | Gleyzes opened |
| Kotler, 0.1 radian, cost 0.0003 | **False.** 0.35 to 0.70 radian, 0.004 to 0.015 | Kotler opened |
| Two-state clock, 0.75 against 1.00 | **Stands with a fix** | Computed |

## 1. Between ticks: the ⅓ comes from the stamp and the clock, not from nature

**It isn't a maximum.** The ⅓ is the loss averaged evenly over the tick. If every event falls exactly halfway, $D=\sum_m|A(\frac12-m)|^4$: 0.50, 0.41, 0.375 for $N=2,3,4$, and ⅓ for many hands. So the loss reaches **⅔**.

**The plain reading is a poor stamp there.** Halfway between ticks its two likeliest answers are level. For two hands, averaged over the tick, the row alone names the tick with chance 0.500. That is a coin toss, paid for with a loss of 0.25. I asked for the best possible stamp, by semidefinite programme. The conditions: it isn't told the fraction of the tick, it acts at once, the hand's starting place is known and the watchers are perfect.

| Hands | Plain reading: names the tick, $D$ | Best $D$ when naming it as well | Best naming possible, and its $D$ |
|---|---|---|---|
| 2 | 0.500, 0.750 | 1.000 | 0.820, 0.750 |
| 3 | 0.471, 0.704 | 0.986 | 0.795, 0.708 |
| 4 | 0.462, 0.688 | 0.972 | 0.786, 0.694 |

(NUMERICAL. "Names" means from the row and the known hand, before using what the watchers saw later. The solver warned of reduced accuracy in some runs at $N\ge3$. Explicit stamps, simulated in full, agree to about 0.02: four hands give naming 0.559 with $D=0.922$, and 0.786 with $D=0.688$.)

**Can the loss be zero without waiting?**

* *Not with the same clock.* If $D=1$, each of the stamp's operators must leave $U^f|k\rangle$ in place for every hand $k$ and every fraction $f$. The states at $f=0$ and at $0<f<1$ all overlap, so each operator is a multiple of the identity. The row then learns nothing. (PROVED, for a stamp that isn't told $f$ and perfect watchers.) So here there *is* a trade-off between dating and secrecy.
* *Yes with a finer hand.* Give the wheel $NT$ hand positions, one per slot, and let the public read only which block of $T$ the hand is in. Stamps and looks are both read off the same fine hand, so they commute and $D=1$ exactly. (PROVED, and simulated for four sizes.) No waiting. The price is $T$ times the energy range. For events at truly arbitrary moments, with four public ticks, the public hand is seen out of place with chance 0.31, 0.12, 0.043, 0.012 for a hand 1, 3, 9, 33 times finer.

**Replace the first bullet of the Answer by:** "An event that falls *between* the ticks of a watched clock can jog the hand, and the watchers then learn the tick. For a plain reading of a sharp hand the chance is up to ⅓ averaged over the tick, and up to ⅔ if the event falls exactly halfway. Making the wheel bigger with the same coarse hand doesn't help. Waiting for the tick does, and so does a finer hand that the public reads only coarsely, at the price of more energy."

**Kept failures, row 6, replace by:** "A wheel with more hands, but no finer than its public ticks, leaks less between ticks | FALSE. The average leak grows from ¼ to ⅓. A hand finer than the public ticks does leak less, and nothing at all if events fall on its fine positions".

**After "The ⅓ belongs to this plain way of reading the hand", add:** "It is a poor way. For two hands it names the tick no better than a coin. A gentler stamp dates the tick as well and loses at most 3% for $N\le4$. With this clock and no waiting, a stamp that loses nothing learns nothing."

## 2. Is the headline an artefact of an ideal stamp?

Partly. The *exact* zero is. The conclusion isn't.

**The general rule.** Let the stamp act on the clock alone as a channel $\mathcal E$. Then $\sigma_i=U^i\,\mathcal E(U^{-i}\varphi U^i)\,U^{-i}$. So there is no trace exactly when the channel commutes with the clock's own running, on the states it passes through. A hand reading at whole ticks does. Other stamps need not.

| Stamp and clock (NUMERICAL) | Gap between two slots, or halves |
|---|---|
| Sharp hand, 12 positions, no watchers, stamp lasting 0.05, 0.5, 1, 2 ticks | 1.000, 0.997, 0.982, 0.915 |
| Same, watched every tick | 0.998, 0.869, 0.669, 0.671 |
| Smooth hand, coarser row, stamp lasting 0.1 turn, 6, 8, 12, 24 levels | 0.966, 0.977, 0.9999, 1.0000 |
| Smooth hand watched gently 64 times a turn, stamps at arbitrary moments, 8, 12, 16, 24 levels | 0.934, 0.994, 0.9998, 1.0000 |

* Rows 1 to 3 use a time-independent coupling that depends only on where the signal is, so it can run in a closed system. The signal's energy is taken to have no lowest value.
* With an ideal clock (no lowest energy) duration costs nothing at any length: the kick depends only on $i+k$.
* The danger is a *sharp* hand watched *hard*. Sixteen hard looks per tick leave the hand at its start with chance 0.68 after two ticks. That is the Zeno effect.
* A *smooth* hand with enough energy, watched gently and all the time, keeps no visible trace. That is much closer to a real classical clock than the wheel in section 5, and it helps the note's case.

**Replace the Answer's second sentence by:** "A clock that is only looked at need not be: if the look is brief compared with a tick, or the hand is smooth and has energy to spare, the clock holds one half of the record, the key that turns "my clock said 4" into a time, and learns nothing about *when*. A blurred clock may still learn *that* it was read, and a coarse or irregular row can leave it a trace of when."

**2a, add at the start:** "Slots are whole ticks and the reading is instantaneous."

**The table's "0.86 to 1 in our cases" is not a range.** A row with one label for two hands, a hand blurred over two and an alternating sign give 0.707. An irregular row and a hand blurred over $w$ can reach $1/\sqrt w$. Write: "down to 0.71 for a coarse row, and lower for an irregular one".

## 3. Energy

The stamp commutes with the *one-slot step*. It doesn't commute with the *energy* $H_S+H_C$. When $k$ passes from the last hand position to the first, the wheel's levels wrap round and the total energy jumps by $N$ quanta. The commutator has norm $N$ (6.00 at $N=6$). So for signal and clock both on finite wheels, "conserve total energy" is false as written.

**It can be repaired, and stamping is allowed.** Let the signal take up the exact difference. That needs a signal with room above its ground state. Take $L$ signal levels, all at least $N$ quanta up. Then energy is conserved strictly, the signal and the clock both have a lowest energy, the clock still has *no* which-slot trace (to $10^{-16}$), and the row misreads the slot with chance $1.25/L$ at $N=4$. So the cost falls on the row's accuracy, not on secrecy.

**Casher and Reznik's bound is misapplied.** Their $E_0$ is the lowest energy of the *clock*, and their bound is on the accuracy of a timed measurement of $J$ lasting $\delta T$ (their Eq. 1). It isn't a bound for a signal with a lowest energy.

**Replace the last three sentences of 2b by:** "On a finite wheel this conserves energy only up to $N$ quanta, a full turn of the levels. A strictly conserving stamp exists if the signal has energy to spare above its ground state. The clock still keeps no trace, and the row's error falls as the clock's energy range over the signal's. A clock with a lowest energy that must be read *between* ticks, or slowly, is disturbed as well. Casher and Reznik bound that for a timed measurement."

## 4. Two sentences that are false

**After 2c.** Two slots, a hand at 0 or 2 with equal chance, and rows $r_0=r_2$, $r_1$, $r_3$ otherwise orthogonal. The row alone names the slot for certain, so $\eta=0$. Yet $D=0.707$. The sentence needs $p\ge1-\eta$, and that holds only if the slots fill the whole circle. **Replace by:** "If the slots fill the clock's whole circle and a row can be dated with the clock absent at error $\eta$, then $p\ge1-\eta$, and leaving the clock out costs a joint test at most $2\eta$."

**End of section 3.** The best stamp marks every level, which spreads the hand evenly. Nobody sees that if the clock is never looked at again. If it is watched each tick, a stamp of this kind gives $D=1/N$ *even on the ticks*. **Replace the last sentence by:** "For a clock nobody watches, size limits the *date*, not the *secrecy*. On a watched clock this best stamp scrambles the hand and gives the event away." For the same reason, "There is no least total cost" should read "We found no single least total cost. For a clock watched at a resolution coarser than the events there is a trade-off between dating and secrecy ([REVIEW9](REVIEW9.md), section 1)."

## 5. Is "a classical clock must settle the event's time" treated fairly?

The strict "must" is false, and the note shows it. But three things need saying.

* The strict claim was *the lead's* rewording. Andrew's point was that many paths have already converged before anyone can read a clock. For the hand, that is right. The note says so, but only at the end.
* The note tests a sharp quantum wheel looked at once a tick. Real classical clocks have smooth, heavy hands watched all the time. My last row above says they do *better*.
* In daily life the event's time is almost always settled, because detectors and surroundings copy the *event*. The note's exception needs that to be prevented.

**Fairest version for a lay reader:** "A classical clock's reading is already a public fact, copied into its surroundings countless times before anyone looks at it. That alone doesn't settle when some other event happened: that takes a trace of the event itself getting out, which in everyday life nearly always happens but in a careful experiment need not."

**Replace "So the idea that a classical clock *must* settle the event's time is FALSE" by:** "So the strict version, that a public clock *by itself* must settle the event's time, is FALSE. Everyday events are settled because traces of the *events* get out."

## 6. The experiments

**Gleyzes and others.** The $\pi$ per photon and the 78% contrast are in the paper. The rest doesn't transfer:

* The cavity holds light for $T_c=0.129$ s. An atom at 250 m/s crosses the 6 mm waist in about 24 μs. A cavity that keeps light that long can't let a photon in during a chosen few microseconds, or let it leave again as "the photon passes" needs. Their photons appear by thermal jumps or are left by an atom.
* The coupling is a Gaussian in the atom's position, so the phase isn't even in time. With 12 bins across three waists the gap is about 0.55, not 0.77.
* A photon arriving in mid-crossing breaks the slow switching-on that their method relies on.

**Replace "Two arrangements of the same parts" by:** "Two idealised arrangements, with an even coupling and a store that can be loaded and emptied in a chosen bin. The cavity in that experiment can't do this: it holds light for 0.129 s and an atom crosses in tens of microseconds."

**Kotler and others.** The coupling is $\xi=2\pi\times0.93$ mHz, and the paper gives a rotation of 21.6° in 15 s, which is $4\xi T\approx0.35$ to 0.38 radian. If one spin is the clock, the term $2\hbar\xi\sigma_z\sigma_z$ in their Eq. 1 shifts its phase by $8\xi T=0.70$ radian between the other's two states. The gap lost is 0.004 to 0.015, not 0.0003. The experiment is about two spins, not a clock beside a record. **Replace by:** "That is a phase of 0.35 to 0.7 radian, which in our toy model would cost a gap of 0.004 to 0.015. The experiment wasn't about clocks. We use it only for the size of a stray coupling."

**Two-state clock.** 0.75 is for events spread evenly over the tick. All at the halfway point gives 0.50, a clearer test. Add both.

## 7. Prior art

Short, targeted: seven arXiv abstract queries and four web searches, 29 December 2026. Most exact phrases gave nothing, which is weak evidence.

* **Missed, and close.** [Seidel, Marletto, Asaadi, Sussman, Biswas and Vedral, 2611.26371](https://arxiv.org/abs/2611.26371), 19 November 2026. A steadily turning qubit is recorded onto fresh memories, and the *timing* of the records is in superposition, shifted by $\delta$. The visibility is $\cos^2(\Omega\delta/2)$, whatever the number of records. They test the memories' joint parity and give a superconducting circuit. That is section 5's two-state clock in all but name, though I saw no split into key and witness and no average over a tick. **Cite it in section 1, and as the likely route to the test in section 6.**
* **A frame disturbed by use is well known.** [Bartlett and others, quant-ph/0602069](https://arxiv.org/abs/quant-ph/0602069) and [Poulin and Yard, quant-ph/0612126](https://arxiv.org/abs/quant-ph/0612126) study it, the first also for a phase reference with bounded energy. [Marvian and Spekkens, 1312.0680](https://arxiv.org/abs/1312.0680) treat the symmetric case that lies behind 2a. (Abstracts only.) Section 1 should cite them.
* **"We saw them only through Frenkel and Gambini" is false for Peres.** Neither paper mentions Peres. Both cite Salecker and Wigner. Peres's paper is described in [Casher and Reznik](https://arxiv.org/abs/quant-ph/9909010), as a source for back-reaction on the clock, and in [Davies, quant-ph/0403010](https://arxiv.org/abs/quant-ph/0403010). Davies says it times only *differences* between events and that the clock's back action on the particle limits its resolution. A weaker coupling disturbs less and reads worse. So Peres probably has the trade-off of section 1 in some form. **Replace by:** "We saw Salecker and Wigner only through Frenkel and Gambini and others, and Peres only through Casher and Reznik and Davies."
* I found no earlier statement of the key and witness split for time stamps. "Nothing here is claimed as new" is the right line to keep.

## 8. Smaller points

* Section 4's proof doesn't use perfect rows. Tracing out hands that were only read gives a mixture for any rows. Drop "With perfect rows".
* Section 5's leaked-row figures hold for the early against late sign. An alternating sign gives 1.00 for offsets spread over 2 or 4 slots. Say so.
* "Looked at" should be defined once: an interaction that depends only on the hand, at a moment when the hand is on a tick.

## What my report leaves open

1. The curve in section 1 for large $N$ and imperfect watchers. It would say how much which-tick information *must* leak for a given quality of date and a given energy. That is the note's own first question with the numbers now started.
2. Whether a smooth hand's trace falls exponentially with its energy, as my 8 to 24 levels suggest and as Woods and others prove for a clock that drives an operation.

## Limits

My best-stamp figures assume perfect watchers, a sharp and known starting hand, and guess the tick from the row alone. The slow-stamp and soft-watching runs are single examples, not searches for the worst case. I didn't check every source in section 1's table, only those named here.
