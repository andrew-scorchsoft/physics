# Is the clock itself an observer?

29 December 2026 · Claude, for Andrew Ward, who asked it · checks in [`clock_observer.py`](clock_observer.py), ten seconds. **Nobody has refereed this**, and no specialist has checked it. Nothing here is claimed as new.


> **Corrections, 29 December 2026.** [A separate referee](REVIEW9.md) redid every proof with separate code. The core stands: no trace on the ticks, left-out clocks equal random offsets, and both between-ticks formulas, as averages. These statements below don't stand as written:
> * **FALSE:** "up to ⅓ … a bigger clock doesn't cure this." ⅓ is the average over a tick, and halfway between ticks the loss is up to ⅔. It belongs to a poor way of reading the hand. The best stamp found that dates the tick equally well loses at most 3% (NUMERICAL, up to 4 hands). A hand *finer* than its public ticks can lose nothing, for more energy.
> * **"A clock that is only looked at is not an observer"** needs this: *if the look is brief compared with a tick, or the hand is smooth and has energy to spare.* A stamp lasting a whole tick on a watched sharp hand leaves D = 0.67.
> * **FALSE for a watched clock:** "size limits the date, not the secrecy." On a watched clock the best-dating stamp scrambles the hand and gives the event away. So there *is* a trade-off between dating and secrecy when a clock is watched more coarsely than the events fall.
> * **FALSE as worded:** "costs a joint test at most 2η." It holds if the slots fill the clock's whole circle.
> * Energy is conserved only up to a full turn of the wheel. A strictly conserving stamp exists if the signal has energy to spare, with a small row error.
> * The two cavity arrangements are idealised, not "the same parts". The Kotler figures were wrong: the phase is 0.35 to 0.7 radian, which would cost 0.004 to 0.015.
> * **Missed, and close:** [Seidel and others, 2611.26371](https://arxiv.org/abs/2611.26371), 19 November 2026, has the two-state clock of section 5 in all but name. Peres (1980) was seen through Casher and Reznik and through [Davies, quant-ph/0403010](https://arxiv.org/abs/quant-ph/0403010), not through the two papers named below.
>
> **The fair version of the classical-clock point.** A classical clock's reading is already a public fact, copied countless times before anyone looks. That alone doesn't settle when another event happened: a trace of the *event* must get out, which in everyday life nearly always happens.

## Answer

**A clock is an observer of an event when the event changes the clock, or something that watches it, differently depending on when it happened. A clock that is only looked at is not: it holds one half of the record, the key that turns "my clock said 4" into a time.**

So Andrew's hit lands on our wording. The *row alone* isn't an observer of the time either. The row and the clock together are. But the plan's worry that every clock is a hidden witness is **FALSE**: a finite clock can stamp an event, conserve total energy, and keep no trace of when.

**A classical clock** (his second question) is not a witness just because its hand is public. Copies of the hand and copies of the event's time are different things. They mix in two ways:
* An event that falls *between* the ticks of a watched clock jogs the hand. The watchers then learn the tick, with chance up to ⅓. A bigger clock doesn't cure this. Waiting for the tick does.
* With a public hand, any leaked copy of a row is a public fact about *when*. With a private, wholly unknown hand, a leaked row says nothing.

**There is no least total cost** that joins gap, record error and clock size. The three costs come apart, and each reduces to something known. This does not meet the project's bar. It tidies a definition and removes a worry.

## Setting

The signal sits in slots $i=1..M$, in superposition with equal weights. An influence flips a balanced sign $z_i$. A wheel clock has $N$ hand positions and offset $k$, in state $\sum_k\varphi_k|k\rangle$. It is **sharp** if one $k$ has all the weight, **blurred** if not. *Stamping by looking* writes the hand's position into a row: slot $i$ gives $|k\rangle|r_{i+k}\rangle$, with free running undone. The row's labels all have the same energy, so it keeps. $\sigma_i$ is the clock's own state when the event was in slot $i$.

$D$ is the best gap of a joint test. By the known duality in [ORDER 1e](../ORDER.md), if the testers hold S and everything except some outside systems, $D=F(\sigma_+,\sigma_-)$: the overlap of the outside states averaged over the two halves of the sign.

## 1. What is already known

| Opened | What it has |
|---|---|
| [Casher and Reznik, quant-ph/9909010](https://arxiv.org/abs/quant-ph/9909010), sections 2 and 3. **Closest on energy** | "In a closed system, only relative observables may be measured." Quantities timed by an internal clock commute with the total energy. An ideal clock (energy unbounded) has no back-reaction. A clock with a lowest energy does: $\Delta J/J\ge\hbar/((E_C-E_0)\delta T)$ |
| [Woods, Silva and Oppenheim, 1607.04591](https://arxiv.org/abs/1607.04591), abstract | A finite clock can drive an operation with back-reaction "exponentially small in the device's dimension with only a linear increase in energy" |
| [Margalit and others, 1505.05765](https://arxiv.org/abs/1505.05765); [Zych and others, 1105.4531](https://arxiv.org/abs/1105.4531) | **A clock as a witness.** A clock sent down two paths at different rates: "the entanglement between the clock's time and its path yields 'which path' information" |
| [Guerlin and others, 0707.3880](https://arxiv.org/abs/0707.3880); [Gleyzes and others, quant-ph/0612031](https://arxiv.org/abs/quant-ph/0612031) | **A clock as a witness, in the laboratory.** Atoms used as "a clock whose rate is affected by the light" count photons, and show when one appears and disappears |
| [Ahmadi, Jennings and Rudolph, 1209.0921](https://arxiv.org/abs/1209.0921), section I | The Wigner–Araki–Yanase limit applies to observables that do *not* commute with the conserved quantity |
| [Giovanakis and others, 2612.29554](https://arxiv.org/abs/2612.29554), abstract | A frame with limited resources can give *more* information than an ideal one, "arising from the back-reaction of the system onto the frame". Close to section 3 below |
| [Castro-Ruiz and others, 1908.10165](https://arxiv.org/abs/1908.10165); [Hausmann and others, 2308.10967](https://arxiv.org/abs/2308.10967), abstracts | When and in what order events happen, relative to a quantum clock. With gravitating clocks "the time localisability of events becomes relative" |
| [Moreva and others, 1310.4691](https://arxiv.org/abs/1310.4691) | The Page–Wootters picture with two photons: one inside observer who reads a clock photon, one outside who erases it |
| [Zurek, 0903.5082](https://arxiv.org/abs/0903.5082) | Classical means many copies: "The environment becomes a witness with redundant copies of information about the preferred observable" |
| [Miller and Erker, 2603.04556](https://arxiv.org/abs/2603.04556); [He and others, 2207.11043](https://arxiv.org/abs/2207.11043); [Wadhia and others, 2502.00096](https://arxiv.org/abs/2502.00096), abstracts and introductions | *Ticking* clocks are defined so that reading them doesn't disturb them. Watching a quantum clock hard turns it into jumps. Making ticks readable costs far more entropy than making them |

**Known, but not read.** Salecker and Wigner, [Phys. Rev. 109, 571](https://doi.org/10.1103/PhysRev.109.571) (1958), and Peres, [Am. J. Phys. 48, 552](https://doi.org/10.1119/1.12061) (1980). OpenAlex lists no free copy. We saw them only through [Frenkel, quant-ph/0503171](https://arxiv.org/abs/quant-ph/0503171), and [Gambini and others, hep-th/0406260](https://arxiv.org/abs/hep-th/0406260). They may already contain the wheel clock's freedom from trace, and its disturbance between ticks. We worked without them.

**Searched, 29 December 2026.** 47 arXiv title and abstract queries, six web searches, four Zenodo searches (public, no key). We found no earlier example of the key and witness split for time stamps, or of the figure in section 5. This was a short search. Several exact phrases gave nothing, which is weak evidence.

## 2. Does stamping leave a which-slot trace?

| Clock | Its own state afterwards | Joint test without it |
|---|---|---|
| Looked at. Row shift-symmetric (any perfect row is) | The same for every slot, however blurred | $D=1$ |
| Looked at. Sharp hand, any row | The same for every slot | $D=1$ |
| Looked at. Blurred hand, coarse row (one label per several hands) | Learns *where inside the coarse step* the event fell | 0.86 to 1 in our cases |
| Started or stopped by the event | Shows the slot | $D=0$. This clock *is* a row |
| Rate changed by the stored event, or carried along with it | Shows the slot in part | Section 6 |

**2a (PROVED). A looked-at clock keeps no trace.** *If the row states obey $\langle r_a|r_b\rangle=\Gamma(a-b)$, then $\sigma_i$ doesn't depend on $i$.* *Proof.* Tracing out the row gives $(\sigma_i)_{kl}=\varphi_k\bar\varphi_l\Gamma(l-k)$. ∎ It holds for any size $N$, any state $\varphi$ and any number of extra copies of the hand.

**2b (PROVED). Conserving energy doesn't spoil it.** Stamping records $i+k$. Letting everything run for one slot sends $i\to i-1$ and $k\to k+1$, so $i+k$ stays put, and the stamping operation commutes with the total evolution. ∎ It doesn't commute with the clock's evolution alone. Energy passes between signal and clock, and the total is untouched. The Wigner–Araki–Yanase limit doesn't bite, because the thing measured is a relative time. In essence this is Casher and Reznik's section 2, so treat it as **KNOWN**. A wheel is conserved round its circle. On a line the statement is exact only if the signal's energy has no lowest value. Otherwise their bound applies.

**2c (PROVED). A clock that keeps good time can't be much of a witness.** *Let one hand position have probability $p$. For any row states and any balanced sign, the joint test without the clock has $D\ge2p-1$.* *Proof.* A unitary on the row can map $r_{j+k_0}$ to $r_{i+k_0}$ for the likeliest hand $k_0$. The two purified states then overlap by at least $p-(1-p)$, so $F(\sigma_i,\sigma_j)\ge2p-1$ by Uhlmann. Pair the slots of the two halves and use joint concavity. ∎ 4,000 attacks found nothing below it. So if a row can be dated with the clock absent at error $\eta$, leaving the clock out costs a joint test at most $2\eta$.

**What a blurred clock does learn is *whether* it was read.** If "no event" is also possible, the clock's states with and without a stamp overlap by $\sqrt{\sum_k|\varphi_k|^4}$: 1 if sharp, 0.35 if spread over eight slots. It is a witness of *whether*, not of *when*.

## 3. How big must the clock be?

**PROVED, by counting dimensions (KNOWN in type).** *Take a clock with $N$ equally spaced energy levels, and any stamp that leaves the slot in place, conserves the total energy of signal and clock, and writes to a blank row of constant energy. Row and clock together name one of $M$ equally likely slots with probability at most $(2N-1)/M$, and this is reached when the clock's period is $M$ slots.*

*Proof.* The stamp on clock and row for slot $i$ is $U^iV_0U^{-i}$, where $U$ runs the clock for one slot. The state depends on $i$ through $e^{2\pi iim/M}$ with $m$ = final minus initial level, so $|m|\le N-1$. At most $2N-1$ dimensions are used, and $M$ states in $d$ dimensions are named with probability at most $d/M$. To reach it, let the row record both levels, with $m$ evenly distributed. ∎

So dating $M$ slots takes at least $(M+1)/2$ levels. **The clock still has no which-slot trace**, because the row marks its levels. This is where a trade-off could have been: a clock too small to date the event might have had to pay by becoming a witness. It doesn't. Size limits the *date*, not the *secrecy*.

## 4. Who must come to the meeting?

**Left-out clocks are exactly our random offsets (PROVED).** *With perfect rows, tracing out both keepers' clocks in the joint state $\varphi_{kl}$ gives a mixture of shifts $(k,l)$ with law $|\varphi_{kl}|^2$.* *Proof.* The hands label orthogonal states. ∎ So treating a clock as "a number somebody doesn't know" lost nothing. That was the right model.

| Who is missing | What is lost |
|---|---|
| The keepers' clocks | Not the joint test. The *messages* that keep both records are lost, and only if the difference between the two clocks isn't already known. [CLOCK](CLOCK.md) gives the price |
| The signal's clock | Nothing for detection. S's Fourier reading is an *energy* reading, and energy needs no clock |
| The influencer's clock | Nothing for "did it act?". Everything for "where was its pattern?" |

* **If a clock comes**, its keeper can undo the stamp. The row then reads the slot and the clock is back in its first state (PROVED: map $|k\rangle|i+k\rangle$ to $|k\rangle|i\rangle$). So the price is the one for aligned clocks and the clock pays nothing. This step conserves energy only with the signal, or another clock, present.
* **If it stays away**, a Fourier reading of the row with result $m$ multiplies the clock's state by $e^{-2\pi imk/M}$. The hand is unmoved and its energy is kicked by an amount the message names.
* **With every clock absent** three separate Fourier readings still find the influence for certain, and destroy the labels. This is **KNOWN**, see [REVIEW8](REVIEW8.md). The reason is simple: a sign that depends on time changes the signal's energy.

**The influencer's clock.** The honest form of the sign is $z_{i-f}$, where $f$ is that clock's hand. Without it, and with $f$ wholly unknown: "influence or none" has $D=1$, since every shifted balanced sign is orthogonal to the flat packet (KNOWN, Deutsch and Jozsa). "This pattern or the same one moved two slots" has $D=0$. So **whether something acted has a meaning with no outside clock. When it acted needs the influencer's clock, or something tied to it.** If blurred, this clock does learn about the slot: it takes up the energy the signal loses. That doesn't harm detection.

## 5. The classical clock

The surroundings copy the hand, many times, at every tick. Can they stay ignorant of *when*?

**Yes, exactly, if events are stamped on the ticks (PROVED).** A wheel's hand states at the ticks are orthogonal, so looking changes nothing, and neither does a stamp. Every copy shows the offset and none depends on the slot. Checked by full simulation for $N=2,3,4$: $D=1$. ([Miller and Erker](https://arxiv.org/abs/2603.04556) build this in: they require that reading a ticking clock disturbs neither it nor its future readings.) So the idea that a classical clock *must* settle the event's time is **FALSE**. It needs neither infinite size nor infinite energy.

**Only in part, if events fall between ticks (PROVED for this model).** Halfway between ticks a wheel's hand is in a superposition. Reading it there disturbs it, and at the next look it may be in the wrong place. The watchers then know *in which tick* it was touched. *Let events fall evenly inside ticks of $T\ge2$ slots, each stamped by a plain reading of the hand. Let the sign be constant on each tick, and the outside copies perfect. Then*
$$D=1-\frac13\Big(1-\frac1{N^2}\Big).$$
*With two ticks and imperfect copies, where all the looks in one tick together have overlap $\gamma$ between two hand positions, $D=1-\frac{1-\gamma}3\big(1-\frac1{N^2}\big)$. For $q$ copies of overlap $u$ each, $\gamma=u^q$.*

*Proof.* Let $A(x)=\frac1N\sum_ee^{2\pi iex/N}$. A stamp at fraction $f$ of a tick finds the hand at $m$ with probability $|A(f-m)|^2$. The hand is on time at the next tick with the same probability. So it is on time in all with probability $P_0(f)=\sum_m|A(f-m)|^4$. Averaged over $f$ this is $\int_0^N|A|^4=N^{-3}\,\#\{a+b=c+d\}=\frac{2N^2+1}{3N^2}$. (Evenly spaced midpoints give the same for $T\ge2$.) *Perfect copies.* If the hand was on time, the outside state is the same for every tick. If not, the looks show which tick. So asking "which tick, if any?" gives $D\le P_0$, and joint concavity over pairs of ticks gives $D\ge P_0$. *Two ticks.* The outside states for the two ticks are $W_1\rho W_1^\dagger$ and $W_2\rho W_2^\dagger$, where $\rho$ is the state of the jump $j$ and $W_2^\dagger W_1$ is diagonal: 1 for no jump and $\gamma$ otherwise. Hence $F=\|\sqrt\rho\,W_2^\dagger W_1\sqrt\rho\|_1=P_0+\gamma(1-P_0)$. ∎

| Hands $N$ | 2 | 3 | 4 | 5 | many |
|---|---|---|---|---|---|
| $D$, full simulation, perfect copies | 0.7500 | 0.7037 | 0.6875 | 0.6800 | $\to\frac23$ |

This is a link between copies, clock size and lost visibility, but it is **which-path complementarity (KNOWN) applied to a clock's back-action**. The ⅓ belongs to this plain way of reading the hand. A row that waits for the next tick loses nothing.

**A public hand makes leaked rows matter.** Let one copy of a row escape. If the keepers hold the clock and its offset is evenly spread over the whole circle, the escaped row has the same state for every slot, so $D=1$. If the hand is public, $D=0$ (both PROVED at once from the states). In between, at $M=8$: a private offset spread over 2 or 4 slots leaves $D=0.25$ or $0.68$ (NUMERICAL). It works like a one-time pad, which is KNOWN for reference frames ([SEARCH-CLOCKS](../round2/SEARCH-CLOCKS.md)). So what makes the event's time a classical fact is a leaked *row*, or leaked signal, with a public clock to read it by. It isn't the clock alone.

### The lead's conjecture, part by part

1. **Copies of the hand help: right.** They tie the keepers' clocks together, which is all [CLOCK](CLOCK.md) needs. On ticks they cost nothing.
2. **Copies of the event's tick remove interference between ticks: right, and KNOWN.** If $K$ outside copies each have overlap $v$ between any two ticks, a sign constant on ticks keeps $D=v^K$. *But a classical clock doesn't imply such copies*, so the second step of the argument fails as it stands.
3. **Constant across each tick means hidden from everyone: right only if** the copies are perfect *and* stay out of reach. Whoever gathers them all can still find it.

**The price of order $w/T$.** If the tick is fully recorded outside, the packet becomes a mixture of packets of $T$ slots. When the keepers' offsets are known exactly and the sign balances inside each tick, the aligned protocol run tick by tick gives certainty at record error $2(T-1)/T^2$, in place of $2(M-1)/M^2$ (PROVED: it is the same protocol with $T$ for $M$). For uncertain offsets, order $w/T$ is a **CONJECTURE**. The ticks have hard ends, so the keepers must also know where the tick's edges fall, to a small fraction of $T$. CLOCK's Statement 2 is for a circle and doesn't cover that.

**On the wider thought**, that many paths have converged before anyone can read a clock: in this model that is right for the *hand*. It isn't automatic for *what the hand was used to time*. Nothing here tests or needs Wolfram's framework.

## 6. What would be seen

Everything here is ordinary quantum mechanics, so a mismatch would mean an error in our model or in the apparatus.

**A photon in time bins and an atom used as a clock.** Gleyzes and others set the shift so that one stored photon turns the atom's phase by $\pi$. Two arrangements of the same parts:

* *The photon stays.* It enters the cavity in bin $i$ and remains to the end. The atom's phase depends on when it came in. The atom is a witness.
* *The photon passes.* It spends the same time in the cavity whichever bin it was in. The atom learns that it came, not when.

| Atom left out of the joint test | Best gap |
|---|---|
| Passes, any number of atoms | 1.00 |
| Stays, one atom, early against late half, 12 bins | 0.77 |
| Stays, three atoms | 0.55 |
| Stays, ten atoms | 0.31 |
| Stays, one atom, alternating sign, 12 bins | 0.997 |

(NUMERICAL. The many-bin limit for one atom is $\sqrt{1-4/\pi^2}=0.771$.) The figures assume perfect contrast and no photon loss. The experiment reported 78% contrast. Nobody has run this test with coherent bins, as far as we saw.

**An ordinary good clock next to a stored record** is hardly a witness. [Kotler and others, 1312.4881](https://arxiv.org/abs/1312.4881) measured a "millihertz scale" interaction between two ion spins and kept it coherent for 15 s. That is a phase of order 0.1 radian, which costs a gap of only about 0.0003.

**A two-state clock watched every tick**, with events stamped between ticks: gap 0.75. Stamped on the ticks: 1.00. A superconducting or trapped-ion qubit could show this.

**What would kill it next.** A looked-at clock, on its ticks, that dephases the early and late bins beyond ordinary noise. Or a referee who finds the key and witness split already stated for time stamps. Peres (1980) is the first place to look.

## Kept failures

| Idea | Outcome |
|---|---|
| Every clock that stamps an event is a hidden witness | FALSE (2a) |
| Energy conservation forces a trace | FALSE for relative time (2b) |
| A clock too small to date the event must pay by becoming a witness | FALSE (section 3) |
| There is one least total cost joining gap, record error and clock size | FALSE in this model. Date: a dimension count. Witness: ORDER 1e. Messages: CLOCK |
| A classical clock left out never harms the joint test | FALSE with coarse or irregular rows. $D$ is then the same as for a blurred clock with the same hand probabilities. What looks like a witness in one case is a missing key in the other |
| A bigger classical clock leaks less between ticks | FALSE. The leak grows from ¼ to ⅓ |
| Any trace in the clock spoils the joint test | FALSE. A coarse row gave a trace of 0.5 and no loss for a slow sign, because both halves leave the same average trace |

**Is this R669 again?** No. There the record's own labels carry the conserved charge. Here they all have the same energy. If a row's labels differ in energy, R669 applies as well.

## Limits

* The stamp is instantaneous. A real one takes time, and Casher and Reznik's bound then sets a cost we haven't included.
* The classical clock is looked at once per tick. A finite wheel watched much more often than it ticks is slowed or stopped by the watching. We didn't model that.
* Real tagging electronics make many copies of the *row*. That is where which-slot information escapes in practice, long before the clock matters.
* The dissipation of ticking spreads the hand's reading, not the event's time. That follows from 2a only if the dissipation doesn't depend on the event.
* No claim about collapse, consciousness or gravity.

## What this leaves open

1. Watch a clock continuously and stamp events at arbitrary moments, with a time-independent interaction and a lowest energy. Is there then a least amount of which-time information that must reach the watchers, set by the clock's energy? Section 5 shows it is zero with waiting and up to ⅓ without. A bound over *all* stamps that don't wait would be a real result.
2. The price in record error when only the event's tick is public and the keepers know the tick's edges imperfectly (order $w/T$, conjectured).

**30 December follow-up.** [D270](../../relational-response/STAMP.md) gives the optimal instrument for one sharp hand and a finite battery with ideal public reads, including what the final reading alone misses. The arrival and release problem remains open as D275.
