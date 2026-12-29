# Round three: does one perfect clock do all the work?

29 December 2026 · Claude, lead, for Andrew Ward, who asked for this next. Direction D266. Written before any of the work.

**What it feeds.** [Round two](../round2/DATED.md) found that two keepers who can date an event can cheaply find what influenced it. The proof assumes that the holder of the signal S knows its slot exactly. Nobody has such a clock. Either the result survives without it, or a perfect clock is the missing ingredient.

## The question

The packet covers $M$ slots. The influence flips a balanced sign $z_i$, fixed in the event's own frame. S now reads $i+s$, Alice $i+g$, Bob $i+h$. Each offset is known only to a window of slots. Can messages still find the influence, and at what record error?

## The lead's first thought, not checked

Rename the slots by what S reads. Then S has a perfect clock again, the keepers have offsets $g-s$ and $h-s$, and the *sign pattern* is shifted by the unknown $s$. So one uncertain clock at S is the same as not knowing exactly where the pattern sits. If so:

* The unshifted packet is still the same flat state, and every shifted balanced sign is orthogonal to it. A test that only asks "flat or not?" may not care about $s$ at all.
* The trouble is then in the blocks. A block that is balanced for one $s$ needn't be balanced for the next.
* A packet that is *not* flat gives $s$ a second way in.

This may be right, wrong or trivial. It must be checked first.

## What would kill it

1. The renaming makes S's clock irrelevant by a short argument, with the same price up to a constant. Then the condition can simply be dropped from round two. That is a useful answer, but a small one.
2. Any uncertainty in $s$ brings back the full lock.
3. Someone has published it.

What would be interesting is something in between: a price set by how the pattern's own scale compares with the clock error.

## Rules

One agent searches and another works on the kill tests. Nothing is called proved until the search reports. A fresh agent referees whatever survives.

## Added the same day: is the clock itself an observer?

Andrew asked this while the first two agents were at work ("Isn't the clock itself an observer"). It is a fair hit on the model. We treated a clock as a number that somebody doesn't know. A real clock is a physical system that meets the event. The lead's first reading, not checked:

* **A clock can hold the key.** If Alice's record says $i+g$, the value of $g$ is in her clock's hand. Leaving the clock out of the meeting is what makes $g$ unknown.
* **A clock can be a witness.** If stamping the event changes the clock in a way that depends on the slot, the clock is one more record. Round one showed that one unnoticed record hides the influence even from the full joint test.
* **There is no outside frame.** We fixed the sign "in the event's own frame". Physically that frame is another clock: the one belonging to whatever caused the influence. Only differences between clocks can be observed.

**Question.** Put every clock in as a finite quantum system, with nothing outside. Which clocks must come to the meeting, how much does stamping the event tell a clock of a given size and energy, and is there then a least total cost for finding the influence?

**Kill tests.** It reduces to known results (reference frames, Salecker–Wigner clocks, conservation-law limits on measurement) or to our own R669 and the hidden-recorder result in [ORDER](../ORDER.md). Or a clock can stamp an event for free, so that calling it an observer changes nothing.

## Progress

| Line | State, 29 December 2026 |
|---|---|
| Search | [Detection with an unknown pattern is KNOWN](SEARCH-CLOCK.md): Deutsch and Jozsa. Only the price in record error looks open |
| The signal's clock | **Kill condition 1 is met** ([note](CLOCK.md)). S can read its slot as a wave. Its clock error is then an overall phase and drops out. What sets the price is how well the two *records agree with each other*, not whether anyone knows the true time. The test becomes almost certain and not certain. [The referee](REVIEW8.md) confirms every proof and corrects the wording: finding an influence needs no clock at all, but finding it *and keeping the records* needs them to agree |
| The clock as an observer | [A model with every clock inside it](CLOCK-OBSERVER.md). A clock is an observer of an event only if the event changes it differently depending on *when* it happened. A clock that is only looked at holds the key to the time stamp and keeps no trace, even at finite size. **The lead's step "a classical clock settles the event's time" is FALSE** on the clock's ticks. Between ticks it is partly true. [The referee](REVIEW9.md) confirms the core. The leak between ticks is **not** a law: a finer hand or a better stamp avoids it |

## The classical clock (Andrew, 29 December 2026)

**Andrew's idea (paraphrase).** The clocks we experience are classical, as we are. Many paths have already converged before a clock exists that anyone can read. So that convergence is itself an act of observation, made before anyone looks. He linked it to Stephen Wolfram's picture, in which observers are inside the thing they observe.

**What Wolfram says, opened 29 December 2026.** In ["Observer Theory"](https://writings.stephenwolfram.com/2023/12/observer-theory/) (2023): "In observation, one's equivalencing together different states", and "all we perceive is a single thread of history". In ["On the Nature of Time"](https://writings.stephenwolfram.com/2024/10/on-the-nature-of-time/) (2024) a clock's uniform time is compared with heat: the details of how it works drop out. These are a framework and not a tested theory. Nothing below depends on it.

**A sharp version we can test (lead's reading, CONJECTURE until checked).** Call a clock classical if many things around it already hold its reading.

* *That helps.* It is why Alice's and Bob's clocks agree, and [agreement is all they need](CLOCK.md).
* *It also hurts.* Once the surroundings hold the *event's* time to within a tick of $T$ slots, alternatives in different ticks can no longer interfere. That part of the past is settled before anyone looks.
* *What is left* is the influence that acts between alternatives which the classical clock counts as the same moment. If the sign balances inside each tick, the event behaves like a packet of $T$ slots and not $M$, so the price should be of order $w/T$. If the sign is constant across each tick it is hidden from everyone.

So the claim would be: **a hidden cause can be found only through differences too fine for the classical clock to have noticed, by observers whose records agree more finely than that.**

**What would kill it.** It is ordinary which-path complementarity with a new name and gives no new number. Or a clock can be classical without its surroundings learning the event's time at all, in which case the second point fails.

## Outcome

Closed on 29 December 2026. Nothing met the bar.

* **No perfect clock is needed.** Finding an influence needs no clock at all if the records may be destroyed, which was known. Finding it and keeping the records readable needs the two records to agree with each other about time. They needn't be right.
* **A clock is part of an observer.** The time of an event is held by a record *and* the clock that gives it meaning. The clock alone becomes a witness only if the event changes it differently depending on when it happened.
* **A classical clock doesn't by itself settle the past.** A trace of the event has to get out.

**Not covered:** clocks that run at different *rates*, and packets with a shape beyond one peak. The extension of Statement 5 in [REVIEW8](REVIEW8.md) and the energy statements in [REVIEW9](REVIEW9.md) have had no second reader. Salecker and Wigner (1958) and Peres (1980) could not be read, and may contain parts of the clock note. The [wording for papers we couldn't read](../round2/UNREAD.md) applies.
