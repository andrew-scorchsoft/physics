# Does one perfect clock do all the work?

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
| The signal's clock | **Kill condition 1 is met** ([note](CLOCK.md)). S can read its slot as a wave. Its clock error is then an overall phase and drops out. What sets the price is how well the two *records agree with each other*, not whether anyone knows the true time. The test becomes almost certain and not certain. A referee is checking it |
| The clock as an observer | An agent is building the model with every clock inside it |
