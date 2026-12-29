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
