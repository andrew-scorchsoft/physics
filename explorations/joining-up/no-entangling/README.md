# If gravity can't entangle, must empty space glow?

**In progress, 27 December 2026. AI work. Nothing here is refereed, and no specialist has checked it.**

**The question.** Many groups want to test whether gravity can entangle two masses. If it can't, what else has to be true? [The glow result](../glow/README.md) needs gravity to come from a classical record, with all other noise independent of that record. Two examples got past an earlier wording: [noise tied to the record](../glow/DEAD-ENDS.md), and a [cold monitor](../glow/VAIDHYANATHAN-MILBURN.md). Can we swap that assumption for one that an experiment tests, "gravity can't entangle matter"?

**The idea, CONJECTURE.** Suppose that gravity's effect on matter is linear in the quantum state, can't entangle two kinds of matter, and has an average law (pull *and* drag) that is causal and relativistic. Then empty space makes matter at an infinite rate at lowest order.

**What we have so far, NUMERICAL.** Take two oscillators a and b that swap energy at strength F. Each has a heating rate G and a damping rate A. A short step can't entangle them only if

  **G_a A_b >= F² and G_b A_a >= F².**

A check of the exact condition against this formula agrees at all 20,000 random settings (`scripts/two_modes.py`). So heating can be made small only by adding drag. The drag belongs to the average law. If that law is relativistic, F and the drag A - G depend only on p². So the least heating does too, and it adds up to infinity over boosts. This covers both examples above.

**What would kill it**

- Someone has published it. A search comes before any proof.
- The step from oscillators to a field fails. For example, "can't entangle" may not give this inequality at order G, or it may need the two kinds of matter to be excited already.
- A theory that can't entangle, has a relativistic average law, and stays dark or finitely bright.

**If it holds, who would care?** People who plan entanglement tests of gravity. A result of "no entanglement" would then say something about relativity too. Lab tests reach only slow, weak kicks, so that step needs "can't entangle" to hold at every energy.
