# Is the vacuum the most entangled state of a ball once gravitons count?

**Gravity 37 · Version 5, 29 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](most-entangled-ball-with-gravitons.pdf) · [LaTeX](manuscript.tex) · [Notes, referees' reports and code](../../../explorations/most-entangled/README.md)

In 2015 Ted Jacobson showed that Einstein's equation follows from an idea about entanglement. Take a small ball of empty space, hold its volume fixed, and ask that its total entropy doesn't change under any small disturbance. That puts empty space at a level point. Is it really a maximum? For a ball like this, physicists left that open once gravitons are included. Those are the quanta of gravity's own waves. We worked it out for a round ball of any size.

## What we show

- **Hold the volume of spacetime fixed, and the answer is yes, in four dimensions.** This is the volume of the ball's "causal diamond", in space and time together. A gravitational wave then shrinks the area of the ball's edge by exactly the amount that its entanglement calls for. The formula is the same whatever the cosmological constant.
- **So empty space has the most entropy**, at leading order, among all states that differ smoothly from it. No other state of the ball in that group ties with it. In flat space this also covers free photons. This step assumes the usual formula for the entropy, and an edge that follows the wave as a quantum object.
- **There's a reason.** A cosmological constant acts on light rays only through the area they sweep out. Changing the spacetime volume is also swept area. So fixing it does the job that a cosmological constant would.
- **Hold the volume of space fixed, and the answer is no.** The mismatch behind this is mainly Iizumi's result. We add a version where the edge moves to its natural place, and states of gravity's waves that have more entropy than empty space. At leading order there's no upper limit, though the effect is tiny.

**If you want to test this quickly:** the ball's edge has to follow the wave, as section 3 of the paper says. If you use the published formulas for a diamond fixed by its two tips, the electric part comes out with the wrong sign.

## What isn't ours

- **Iizumi** wrote down the formula for the entanglement of gravitons in a flat ball earlier this month, and found that it doesn't match the area at fixed volume of space. Theirs came first. Our first search missed it, and we found it only after the first draft.
- Huerta and van der Velde have the same formula for each wave pattern of a simpler field. Benedetti and Casini reduced gravitons in a sphere to such patterns. Sperzel put the two together in an online essay in June.
- Van den Berg, Vi and Erices each held the spacetime volume fixed this month, at first order, and got Einstein's equation. None of them looked at gravitons or a maximum.
- **Much of the argument for the maximum was already in print.** Bueno, Min, Speranza and Visser said in 2016 what a proof would need. Toupin wrote the change in entropy as a negative part plus a geometric part, and named the geometric part but didn't calculate it. For gravitons that's the part that decides the answer, and it's the part we work out.
- Jensen, Sorce and Speranza said in 2023 that empty space needn't be the maximum, and left gravitons to future work. Their formula already covers photons in a flat ball.
- Bianchi argued in 2012 that a flat horizon's area and its entanglement change together, gravitons included.
- For the whole visible patch of de Sitter space, a maximum was already known (Chandrasekaran, Longo, Penington and Witten), and Klinger, Kudler-Flam and Satishchandran include gravitons. Ours is about smaller balls.
- The formula for the change in entropy is standard. Kudler-Flam and others made it precise in 2023.
- Dain and Friedrich, and Jezierski, showed long ago that two functions are enough to describe the waves in the proof.
- Longo and Morsella have the matching formula for an ordinary scalar field. Jacobson, Senovilla and Speranza have the calculation behind the mismatch for tiny balls.
- Pellegrin corrected the published formula for the volume of a small diamond. We use the corrected one.
- Chruściel and Paetz used our light-cone method before us, for a different question.

For the result at fixed spacetime volume, the maximum for gravitons in a ball, and our additions at fixed volume of space, we found no earlier example. We made three searches of arXiv, INSPIRE, Zenodo, GitHub and the web on 28 December 2026. The closest work on gravitons in a ball was only on Zenodo, so there could be more like it. The details and the gaps are in [PRIOR-WORK.md](../../../explorations/most-entangled/PRIOR-WORK.md), [PRIOR-WORK-V4.md](../../../explorations/most-entangled/PRIOR-WORK-V4.md) and [PRIOR-WORK-MAXIMUM.md](../../../explorations/most-entangled/PRIOR-WORK-MAXIMUM.md).

## How it was checked

- **The main theorem** has been worked through by several AI agents. The [paper's referee](reviews/referee-1.md) redid every step and found no wrong equation. Their report uses version 1's numbers, where the main theorem was Theorem 5.
- An agent given only the question [calculated it directly in curved space](../../../explorations/most-entangled/checks/blind-curved.md), and agreed to about 5 parts in 10 trillion, for either sign of the cosmological constant. Another did the same [in flat space](../../../explorations/most-entangled/checks/blind-v4.md).
- Exact solutions of Einstein's equation also agree: to 2 parts in a billion for flat plane waves, and 2 parts in 10 million for a wave in de Sitter space.
- **The proof of the maximum** was written by [one referee](reviews/referee-2-maximum.md) and redone by [another](reviews/referee-3.md), who read all of version 2 and found no wrong equation. They asked for small additions, which went into version 3.
- **What changed in version 3** has been checked by [another agent](reviews/check-4.md), who found no wrong equation and corrected some wording. They read the whole paper once, but didn't redo the parts that hadn't changed. The drafting agent rechecked the [algebra](reviews/drafter-numbers.py) and the [edge's jitter](reviews/drafter-jitter.py).
- **Version 5's new formula**, for matter in every dimension, was [proved by one agent](../../../explorations/why-four/referee/REPORT.md), tested exactly on 70 random sources, and derived again by [a cold reader](reviews/check-5.md). That reader found one false sentence and two overclaims in the draft. The fixes are in, and only the drafting agent has read them since.
- No specialist has checked any of it.

## What it doesn't show

- It says nothing against Jacobson's derivation, which works at first order and sets gravitons aside in tiny balls.
- It fails in more than four dimensions, for at least one kind of wave. Gravity's waves are conformal only in four dimensions, but we haven't shown that this is why.
- It fails for matter with a trace, which is most matter. Holding the volume of space fixed does better there.
- It doesn't cover every field without a trace. A "conformally coupled" scalar field beats empty space, unless the entropy gets an extra term at the edge.
- It's a maximum over states, not over shapes of the ball. States that are singular at the edge aren't covered.
- For a negative cosmological constant, the state that wins isn't the usual anti-de Sitter vacuum.
- Each electric wave makes the edge jitter by a finite amount, but the total over all waves is infinite. A full definition of the edge as a quantum object is still missing.
- Jacobson and Visser argue in print that a limit on size should apply at one time, so a spacetime volume is the wrong thing to fix. We don't have a full answer, and we know of no count of states with it fixed.

## What changed in version 3

- More credit: for the form of the maximum, the entropy formula, the two functions and the de Sitter case.
- Three missing reasons in the proof of the maximum, and clearer definitions.
- A rule for the edge that doesn't rely on the diamond having two tips, and a simple description of where the edge is.
- No formula has changed. The theorem about the maximum now says what it assumes about photons.

## What changed in version 4

- Only wording and credits. It also corrects version 3, which said that no theorem had changed.

## What changed in version 5

- **A correction.** Version 4 gave a rule about the edge's total curvature (Gauss–Bonnet) too much credit for why four dimensions is special. It keeps the proof short, but matter doesn't need it.
- The formula for matter now covers every dimension from three up.
- New credits to Bianchi, to Chirco and others, and to Farnsworth and others, and a fuller one to Erices.
- No theorem changed. [Version 4](https://github.com/andrew-scorchsoft/physics/blob/94558be2/papers/gravity/gravity-37/most-entangled-ball-with-gravitons.pdf) is still there to read.

## Check it yourself

Run `bash build.sh` to rebuild the PDF. Most scripts are in [explorations/most-entangled/checks](../../../explorations/most-entangled/checks). `referee-4-planewave.py` and `referee-4-desitter.py` test the main theorem on exact solutions. `blind-curved-forms.py 1 2 odd` does it by direct calculation, for a cosmological constant of 1 and an odd wave with l = 2. `referee-5-forms.py` checks the mismatch for every pattern of wave. In [reviews](reviews), `referee-2-maximum-checks.py` tests the maximum on a lattice, and `referee-3-finite.py` tests one step of the proof without one. They need numpy, scipy, sympy and mpmath, and take under a minute each.

## What it leaves open

- Is there a way to count states with the diamond's spacetime volume held fixed?
- What is the ball's edge as a quantum object, when it has to follow the wave?
- Is there something natural to hold fixed in more than four dimensions?
- Is there one rule that works for all matter and for gravitons?
- Which rule should pick the region in the algebraic approach to gravity?
