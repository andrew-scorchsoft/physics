# Is the vacuum the most entangled state of a ball once gravitons count?

**Gravity 37 · Version 1, 28 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](most-entangled-ball-with-gravitons.pdf) · [LaTeX](manuscript.tex) · [Notes, referees' reports and code](../../../explorations/most-entangled/README.md)

In 2015 Ted Jacobson showed that Einstein's equation follows from an idea about entanglement. Take a small ball of empty space, hold its volume fixed, and ask that its total entropy doesn't change under any small disturbance. That puts empty space at a level point. Is it really a maximum? Physicists left that open for gravitons, the quanta of gravity's own waves. We worked it out for a round ball of any size.

## What we show

- **Hold the volume of space fixed, and the answer is no.** Some quantum states of gravity's waves have more entropy than empty space. At leading order there's no upper limit, though the effect is tiny.
- **Hold the volume of spacetime fixed, and the answer is yes, in four dimensions.** This is the volume of the ball's "causal diamond", in space and time together. Empty space then has the most entropy at leading order, and no other state of the ball ties with it. That covers free gravitons and, in flat space, free matter whose stress tensor has no trace, such as free photons.
- **There's a reason.** A cosmological constant acts on light rays only through the area they sweep out. Changing the spacetime volume is also swept area. So fixing it does the job that a cosmological constant would.

**If you want to test this quickly:** the ball's edge has to follow the wave, as section 3 of the paper says. If you use the published formulas for a diamond fixed by its two tips, the electric part comes out with the wrong sign.

## What isn't ours

- Jensen, Sorce and Speranza said in 2023 that empty space needn't be the maximum, and left gravitons to future work.
- Longo and Morsella have the matching formula for an ordinary scalar field. Jacobson, Senovilla and Speranza have the calculation behind the mismatch for tiny balls.
- Van den Berg and Vi each held the spacetime volume fixed this month, at first order, and got Einstein's equation. Neither looked at gravitons or a maximum.
- Pellegrin corrected the published formula for the volume of a small diamond. We use the corrected one.
- The reduction of gravitons in a sphere to simple modes is Benedetti and Casini's.

For our theorems we found no earlier example. We searched INSPIRE, arXiv, Zenodo, GitHub and the web on 28 December 2026. Some searches failed. [PRIOR-WORK.md](../../../explorations/most-entangled/PRIOR-WORK.md) and [PRIOR-WORK-V4.md](../../../explorations/most-entangled/PRIOR-WORK-V4.md) have the details and the gaps.

## How it was checked

- AI agents given only the question got the same answers by their own routes, for [fixed volume of space](../../../explorations/most-entangled/checks/blind.md) and [fixed volume of spacetime](../../../explorations/most-entangled/checks/blind-v4.md).
- Separate agents refereed the proofs and repaired them. The last reports are [referee-5](../../../explorations/most-entangled/checks/referee-5.md) for space and [referee-4](../../../explorations/most-entangled/checks/referee-4.md) for spacetime.
- Exact solutions of Einstein's equation agree with the main theorem: to 2 parts in a billion for flat plane waves, and 2 parts in 10 million for a wave in de Sitter space.
- **Some parts of the main proof rest on one agent.** The last referee rewrote them, and nobody has refereed those parts. The paper marks each one.
- The agent that drafted the paper [rechecked its algebra and numbers](reviews/drafter-numbers.py), with [this output](reviews/drafter-numbers.txt). Nobody has refereed the finished text yet.
- No specialist has checked any of it.

## What it doesn't show

- It says nothing against Jacobson's derivation, which works at first order and sets gravitons aside in tiny balls.
- It fails in more than four dimensions, for at least one kind of wave.
- It fails for matter with a trace, which is most matter. Holding the volume of space fixed does better there.
- It's a maximum over states, not over shapes of the ball.
- For a negative cosmological constant, the state that wins isn't the usual anti-de Sitter vacuum.
- For electric waves the edge has infinite quantum jitter. A careful definition is still missing.
- Jacobson and Visser argue in print that a limit on size should apply at one time, so a spacetime volume is the wrong thing to fix. We don't have a full answer, and we know of no count of states with it fixed.

## Check it yourself

Run `bash build.sh` to rebuild the PDF. The scripts are in [explorations/most-entangled/checks](../../../explorations/most-entangled/checks). `referee-4-planewave.py` and `referee-4-desitter.py` test the main theorem on exact solutions. `referee-5-forms.py` checks the mismatch for every pattern of wave. They need numpy, scipy and sympy, and take under a minute each.

## What it leaves open

- Is there a way to count states with the diamond's spacetime volume held fixed?
- What is the ball's edge as a quantum object, when it has to follow the wave?
- Is there something natural to hold fixed in more than four dimensions?
- Is there one rule that works for all matter and for gravitons?
