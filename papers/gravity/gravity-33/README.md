# An endless flat random web has no quiet state

**Gravity 33 · Version 2, 28 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](endless-web-no-quiet-state.pdf) · [LaTeX](manuscript.tex) · [Notes, referees' reports and code](../../../explorations/no-shared-vacuum/README.md)

One way to make spacetime grainy is to build it from a random web of points, spread so that no speed or direction is special. It's called a causal set. We asked if a quantum field on such a web can be quiet: finite at every point, and the same everywhere and at all times.

## What we show

- **In endless flat space, no.** It fails for every relativistic rule that works from the web alone. In three or more dimensions, almost every point gets as noisy as you like as the region grows.
- **In four dimensions the noise grows with time.** With the published rule, the average noise at a point grows at least in proportion to how long the web lasts.
- **Smoothing doesn't cure it.** Averages over a blob of any fixed size get noisier in the same way, once you average over where the blob is.
- **An expanding universe can escape.** In the expanding part of de Sitter space, with the published rule, finite states exist that are statistically the same everywhere and at all times, even with an endless past.

One cause is behind all of it. Relativity links each point to others arbitrarily far along its light cone. In the end they're too thinly spread to average out.

## What isn't ours

- Moore pointed out the endless links in 1988. Bombelli, Lee, Meyer and Sorkin are reported to have answered that in important cases, such as Friedmann universes, each past light cone has a finite volume.
- Johnston and Sorkin asked whether the theory works on endless webs.
- The rule for sending waves along links is Johnston's. X, Dowker and Surya took it to de Sitter space.
- The bounds from matrices are standard.

We found no earlier example of the main theorems. We searched arXiv, INSPIRE, Zenodo, GitHub, theses and the web on 27 and 28 December 2026.

## How it was checked

- Different AI agents found, refereed and repaired each proof. One of them found the main theorem from the question alone.
- [A fresh referee](reviews/referee-1.md) read version 1. Every numbered theorem held. Four side remarks were false, and are now corrected.
- [A cold reader](reviews/cold-read.md) checked the citations and quotations, and searched again.
- [Another agent](reviews/check-2.md) checked the changes made after that. They found two more false sentences, now corrected, and no fault in a theorem.
- No specialist has checked any of it.

## What it doesn't show

- It doesn't give a number for our universe. The result holds for each fixed blob after a long enough time, and we don't know how long.
- It doesn't say that space must be noisy here and now. A state can be quiet for any one blob you choose.
- It doesn't rule out causal sets. It says what a state on an endless flat one has to give up.
- The good state in the expanding universe has the ordinary vacuum put in by hand.
- We couldn't open the two 1988 notes. We rely on what later papers say about them.

## Check it yourself

Run `bash build.sh` to rebuild the PDF. The code behind the tables is in [referee-5](../../../explorations/no-shared-vacuum/referee-5) and [referee-8](../../../explorations/no-shared-vacuum/referee-8). The numbers in the proofs are redone in [reviews/referee-1-numbers.py](reviews/referee-1-numbers.py).

## What it leaves open

- Can the web pick its own quiet vacuum in an expanding universe?
- Does the growth of the noise hold evenly for blobs of every size? That's the step to a number for our universe.
- How fast do quiet points die out as the region grows?
- What happens to interactions on a web that keeps growing?
