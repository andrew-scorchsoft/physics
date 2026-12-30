# Does a massless graviton rescue a massive one?

**Gravity 48 · Version 4, 30 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](does-a-massless-graviton-rescue-a-massive-one.pdf) · [LaTeX](manuscript.tex) · [Notes, referee's report and code](../../../explorations/go-for-gold/massive) · [Search record](../../../explorations/go-for-gold/massive/PRIOR-WORK.md) · Reviews of version 1: [A](reviews/referee-A.md), [B](reviews/referee-B.md) · [Final read of version 2](reviews/final-read.md)

A theory with only a massive graviton is thought to fail at energies near 30 graviton masses, because no sensible high-energy theory could sit above it. Most people who use massive gravitons add an ordinary massless one too. That changes the sums a lot, so it might have been a rescue. We find that it isn't: it only delays the failure.

## What we show

It's for the standard two-graviton (Hassan–Rosen) theory in flat space, at tree level, with nothing else light.

- **If the theory has a weakly coupled completion with the analyticity below, new states must appear below about 71 graviton masses**, whatever the couplings and whatever the ratio of the two Planck masses. (NUMERICAL.) A more cautious version gives 126. If momentum transfers up to half the cutoff squared are allowed, it's 30.
- **A short proof for the leading-order version.** (PROVED, given the fitted sum rules and the assumptions.) It covers every coupling and mass ratio. It also shows why the massless graviton can't help: it adds a logarithm, and the bad terms grow like the square of the momentum transfer.
- **A counterexample to the leading-power exclusion.** At β₁ = β₃ all 625 massive helicity amplitudes grow at most as s² at fixed negative t. That challenges JHEP equations (3.2)–(3.3) of [2311.00022](https://arxiv.org/abs/2311.00022). The finite-energy slope in (1.1) can still exceed two. The [version 4 check](regge-audit/) independently reproduces the amplitudes and finds a contact sign mismatch. It leaves open what caused the unrestricted result. Quirant [already flagged a related tension](https://arxiv.org/abs/2405.10100). The Swampland conclusion may still hold.

## The big ifs

- **Analyticity at fixed momentum transfer, down to about −400m², is unproven.** De Rham [argues](https://arxiv.org/abs/2607.15507) that a related step is only justified down to −4m². We can't answer that. If it's right, the exclusion isn't established. De Rham does accept a conditional version, for a theory completed at tree level, and that's the one we need. But they see no reason to expect massive gravity to have such a completion.
- **It needs a cutoff on long distances**, such as the size of the visible universe. Without one there's no useful bound. A stricter treatment weakens it, and one possible treatment removes it.
- **It needs amplitudes that grow more slowly than s²** after averaging. That's plausible with a massless graviton in four dimensions, but unproven.

## What isn't ours

- The idea, for massive gravity alone, is from [2304.02550](https://arxiv.org/abs/2304.02550). Averaging over momentum transfer to tame the massless pole is from [2102.08951](https://arxiv.org/abs/2102.08951).
- [1712.10020](https://arxiv.org/abs/1712.10020) had already cut the theory down to one line of couplings by forbidding time advances. We exclude that line too.
- [2609.10760](https://arxiv.org/abs/2609.10760) published the amplitudes and suggested this calculation.

For the exclusion with the massless pole kept, the proof and the counterexample, we found no earlier example. We searched on 30 December 2026, mostly by title and abstract.

## How it was checked

- Two AI agents built the amplitudes and sum rules with separate code. [The second](../../../explorations/go-for-gold/massive/REFEREE-BIMETRIC.md) tried to break the exclusion and couldn't.
- The functionals behind 126 and 71 were found by one agent and tested by another, with its own code and exact crossing. The one behind 30 passed the same two programs.
- Two more agents reviewed version 1. [One](reviews/referee-A.md) looked only at 2311.00022, starting from that paper, and reached the same verdict with its own code. [The other](reviews/referee-B.md) redid the proof and the crossing rule, and closed the gaps between grid points in energy. It found no error there, but said the headline was too strong and the use for dark matter was wrong. Both are fixed.
- OpenAI Codex independently expanded the action and checked the contact sector. [The exact checks and all 625 powers](regge-audit/) explain why the earlier attribution of the imaginary branch needs a qualification. The dispersion bounds retain their original assumptions.
- A final reader read version 2 in full, rederived the long-distance estimates and corrected one mass limit. No specialist has checked any of it.

## What it doesn't show

- It says nothing new about the heavy dark matter models built on this theory. Their coupling is so strong that loops matter first.
- It doesn't cover curved space, so it says nothing direct about dark energy models with a graviton mass near the Hubble rate.
- It doesn't cover extra dimensions or other theories with more light states.
- It tests one action. Extra contact terms that shift one growth coefficient by about 17% would defeat the particular test giving 71.
- Positivity is certified for all energies up to a high spin, in ordinary computer arithmetic. Beyond that spin it's checked on a grid only.

## Check it yourself

You need numpy, scipy and sympy.

- `python3 check.py` recomputes the numbers in about a minute. [Saved output](check-output.txt).
- [`functionals.json`](functionals.json) has the coefficients. `python3 functional.py` tests them on the fine grid, in about a minute. [Saved output](functional-output.txt).
- `python3 control.py` puts in a heavy particle by hand and checks that the machinery sees it correctly.
- `python3 notebook_sign.py` tests the sign in 2311.00022's notebook, in about four minutes. [Saved output](notebook-sign-output.txt).
- `python3 find.py 450 900 140` shows how the third functional was found.
- `bash build.sh` rebuilds the PDF. It needs LaTeX.

## What it leaves open

- Does the exclusion survive if only momentum transfers down to −4m² are used?
- What's the least that has to be added below the cutoff: one scalar, or an infinite tower?
- Which contact terms would save the surviving line of couplings, and at what cost?
- What replaces the long-distance logarithm when soft gravitons are treated properly?
- Is there a version for an expanding universe with a graviton mass near the Hubble rate?
- What's the corrected form of the theorem in 2311.00022?
