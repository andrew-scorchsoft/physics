# Does the vacuum glow with electrons too?

**27 December 2026. AI work. No specialist has checked it.** [One AI referee](REFEREE.md) checked the proofs and the two main energies with separate code: they stand, with changes. The changes are in, but nobody has refereed them ([list](PROOF.md#what-changed-after-its-referee)). The one that matters is a short lemma about contact terms, which the referee supplied and we checked.

**The question.** [The glow argument](../README.md) is about gravity as a classical field, or "record". It says that the part of the average pull that the record carries can't be both causal and relativistic. If it were, the vacuum would make pairs of particles without end. For a general pull, that was shown only for a scalar, a particle with no spin. The only elementary scalar we know is the Higgs. Is it true for electrons?

**The answer: yes.** PROVED at lowest order. It's in [PROOF.md](PROOF.md), and it relies on the main proof's setting and lemmas.

**What it doesn't cover.** Any other noise must be independent of the record. If it can be tied to the record, some of the pull can arrive as a direct force, and *the total pull could then stay relativistic*. The noise must also be Gaussian and the same everywhere. Particles couple to gravity in the simplest way (minimal coupling).

| Matter | If the record's pull is causal, relativistic and not zero |
| --- | --- |
| Electron, or any free Dirac particle with mass | Endless pairs, at order G or G². PROVED |
| Light | Endless if the pull has any spin-2 part. No exception is left for pure friction. PROVED |
| Massive spin 1 | Endless at order G², with no tuned case. PROVED |
| Massless spin 1/2 | Endless if there's a spin-2 part. **A trace-only pull makes none at order G, and none with total angular momentum of 3 or more at order G²** |
| **Light and electrons together** | **Endless at order G² alone, with no special cases.** PROVED |

"Endless" means that the lowest order has no finite rate.

**Why it works.** Take the pair's direction to a complex value where the electron between the two kicks becomes real. The bound blows up there, with a size set by the pull of an electron on its twin. Adding up the spins could have cancelled this. It doesn't, because all that's left on the inner line is a single number. The one mix of spin 2 and spin 0 that makes that number zero glows at first order instead.

**The number.** NUMERICAL, order of magnitude. Use Newton's pull only between 52 micrometres and 1 metre:

- the electrons outweigh **everything in the universe** once pairs of up to about **4 GeV** are counted
- their scattered light passes the measured **X-ray sky** at about **1 GeV**, a kick boost of about 10¹¹.

Electrons cool slowly, so they shouldn't be compared directly with a light budget. That comparison gave the old "40 MeV", which was wrong for that reason and for a missing 1/(2 pi)⁴.

**What it leaves open.**

- Do strongly non-Gaussian noises escape? The bound says nothing about them.
- What about noise tied to the record? That's a real way out for the total pull.
- Does the tuned mix always glow at order G²? The numbers say yes. There's no proof.
- Protons in the tuned case, and spin 3/2 and above.

**What isn't ours.** Pearle ([2007](https://arxiv.org/abs/quant-ph/0611212), sections 6.1 to 6.3) already has fermion pairs made by two spacelike kicks, through a scalar coupling. They have no pull and no least noise. [SEARCH-FINAL.md](../SEARCH-FINAL.md) says what was searched for the main claim, on 27 December 2026. It found no earlier example of that. **It didn't search for this extension to electrons, light and massive spin 1,** so don't call it ours yet.

**Has it met the bar?** No. It removes a real limit from the glow argument, and doesn't change who would use it.

## Scripts

Run from `scripts/` with `OMP_NUM_THREADS=1`. The whole set takes about two minutes. `outputs.txt` holds the last run.

| Script | What it does |
| --- | --- |
| `dirac.py` | The two-kick amplitude, contact term included, and the split by total angular momentum |
| `check.py` | Coordinate-shift identity on both legs, gamma traces against spinors, the double pole |
| `helicity.py`, `wigner.py` | A second code that shares nothing with the first except the author |
| `nonzero.py` | Random mixes, the tuned mix, and the two codes compared |
| `others.py` | Light and massive spin 1, and the crossing rule |
| `repairs.py` | Our checks of the referee's repairs: local terms, massive spin 1 exactly, the tuned case |
| `mix_small.py`, `size.py`, `size_check.py` | Slow kicks, the energies above, and their checks |
