# Does the vacuum glow with electrons too?

**27 December 2026. AI work. No referee and no specialist has checked it.**

**The question.** [The glow argument](../README.md) says that classical gravity can't have an average pull that is both causal and relativistic. If it did, the vacuum would make pairs of particles without end. For a general pull, that was shown only for a scalar, a particle with no spin. The only elementary scalar we know is the Higgs. Is it true for electrons?

**The answer: yes.** PROVED at lowest order, not refereed. It's in [PROOF.md](PROOF.md), and it relies on the main proof's setting and lemmas.

| Matter | Any causal, relativistic pull that isn't zero |
| --- | --- |
| Electron, or any free Dirac particle with mass | Endless pairs, at order G or G². PROVED |
| Light | Endless if the pull has any spin-2 part. No exception is left for pure friction. PROVED |
| Massive spin 1 | Endless at order G², with no tuned case. PROVED |
| Massless spin 1/2 | Endless if there's a spin-2 part. **A trace-only pull makes none** |
| **Light and electrons together** | **Endless at order G² alone, with no special cases.** PROVED |

"Endless" means that the lowest order has no finite rate. The noise is taken to be Gaussian and the same everywhere.

**Why it works.** Take the pair's direction to a complex value where the electron between the two kicks becomes real. The bound blows up there, with a size set by the pull of an electron on its twin. Adding up the spins could have cancelled this. It doesn't, because all that's left on the inner line is a single number. The one mix of spin 2 and spin 0 that makes that number zero fails at first order instead.

**The number.** NUMERICAL, order of magnitude. Use Newton's pull only between 52 micrometres and 1 metre:

- the electrons outweigh **everything in the universe** once pairs of up to about **4 GeV** are counted
- their scattered light passes the measured **X-ray sky** at about **1 GeV**, a kick boost of about 10¹¹.

Electrons cool slowly, so they shouldn't be compared directly with a light budget. That comparison gave the old "40 MeV", which was wrong for that reason and for a missing 1/(2 pi)⁴.

**What it leaves open.**

- Do strongly non-Gaussian noises escape? The bound says nothing about them.
- Does the tuned mix always glow at order G²? The numbers say yes. There's no proof.
- Protons in the tuned case, and spin 3/2 and above.

**Has it met the bar?** No. It removes a real limit from the glow argument, which itself awaits a referee. Nobody has searched for earlier work on this part.

## Scripts

Run from `scripts/` with `OMP_NUM_THREADS=1`. The whole set takes about two minutes. `outputs.txt` holds the last run.

| Script | What it does |
| --- | --- |
| `dirac.py` | The two-kick amplitude, contact term included, and the split by total angular momentum |
| `check.py` | Coordinate-shift identity on both legs, gamma traces against spinors, the double pole |
| `helicity.py`, `wigner.py` | A second code that shares nothing with the first except the author |
| `nonzero.py` | Random mixes, the tuned mix, and the two codes compared |
| `others.py` | Light and massive spin 1, and the crossing rule |
| `mix_small.py`, `size.py`, `size_check.py` | Slow kicks, the energies above, and their checks |
