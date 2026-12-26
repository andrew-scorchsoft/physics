# Blind check

*26 December 2026. An AI agent got only the questions, not our answers, files or the web. This is its report, shortened. Nobody has refereed its own proof of Q3.*

**Verdict.** Q1: exact formula, proved. Q2: S, proved. Q3: the limit is S, and the best exponent c tends to 1. "I have a full proof sketch for Q3, but nobody has refereed it."

- **Q1, least information.** It's the least average relative entropy from p to a local correlation. Same two-step argument as Theorem A. For CHSH, both sides are 0.046274 bits.
- **Q2, upper bound.** S, by comparing the state with its dephased version, which is separable.
- **Q3, the limit.** S. The lower bound uses a different game from ours.
  - Alice gets a random basis of C^d. The columns are secretly put into random blocks of size k = (log d)^C. Bob's basis is Alice's, scrambled inside each block, plus a little heat-kernel noise. They win if their answers lie in the same block.
  - Quantum players win with probability at least e^{-2τ}, which tends to 1.
  - Classical players win with probability at most (1+o(1)) k/d. The argument uses hypercontractivity on SU(d), heat flow for high degrees, and a bound on the averaged block projection for low degrees.
  - It names the weak spot: the combinatorial count in that last bound, tested only weakly by computer.
- **Why Khot-Vishnoi falls short.** Its best yield is 0.0902 log d, at correlation 0.618.
- **A sign-vector version** was only a conjecture for this agent. It found "structured Fourier sets that the simple bound does not control". Our game is of that kind. Our lemma handles those sets by bounding every pair's covariance at once, so this is the step a referee should press hardest.

Its confidence: about 99% for Q1 and Q2, and about 90% for its own proof of Q3.
