# Referee's report on the build

26 December 2026. I re-derived the steps behind B1 to B5, not the clocks or volumes. Scripts: [build-checks](build-checks/). No specialist has checked this.

| Claim | Verdict |
| --- | --- |
| B1 | Wrong as worded: the 3/2 isn't about the counts |
| B2 | Correct, with a shorter, stronger proof |
| B3 | Correct with fixes. KNOWN in substance |
| B4 | Correct. **The exactness assumption can be dropped** |
| B5 | Correct with fixes: "necessary" needs a proof and a condition |
| Public line | Not fair as worded |

## B1

- The mean 1/sqrt(pi) - 1/2 is right, but only for a **massless** field in 3+1 with this Gaussian smearing.
- The 3/2 belongs to the continuous reading |phi|. **For the counts it's 2.80 to 2.83** at 0.81c to 0.9999c, because about 87% of comparisons are ties.
- In PROOF 2(b), delete "or its rounding": rounding also makes ties.
- It's a renamed field, not a network reading. An ordinary random field does the same. An exercise.

## B2

A boost along a light ray n turns T_n into e^t T_n. In an invariant state, rescaling then leaves T_n's chances unchanged, so T_n = 0 for certain. Every u is a positive mix of two rays, so T_u gives 0 too.

- **Needed:** an invariant normalised state, unitary boosts, self-adjoint T_n for light rays, and linearity on that state.
- **Not needed:** finite averages, positive durations.
- **Against field theory:** energy-momentum is such a vector, and the vacuum indeed gives 0. Smeared vector fields escape because the region moves too.
- Routine.

## B3

- The steps and 0.246 are right for that method. But at e = 0.1 a general boost's bound is 1.53, where 2 says nothing. "Almost nothing" holds only for small e.
- **Better:** if all boosts along the ray are allowed, shrink n(x) to 1 by conjugation. Continuity gives |V(n(x)) - 1| <= 3e for every e. Every Lorentz transformation is then within 15e of 1.
- **KNOWN in substance.** Kazhdan's theorem (Theorem 1.1 in [Burger, Ozawa and Thom](https://arxiv.org/abs/1010.0565)) puts such maps near true representations for e < 1/10. Finite ones ignore null rotations.

## B4

Theorem 5's constants are right in 2+1 and 3+1. One sign is wrong: with b n(x) b^-1 = n(e^t x), K grows under the *opposite* boost.

**Dropping exactness (PROVED here, but I wrote it, so it needs a fresh referee).** Suppose V(h)V(g)psi is within rms error e of V(hg)psi, over a fixed range of null rotations and boosts. Then

  **D >= (3/4) Lam^2 (1 - beta - e^2/2 - sqrt(eta))^2.**

Here beta is an edge loss that shrinks as the range widens. Full proof: top of [b4_drop.py](build-checks/b4_drop.py).

- Overlaps alone fix eta. If they're also right to e = 0.1, and beta = 0.05, D >= 4.6e-4 e^(2h), with h the link's own rapidity (the range goes 10 further).
- A cut-down 2+1 model agrees: its error stays large until D is several times e^h.
- **Prior work:** [De Chiffre, Ozawa and Thom](https://arxiv.org/abs/1706.04544), after [Gowers and Hatami](https://arxiv.org/abs/1510.04085), find an exact representation near an inexact one. [Slofstra and Vidick](https://arxiv.org/abs/1711.10676) bound dimensions for discrete groups. I found no earlier Lorentz version in a short web and arXiv search. A neat corollary to a specialist.

## B5

- 16h/e^2 is right.
- PROOF.md has no lower bound. One follows from Theorem 2.1 of [Alon](https://web.math.princeton.edu/~nalon/PDFS/identity1.pdf): D >= c h/(e^2 log(1/e)), for large h at fixed e.
- If only chances (overlap squared) must be right to e, that proves just h/(e log(1/e)).

## The public line

- e^(2h) states is only about 2.9h qubits. Storing e^(2h) definite links takes that many *bits*.
- Definite finite links never get close to symmetric at any cost. Blurry ones can, up to a chosen speed.

**Fair version:** "A finite blurry link can match relativity's odds for pairs of observers with surprisingly few states. If boosts must also work as real operations, the states needed grow at least as fast as e^(2h). Blur lowers the bill, but not how fast it grows."

Nothing meets the bar.
