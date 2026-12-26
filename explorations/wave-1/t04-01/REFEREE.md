# Referee report on T04-01

**Verdict: the claim holds, and the proof is correct.** One sentence elsewhere in PROOF.md is false, two are too broad, and two close papers are missing. All can be fixed with wording. Novelty is small: the every-scale statement is a short corollary of known facts, though I found nobody who states it.

Referee work done 2026-12-26 by an AI agent that didn't do the original work. Not reviewed by a specialist.

## What I tried before reading the proof

My own argument (PROVED, same idea as the author's): write x = p^2, F = 1/G. For a positive density F is concave and F(0) >= 0, so xF' <= F. Integrating the return probability by parts gives d = 2s<xF'> <= 2s<F> = d_s. Equality at one scale means F = x/Z.

| Attack | Result |
| --- | --- |
| 4,500 random positive densities and scales, d from 0.3 to 11, with and without a massless pole | Lowest d_s - d is -5e-15, which is rounding |
| Rival convention: remove the mass gap first, use F - F(0) | Still at least d, because F is concave |
| Rival convention: average the heat kernels of the separate masses instead of inverting G | Still at least d, trivially: d_s = d + 2s<m>, with m the mass squared |
| A ghost | Correctly drops to 2 |
| G = 1/ln(1+x), the slowest useful fall-off | Bound holds. Dimension exists only above a critical scale and blows up there |
| Positive contact term | The return probability is infinite, so there's no dimension |
| Equality at a single scale, weight not 1 | Holds for any weight Z, as claimed |
| Two-scale random walks, aimed at the author's conjecture | 60 optimised starts, none below d. The conjecture survives, unproved |

Scripts: `scripts/referee/blind_attack.py` and `scripts/referee/two_scale_walk.py`, about 10 seconds each.

## Checking the author's work

- **Theorems 1 to 5 and the remark:** read line by line, no error found. The boundary-term, dominated-convergence and positive-mixture steps are all sound.
- **Scripts:** `verify.py` passes in 15 seconds. `kill_test.py`, `walk_search.py` and `gauge_loop.py` reproduce the quoted numbers. The one-loop formula is copied correctly from eq. F3 of 2102.02217.
- **Quotations:** checked against the PDFs of 1006.0984, 1605.08015, 1810.03132, 1507.00330, 1909.12207, 2102.02217 and 2606.19321. All are accurate. The weights 2.5, 2.6 and 0.60, and the scalar's zero total weight, are as published. For the other papers in the author's table I only skimmed for the claims used.

## Required fixes

1. **A false sentence.** PROOF.md, "Where it stops", says that if G falls "no faster than 1/ln x" then P diverges. That's wrong at 1/ln x itself. With G = 1/(a ln(1+x)), P is finite for every s > d/(2a). At a = 3, s = 1, d = 4, d_s is exactly 9. P diverges at *every* scale only if G falls more slowly than 1/ln x.
2. **"The bound is firm for gauge-invariant fields" (README, Limits) is too strong.** It needs the unsubtracted integral of the density over (x + m) to converge. For an operator of short-distance scaling dimension D that means D < d/2, or D < 2 in four dimensions, and then d_s tends to 2d/(d - 2D). Typical gauge-invariant operators, such as the squared field strength (D near 4) or curvature scalars, fail this. Their dimension is undefined, so the bound says nothing. It has real content for elementary scalars and for things like the photon's gauge-independent transverse part. Say so.
3. **Say "scalar field, or one scalar form factor".** For fields with spin, the inverse propagator is a matrix, and the scalar functions multiplying the tensors aren't automatically of the positive form. PROOF.md says "one field component", but the claim doesn't.
4. **The positive contact term adds nothing.** LOG.md section 2 counts it as extra coverage. With c > 0, F is bounded and P is always infinite, so the theorem needs c = 0.
5. **Theorem 4 needs a caveat.** On any closed space d_0(t) falls to 0 at large t, so kappa = 0 and the bound is empty. That includes finite triangulations. It's useful for infinite spaces only. It also assumes the dressing is a positive function of the background Laplacian, which positivity of states doesn't guarantee on a curved background.
6. **Equality wording.** Equality fixes the *two-point function* to be Z/p^2. That the field itself is then free needs a separate standard theorem (Jost, Schroer, Pohlmeyer, named from memory, not opened). Either cite it or say "the two-point function of a free massless particle".
7. **LOG.md section 5** calls the d = 2 causal set operator "a positive case" because p^2 G rises. Rising is necessary for a positive density, not sufficient. The README wording is fine.
8. **Add the two papers below** and soften "What we didn't find elsewhere" to match.

## Closest earlier work

| Paper, opened | What it has | Effect |
| --- | --- | --- |
| Carlip, [1705.05417](https://arxiv.org/abs/1705.05417), section 2.2.2. **Missing from the author's table** | "positivity of the spectral function ... implies that the propagator in a four-dimensional spacetime cannot vanish faster than 1/p^2 ... one must worry that dimensional reduction could indicate the appearance of negative-norm states" | The short-distance version of the claim, in the standard review of the subject |
| Nicolini and Spallucci, [1005.1509](https://arxiv.org/abs/1005.1509), eq. 10. **Missing** | For a continuous positive power-law mass spectrum, D_U = D + 2d_U - 2, so "D_U >= D, while D_U = D for d_U = 1 only" | The bound and its equality case for one family in 2010. They average heat kernels over mass, which isn't the inverse-propagator definition |
| Dvali, Folkerts, Germani, [1006.0984](https://arxiv.org/abs/1006.0984), eq. 15 | p^2 G never decreases | The key lemma, already credited |
| Belenchia and others, [1507.00330](https://arxiv.org/abs/1507.00330), section IV | Weinberg's fall-off argument, and a positive example staying above 4 | Already credited |
| Alkofer and others, [1605.08015](https://arxiv.org/abs/1605.08015), section 3.2 | The clash from the short-distance power law | Already credited |

In probability theory, a positive density makes F a complete Bernstein function, so e^{-sF} is a "subordinate Brownian motion". That F(x)/x decreases is a standard fact there, and theorem 1 follows in one line. I found no paper that writes the line down as a statement about dimension. **In fairness**, the exact area rule, the Lorentz-breaking version and the walk result aren't in anything I opened.

Searches covered positivity and spectral dimension, Bernstein functions and heat kernels, unparticles, Renyi entropy of Levy processes, and 2026 papers on graviton spectral functions. A search that finds nothing doesn't prove a result is new.

## A useful extra

PROVED in one dimension from a published inequality, but not checked by anyone else. Take *any* walk with independent, stationary steps whose position has a density, finite variance and entropy h(s). Then 2 dh/dln s >= 1 at every scale where the slope exists.

*Argument.* Madiman and Barron ([cs/0605047](https://arxiv.org/abs/cs/0605047), eq. 2, opened) show that for n equal independent pieces the entropy power N = e^{2h} obeys N(sum of n) >= (n/(n-1)) N(sum of n-1). So N(s)/s can't fall between two times that are whole multiples of one step. Now take any t < t'. Choose a rational multiple q of t just below t'. Adding an independent step never lowers entropy, so N(t') >= N(q) >= (q/t) N(t). Let q tend to t'.

So a pointwise version of claim 5 is true if dimension is read from entropy and not from the return probability. Remark 14 of the same paper states the version for random vectors, N = e^{2h/d} with finite covariance, and leaves its proof to the reader. The same argument then gives "at least d". I haven't checked whether the finite-variance condition can be dropped.

## What would change my mind

One positive density with a convergent return probability and d_s < d, or a paper before 2026 that states the every-scale bound. The second would turn "holds" into "already known".
