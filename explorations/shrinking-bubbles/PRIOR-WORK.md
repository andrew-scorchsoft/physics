# Who got here first?

Searched 27 December 2026 by one agent. Every paper listed was opened unless it says otherwise.

**Short answer:** we found no earlier empty-space example of a negative-energy bubble that starts out shrinking, and no earlier proof that negative energy rules out a surrounding trapped surface. The ingredients of that proof are all standard.

## What we searched

- **INSPIRE:** everything citing 2507.22120 (1 paper), gr-qc/9403017 (22), hep-th/0308116 (24), hep-th/0003066 (10) and 2501.11642 (0). Title searches for bubbles of nothing, negative energy, Penrose inequality and positive mass with a boundary.
- **arXiv:** eight searches, including "Kaluza-Klein" with "Penrose inequality" (0 papers), "bubble of nothing" with "negative energy" (1 paper: Horowitz and Lu) and all abstracts with "bubble of nothing" (39 returned) or "Kaluza-Klein bubble" (31).
- **Zenodo, GitHub and the web:** four, three and six searches. GitHub had nothing.
- **Couldn't open:** Witten 1982, Brill–Pfister 1989, Brill–Horowitz 1991 and Gibbons–Hawking–Horowitz–Perry 1983. We rely on what the papers below say about them. Brill–Horowitz's data are given in full by Corley and Jacobson.

## The closest papers

| Paper | What it has | What it doesn't |
| --- | --- | --- |
| [Horowitz and Lu, 2507.22120](https://arxiv.org/abs/2507.22120) | The question, Sec. V.B. Says negative-energy bubbles "could not form black holes (which have positive energy)", with no proof or citation | An answer |
| [Corley and Jacobson, gr-qc/9403017](https://arxiv.org/abs/gr-qc/9403017) | Growth for the Brill–Horowitz family. **Raises the question in 1994**: "we do not know whether the result generalizes beyond the particular initial data we have considered" | Anything beyond that family |
| [Sarbach and Lehner, hep-th/0308116](https://arxiv.org/abs/hep-th/0308116) | Negative-energy bubbles that **start out shrinking, with a gauge field**. Three shown, all bounce. In vacuum, they ran only the Brill–Horowitz family | Vacuum examples, a proof |
| [Shinkai and Shiromizu, hep-th/0003066](https://arxiv.org/abs/hep-th/0003066) | Negative-energy vacuum runs, no apparent horizon found, and a suspected naked singularity, which Sarbach and Lehner couldn't reproduce | Theorem 3 would explain the missing horizon |
| [Yoshino, 2501.11642](https://arxiv.org/abs/2501.11642) | A vacuum family with negative mass, some of it with no horizon | First push. See the two notes below |
| [Copsey and Mann, 0803.3801](https://arxiv.org/abs/0803.3801) | The heuristic, for a relative in anti-de Sitter space: collapse to a singularity "seems unlikely", as "negative masses tend to repel each other" | A proof |
| [Dima, Melis and Pani, 2612.13853](https://arxiv.org/abs/2612.13853) | December 2026. Bubble evolutions with a Misner–Sharp mass as a diagnostic. Positive mass | Negative energy, monotonicity |
| [Chamblin and Emparan, hep-th/9607236](https://arxiv.org/abs/hep-th/9607236) | The view we use: bubbles look like naked point singularities in four dimensions | Dynamics, trapped surfaces |
| [Horowitz and Wiseman, 1107.5563](https://arxiv.org/abs/1107.5563) | The review: negative energy needs spinors antiperiodic round the circle | Inner horizons |
| [Dai, math/0308249](https://arxiv.org/abs/math/0308249) and [math-ph/0406006](https://arxiv.org/abs/math-ph/0406006) | Positive mass with extra dimensions. Sec. 5 explains why bubbles escape it | Inner horizons |
| [Galloway and Lee, 2105.11430](https://arxiv.org/abs/2105.11430), [Bray, math/9911173](https://arxiv.org/abs/math/9911173) | Positive mass and Penrose inequality with a horizon boundary, in ordinary flat space | The circle |

## So what do we add?

- **The vacuum counterexample:** we found no earlier example. It answers a question open since 1994.
- **Theorem 3:** the statement is what Horowitz and Lu assert in passing. The tools (Einstein frame, Misner–Sharp mass, scalar field) are KNOWN. We found nobody who put them together for bubbles, but an expert could do it in an afternoon. Call it a short proof of something people believed.
- **"They bounce":** Sarbach and Lehner said it first for charged ones.

## Two notes on 2501.11642

These are our reading of the arXiv version. A fresh referee checked both and agrees, though it had been told what to look for. The journal version hasn't been opened, and the author may accept a weak singularity.

1. **The area plot.** Fig. 5 (right) shows horizon areas above those of a Schwarzschild string. Their own formulas give at most 0.956 of it. The contours match a flipped sign in a₂. Details in `PROOF.md`, Sec. 3.
2. **Those bubbles aren't smooth unless r_B = r_min.** The size of the sphere must have zero slope at the bubble, but there it changes as 1 − r_min²/r². Otherwise the curvature grows as 1/(r−r_B), even with no conical point. We checked two cases with r_B ≠ r_min (curvature 10 times larger each time we moved 10 times closer) and one with r_B = r_min (finite). On the smooth line the energy is M/2, which is positive, as they take M>0. So the negative-mass bubbles in that section are singular, and aren't an earlier example of ours. The referee found that the bubbles in Sec. V look singular too: smoothness there needs S = 4 at every angle, and the plot runs from about 3.5 to 4.7. We'd said that section imposed smoothness, which was FALSE. The strings with no bubble (Sec. III A) and the multi-string data (Sec. IV) aren't affected.
