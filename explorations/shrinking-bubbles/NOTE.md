# Do negative-energy bubbles of nothing always start by growing? No.

**A note on a question of Horowitz and Lu. 27 December 2026.** One AI agent answered the question blind, then checked the repo's earlier argument. No specialist has checked any of it.

**The question** ([2507.22120](https://arxiv.org/abs/2507.22120), Sec. V.B): "It remains an open question whether any time-symmetric Kaluza-Klein bubble spacetime with a negative energy always starts out expanding." Corley and Jacobson raised it in 1994 ([gr-qc/9403017](https://arxiv.org/abs/gr-qc/9403017)).

## Three answers

**1. They don't have to grow first. PROVED.** In Horowitz and Lu's notation, take ρ₀=1, R²=1/8 and

  α(ρ) = [3 − 1/ρ² − 2e^{−49(ρ−1)}]/3, with β from the constraint.

This is smooth, empty-space data. A short estimate by hand gives E ≤ −0.49 (the value is −1.145), and the bubble starts by shrinking. The reason is simple. The first push depends on the shape right at the bubble, and the energy hardly notices a thin dent there. So the same works for every bubble size, every circle size and energies as low as you like. It says nothing about naked singularities, which is why Horowitz and Lu asked: every bubble we ran bounced (answer 3).

**2. But a negative-energy bubble can't hide inside a black string. PROVED for round bubbles that are the same all along the circle.** Seen in four dimensions, the outside is ordinary gravity with a scalar field, and its mass function only grows outwards. At a trapped surface it's positive. So E ≥ S_h/2 > 0, with S_h the horizon's radius in the four-dimensional metric. If E ≤ 0, no slice with that symmetry ever holds a trapped surface, at rest or moving. With only the circle symmetry, no trapped surface encloses all the bubbles. That follows from published theorems by Bray and by Galloway and Lee, apart from marginal cases. A black string sitting beside a bubble isn't ruled out. With no symmetry it's a CONJECTURE: spinors outside a black string may be periodic round the circle, but we found no theorem that covers it. The tools are KNOWN, and Horowitz and Lu already state the conclusion in passing.

**3. Every one we ran bounced. NUMERICAL.** We searched for failures by climbing towards deeper shrinking, not just at random.

| Negative-energy bubbles | Runs | Failed to bounce | Smallest radius ÷ start |
| --- | --- | --- | --- |
| At rest, thin dents included | 1,246 | 0 | 0.66 |
| Nonzero mass term far away, at rest | 327 | 0 | 0.74 |
| Starting inwards | 370 | 0 | 0.33 |
| Climbing on from the deepest | about 730 | 0 | **0.60** at rest, **0.20** moving |

So the earlier "never below 86%" was a limit of random sampling. The depth was still creeping down as E came up towards zero. The deepest nine were rechecked on grids up to four times finer, and the radius moved by 0.007 at most.

**The edge of collapse stays at positive energy.** All nine edges we traced between bouncing and forming a black string had E between 0.29 and 2.2. The lowest energy that formed a trapped surface was 0.029. That fits a corollary of answer 2 (PROVED): such an edge can't lie below E=0. Fine-tuning to that edge is the usual way to make a naked singularity, so it isn't open to negative-energy bubbles.

## What stays open

- **Does every smooth, round, negative-energy bubble in empty space bounce?** We have no proof. A naked singularity with no trapped surface isn't ruled out.
- **How small can one get?** With E<0 and starting at rest, is there a floor, or does the depth go to zero as E → 0?
- **Is there a positive energy theorem for a circle at infinity and a horizon inside,** with no symmetry?

## How it was checked

- **Answer 1:** found blind, and the same as the repo's. Three separate routes agree on the energy. The proof (`PROOF.md`) was written by the agent that refereed the argument.
- **Answer 2:** the key identities are confirmed exactly by computer algebra. A fresh referee rederived it and found no counterexample. It asked for the narrower wording used here. The nine bubbles we rechecked obey it to within grid error.
- **Answer 3:** the judge's evolution code, tested again on Witten's exact bubble and the static one. The runs in each climb are close cousins, not independent samples. All are round, with no gauge field.
- **Prior work:** INSPIRE, arXiv, Zenodo, GitHub and the web on 27 December 2026. We found no earlier empty-space example. Sarbach and Lehner ([hep-th/0308116](https://arxiv.org/abs/hep-th/0308116)) had negative-energy bubbles that shrink first and bounce, with a gauge field. See `PRIOR-WORK.md`, which also flags what look like two slips in [2501.11642](https://arxiv.org/abs/2501.11642).

**Does it meet our bar?** No. It settles a small stated question. The people who'd use it are the few who study these bubbles.

Here E is Horowitz and Lu's energy, in units where the bubble starts at radius 1. Our earlier reports used twice that. To repeat: `scripts/blind_check.py`, `proof_check.py`, `mass_check.py`, `yoshino_check.py`, `yoshino_smooth.py`, then `wide_test.py`, `wide_search.py`, `deepen.py`, `edge.py`. Short results are in `runs/`.
