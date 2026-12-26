# Q0097: does the real part of timelike entanglement entropy obey strong subadditivity?

**Screened 26 December 2026. Verdict: DROP as a research target. The answer is no, and it follows from published formulas in a few lines. Log it as settled.** The argument below is the screener's and no second agent has checked it.

## What the source says

[2507.17847](https://arxiv.org/abs/2507.17847) (v2), Outlook: "the minimization aspect of our construction leads to strong subadditivity of holographic timelike entanglement entropy provided the real part of all involved surfaces is nonzero." It then asks if this holds for "the analytic continuation of entanglement entropy in general quantum field theories".

That is all it says. It gives no inequality, no regions and no proof. The natural reading uses three adjacent parallel intervals or strips a, b, c along one timelike line:

Re S(ab) + Re S(bc) ≥ Re S(abc) + Re S(b)

In a time-translation-invariant state S depends only on the duration T, so this says Re S(T) is concave.

**Continuation (Sec. II).** Keep the flat region's shape fixed and rotate it by an angle θ in the (t, x) plane. Pass θ = π/4 by a small detour into complex θ. In the vacuum this is L → iT, up to complex conjugation. The real part doesn't depend on which way round you go.

## Why it fails

**1. Any four-dimensional conformal theory, vacuum, strip.** This is exact. By scaling, S per unit area = k/ε² − C/L². Ordinary strong subadditivity forces C ≥ 0. Putting L = iT gives k/ε² + **C/T²**. That is convex, so every overlapping pair of timelike strips breaks the inequality if C > 0. The area terms cancel.

- Holographic theories have C > 0. The continued formula is already printed in [2408.15752](https://arxiv.org/abs/2408.15752) (vacuum strip, factor (−i)^d/Δt^(d−2)) and in [2302.11695](https://arxiv.org/abs/2302.11695) (higher-dimensional strip).
- So the source's holographic claim fails too, in the simplest case with one saddle and a non-zero real part. The minimisation can't rescue it, because there is nothing to choose between.
- In general d the finite part goes as cos(πd/2)/T^(d−2). Odd d gives a zero real part (the source's exception). d = 4, 8, … violates. d = 6, 10, … obeys.

**2. Any massive theory in two dimensions.** [2603.20765](https://arxiv.org/abs/2603.20765) (Castro-Alvaredo) has already done the continuation:

S(T) = −(c/3) log(mε) − U − (1/8) Σₐ K₀(2i mₐT) + …

The real part of −K₀(ix)/8 is +(π/16) Y₀(x), a damped oscillation, which can't be concave. Its second derivative first turns positive at 2mT ≈ 3.68. With x = 2mT = 6 and a shift of 1.5, 2S(x) − S(x+1.5) − S(x−1.5) ≈ −0.098. The paper doesn't mention subadditivity. The corrections (frequencies 3m and above) aren't bounded here, so treat this one as strong evidence, not a proof.

## Who got there first

| Paper | What it has |
| --- | --- |
| [2604.11158](https://arxiv.org/abs/2604.11158) | Explicit violations for real parts of timelike intervals in AdS₃-Vaidya. Calls failure "the standard lore". Finds none when imaginary parts cancel. |
| [2512.21327](https://arxiv.org/abs/2512.21327) | States that timelike entropy "does not obey strong subadditivity", with no example. |
| [2503.19342](https://arxiv.org/abs/2503.19342) | A different, real-valued definition. Its first version used the inequality; the authors withdrew that and thank Witten for pointing out it fails because the algebras don't commute. |
| [2106.03118](https://arxiv.org/abs/2106.03118) | Violation for pseudo-entropy of free scalars on a lattice. |
| [2603.20765](https://arxiv.org/abs/2603.20765) | The massive continuation above. |
| [2609.10967](https://arxiv.org/abs/2609.10967), [2612.40867](https://arxiv.org/abs/2612.40867) | Lattice scalar timelike entropies, tested against massive form factors. No mention of subadditivity. |
| [2611.13085](https://arxiv.org/abs/2611.13085) | A different time-direction entropy, for fermions. Explains why the usual proof fails. |

We found no paper that states the four-dimensional strip violation or draws the conclusion from the K₀ formula. Searched 26 December 2026: INSPIRE citations of the source (43), of 2603.20765, 2604.11158 and 2106.03118; arXiv abstracts for subadditivity with timelike, temporal and pseudo; web search.

## Smallest decisive calculation

Point 1, already done above. For completeness, a solver could continue the exact Painlevé V entropy of a free Dirac or scalar field to L = iT and plot the second derivative. That would close point 2 at every mT.

- **Checks:** small mT gives (c/3) log T with imaginary part πc/6 (source, eq. 2). Large mT gives the K₀ form.
- **Traps:** Painlevé solutions can have poles off the real axis, so the path matters. Regions that zig-zag between spacelike and timelike pieces are not flat, so the source's definition doesn't cover them. Entropy densities must share one covariant cutoff.
- **Cost:** hours on one core.

## Would anyone care?

Not much. The expected reason (operators at different times don't commute, so there is no tensor product to prove it with) is already in print. A short correction to one sentence in the source is worth recording, not a round of agents. We saw no evidence for a repaired inequality worth chasing.

**Payoff: 1 out of 5.** Chance of a clean finish: about 95% for the d = 4 argument.
