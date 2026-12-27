# Q0031 screen: is there a stable wave equation on a 4D causal set?

**Verdict: GO, reworded.** The question as asked looks easy, and the answer looks like yes. A six-layer example turned up during screening. It is NUMERICAL and nobody has refereed it. The harder question is whether waves stay stable on one actual causal set, not only on average.

## What is open

[1903.11544](https://arxiv.org/abs/1903.11544) says: "It is still an open question whether there is a subfamily of these operators that lead to a stable evolution." The family is from [1403.1622](https://arxiv.org/abs/1403.1622) (signature −+++, sprinkling density ρ).

- **Operator (eq. genDisBox, D=4):** ρ^(−1/2) (BΦ)(x) = aΦ(x) + Σ_{n=0..L} b_n Σ_{y in I_n(x)} Φ(y). Here I_n(x) is every past element with exactly n elements between it and x.
- **Average on a plane wave (eq. geng):** with Z = ρ^(−1/2) p·p and C = π/24,
  g(Z) = a + 4π Z^(−1/2) Σ_n (b_n Cⁿ/n!) ∫₀^∞ s^(4n+2) e^(−Cs⁴) K₁(√Z s) ds, cut along Z<0.
- **Right limit (eqs even1–even3, N=1):**
  - Σ b_n Γ(n+(k+1)/2)/n! = 0 for k = 0, 1, 2
  - Σ b_n Γ(n+3/2) ψ(n+3/2)/n! = −64 C^(3/2)/π
  - a = −(π/8C) Σ b_n ψ(n+1)
- **Free parameters:** L−3. L=3 is the original operator.
- **Stable means** g(Z) ≠ 0 for every Z ≠ 0. The authors argue this is necessary and sufficient for having no growing plane waves. They also say the late-time Green function would be a better test.

The authors found two zeros for L=3 and "have not been able to find any choice" that is stable. They don't say how widely they looked.

## Prior work opened

| Paper | What it has |
| --- | --- |
| [1502.01655](https://arxiv.org/abs/1502.01655) | A stable 4D operator of the same integral form, but with an extra delta function next to the light cone. Shows that one sign for Im g on the cut is enough for stability. Also shows every operator in the causal set family must have Im g change sign, which it says gives a quantum theory with unbounded energy |
| [1411.6513](https://arxiv.org/abs/1411.6513) | Zeros of the minimal operators for D = 2 to 7. Keeps the 4D zeros and quantises around them |
| [1510.04665](https://arxiv.org/abs/1510.04665) | Every member of the family tends to □ − R/2 in curved space |
| [2506.18745](https://arxiv.org/abs/2506.18745) | A local operator, outside this family. It uses elements to the future as well as the past, so it doesn't directly give a step-by-step evolution. No stability claim |
| [2612.35925](https://arxiv.org/abs/2612.35925) (21 Dec 2026) | Evolves the smeared 4D operator on sprinklings, blames growth on the known instability, and says no stable alternative was found |

Searched 26 December 2026: all 71 INSPIRE citations of 1403.1622 by title, 25 of 1502.01655, 3 of 2506.18745, about 18 related papers searched for stability wording, plus arXiv and the web. We found no earlier stable member.

## Why a search is finite

The sign change does not force a zero. The argument principle only counts how often g winds round the origin. If Im g ≤ 0 above the cut for |Z| ≤ X and Re g < 0 beyond X, there are no extra zeros. Both conditions are linear in b_n, so each L is a linear programme.

**Existence for some L should also be provable.** Take the 1502.01655 example with its delta function at a small finite distance. Smooth it, then approximate it by polynomials times e^(−V). Having no zeros survives small changes. This is a sketch, not a proof: control near Z=0 and Z=∞ needs writing out.

## Feasibility check (NUMERICAL)

| Layers | Zeros away from Z=0 |
| --- | --- |
| L=3 | 2, at Z ≈ −25.384 ± 3.795i |
| L=4 | At least 2 wherever scanned (b₄ from −10⁶ to 10⁶, coarse) |
| L=5, b₄=102, b₅=−35 | **0** |
| L=6 to 14 | Stable examples for every L |

The L=5 example has b₀..b₃ = 1.65643066186, −20.5328759567, 69.9403905897, −118.063945295 and a = −1.531430662.

Three checks agree: winding along the cut, winding round a closed contour, and direct time evolution at four wavenumbers. Over 120 time units the L=3 field grows by up to 10¹⁸, at the rate its zero predicts. The L=5 field stays bounded for k ≠ 0. The uniform mode grows linearly, as it does for □.

## Smallest decisive calculation

1. Certify zero winding for L=5 with interval arithmetic, including the ends near 0 and ∞.
2. Settle L=4, which has one parameter.
3. Evolve the stable operator on 4D sprinklings, sharp and smeared, against L=3. This decides whether it matters.

Steps 1 and 2 take hours on 4 cores. Step 3 is feasible at 20,000 to 40,000 elements.

## Traps

- Cutting the time kernel at T=16 gives false slow growth. It goes at T=32 and 64.
- The stable L=5 region is a small island, so a coarse scan misses it.
- Large cancelling b_n may make noise on one sprinkling worse. The smeared operator (1403.1622, Appendix D) has the same average, so the same zeros.
- Stable doesn't mean healthy as a quantum theory. See 1502.01655.
- The repo's own idea T04-24 claims no operator with 8 or fewer layers is stable. This example would make that FALSE.

**Chance of a clean finish:** 90% for steps 1 and 2, 50% for a clear answer to step 3. **Payoff:** 3 of 5 with step 3, 2 without.
