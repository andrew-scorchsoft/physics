# Q0282 screen: positive energy with light and electron fields

Screened 26 December 2026. **Verdict: drop.** As worded, the answer is a short corollary, and it would tell us little.

## What is open

[2612.03733](https://arxiv.org/abs/2612.03733) (Hafemann, Kontou, Procter) proves E >= |P| for asymptotically flat spin initial data if, for all smooth compactly supported f,

∫ (ρ - |J|) f² ≥ -C0 ||f||²(δ) - C1 ||df||²(δ-1), with δ > 0.

Here ||f||²(δ) = ∫ f² r^(-n-2δ), with r set to 1 in the middle region. Two size conditions also apply:
- Γ = (κ/2)(2 C0 C_P² + C1) x max{(C_K/C_P)², C_aff²} < 1
- κ C0 ||1||²(δ) <= (1 - Γ) λ

κ is the constant in Einstein's equation, C_P a Poincaré constant, and λ measures how far the data are from having a parallel spinor. The Discussion says the examples "only consider a scalar field" and names the Dirac and spin-one inequalities as the next step.

## Why it falls out at once

The paper's quantum example has three steps:
1. It **conjectures** a curved-space quantum energy inequality: ∫ρF² is at least minus a sum of C_i ∫|D_t^i F|².
2. It picks F = g(t) f(x) over a time t0, and pays t0 x sup|∂_t(ρA)| to reach a single slice. A is the area element.
3. It assumes J = 0 and ρ = O(r^(-n-2δ)), which turns the bound into the weighted form with C1 = 0.

Steps 2 and 3 use nothing about the field except the form of the bound. The flat-space bounds for four dimensions are:

| Field | Bound on ∫ρ g² dt | Source |
|---|---|---|
| Massless scalar | -(1/16π²) ∫ g''² | 2612.03733, eq. after "For n=3" |
| Massless Dirac | -(1/12π²) ∫ g''² (also holds with mass) | [gr-qc/0307098](https://arxiv.org/abs/gr-qc/0307098), massless QWEI |
| Maxwell | -(1/8π²) ∫ g''² | ratio 2/3 stated in gr-qc/0307098; derived in [gr-qc/0303106](https://arxiv.org/abs/gr-qc/0303106) |

All have the same form with constants of 1, 4/3 and 2. So if the paper's conjecture is extended to these fields, its theorem holds for them with C0 changed by a factor of at most 2. That is a paragraph.

## A deeper problem

The condition does not test the field. The paper's own remark says that, with C1 = 0, the inequality amounts to a pointwise bound. But **any** continuous ρ - |J| that falls off as r^(-n-2δ) satisfies it, with C0 = sup |(ρ - |J|) r^(n+2δ)|. The assumed fall-off already gives the condition. Only the size of C0 matters.

By dimensions, for a state varying on a length L, κC0L² is about (Planck length/L)² times the number of fields. The theorem then says that small negative energy, spread over scales much larger than the Planck length, does not make the total mass negative. Changing the field type does not change that.

A version for all states with one fixed C0 fails for every such field: energy density at a point has no lower limit in quantum field theory. For the scalar, even spatial averages have none ([gr-qc/0208045](https://arxiv.org/abs/gr-qc/0208045)). We found no electromagnetic or Dirac version of that paper's example.

## What is really missing

| Gap | Known | Status |
|---|---|---|
| Curved-space bound independent of a reference state | Scalar: [gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056). Massive Dirac: [0705.2203](https://arxiv.org/abs/0705.2203) | Not in the simple form conjectured |
| Curved Dirac, explicit | [gr-qc/0604106](https://arxiv.org/abs/gr-qc/0604106) | Known |
| Curved Maxwell | gr-qc/0303106, relative to a reference state, for compact Cauchy surfaces with trivial first homology | Asymptotically flat case not covered there |
| Data with J not zero | Needs a bound on ρ - abs(J), which is not linear in the state | Not treated |
| Existence of self-consistent states with the needed fall-off | Assumed in 2612.03733 | Open |

The last three are real problems. The first two of those are technical and would interest a few specialists. The last is the one that matters, and it is far too large for a session.

## Literature search

INSPIRE shows no papers citing 2612.03733. We also checked the four papers citing its companion [2504.19794](https://arxiv.org/abs/2504.19794), and those citing the Maxwell and Dirac inequalities. None has a positive mass theorem for these fields. A web search found none either.

## If someone wants it anyway

A better question: "Is there a quantum inequality for ρ - |J|, over a small spacetime volume, for free Maxwell or Dirac fields in flat space?" A solver would fix a smooth unit vector field e(x) and bound the averaged energy flux T(n, n+e). That is a sum of squares for classical Maxwell fields. The hard part is that e depends on the state, so the bound must be uniform in e. Check: setting e = 0 must return the table above.

**Chance of a clean finish:** 90% for the corollary, perhaps 30% for the better question. **Payoff:** 1 for the corollary, 2 for the better question.
