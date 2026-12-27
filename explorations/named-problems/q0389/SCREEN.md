# Q0389: can every state be made by a local operator at null infinity?

**Screened 26 December 2026. Verdict: DROP as worded. The answer is no for the free massless field, and most of the disproof was published this autumn.** There is a small leftover question at the end. The argument below is the screener's and no second agent has checked it.

## What the source says

[2311.09869](https://arxiv.org/abs/2311.09869), Sec. 2, defines boundary states ψ(u, x) = ∫dω ω^(Δ−1) e^(iωu) |ω, x⟩ and fields with φ(u, x)|0⟩ = ψ(u, x). That is its "state-operator correspondence", and it covers **one-particle states only**. The footnote adds: "we do not claim that any state can be represented by a local operator insertion on 𝓘. Proving or disproving this constitutes an open problem of prime importance."

The fields are finite-component. The symmetries fixing a boundary point (rotations J, boosts B, D, K, Kᵢ) act on φ(0) by finite matrices. B and K are translations in disguise: P̃₀ = (H+K)/√2, P̃ᵢ = −√2 Bᵢ. The source notes that the mass operator P² vanishes on these fields.

The review [2602.02644](https://arxiv.org/abs/2602.02644) (v2, September 2026) still calls this "an important open question".

## Is it well posed?

Only once "made by" is defined.

- **At one point, exactly.** φ(0)|0⟩ has a delta function in direction. It is never normalisable, and neither are its descendants, which are derivatives of that delta function. Time evolution doesn't smear directions. In an ordinary CFT, moving the operator into imaginary time cures this. Here nothing does.
- **Smeared over the boundary.** This is the fair test, and the one below.
- **As a formal expansion.** Taylor-expanding a two-particle wave function about one direction uses operators such as :Φ∂ⁿΦ:(0). This works against analytic wave functions, but it's just Taylor's theorem and those operators don't create normalisable states even when smeared (their norm contains δ²(0)). This is where ultralocality bites.

## Why the answer is no

Two massless particles in different directions have P² = −2ω₁ω₂|x₁₂|² (normalisation aside), so they are massive as a pair. In a finite-component field, K acts nilpotently at the point: Kⁿφ(0)|0⟩ = 0. But K = q·P for a null vector q, and q·P never vanishes on a massive momentum. So φ(0)|0⟩ has no part at all in any massive sector, even as a distribution. Smearing and translating don't help. The normalisable states with P² = 0 in the free theory are just the vacuum and one-particle states, so **every genuine multiparticle state is missed**.

## Who got there first

| Paper | What it has |
| --- | --- |
| [2612.35730](https://arxiv.org/abs/2612.35730) (v2, 23 December 2026) | Theorem: if a celestial principal-series primary has vacuum two-point functions that are local along null generators, and energies are positive, it creates only null momenta. Its abstract says an expansion in these misses "the entire two-particle sector of a free massless scalar field". Leaves larger Carrollian representations open. We haven't checked the proof. |
| [2611.28780](https://arxiv.org/abs/2611.28780) | Non-zero mass needs infinitely many primary states, under its primary conditions. |
| [2607.28400](https://arxiv.org/abs/2607.28400), [2608.11945](https://arxiv.org/abs/2608.11945) | Larger Carrollian representations with non-zero mass, and a dictionary for massive one-particle states. |
| [2501.00462](https://arxiv.org/abs/2501.00462) | Names the tension: pairs have mass, but operators at one boundary point give P² = 0. Moves to the celestial basis instead. |
| [2503.15607](https://arxiv.org/abs/2503.15607) | Says the OPE needs massive operators. Offers a finite "two-particle multiplet" (φ, ψ) with [C₂, ψ] = 2(1+2β)∂ᵤ²φ. |
| [2406.17451](https://arxiv.org/abs/2406.17451) | Correspondence fails in particular Carrollian scalar models: no map takes a time slice to a point. |
| [2512.05072](https://arxiv.org/abs/2512.05072) | Bulk interactions force a non-local boundary theory. A separate obstruction. |

Searched 26 December 2026: INSPIRE citations of the source (76), of 2503.15607, 2501.00462 and 2105.00331; arXiv abstracts for state-operator with Carrollian, celestial, BMS and null infinity; web search. We found no paper answering the footnote by name.

## What's left

A short note could join these up: *no Carrollian field with finitely many components, including indecomposable multiplets, creates any state in a massive Poincaré sector.*

One consequence we didn't find stated: the two-particle multiplet of 2503.15607 obeys C₂²ψ = 0. In a positive Hilbert space P² is self-adjoint, so any normalisable ψ(f)|0⟩ has P² = 0. So it can't make the massive pair states its authors hoped it might.

- **Smallest calculation:** show K is nilpotent, then project onto P² > 0. No computer needed. K shifts the D weight, so finite matrices are enough. But ψ above mixes with a descendant ([K, ψ] = Hφ), so that case needs its own line (K²ψ = 0).
- **Checks:** the source's field transformations and its P² = 0; the C₂ formula in 2503.15607; the pair mass in 2501.00462.
- **Traps:** infinite-component fields escape. Smeared composites aren't Hilbert-space states, so don't assume they are. Signs of P² differ between papers.

## Would anyone care?

A few specialists. They already expect massive sectors to need something bigger, and are building it. "Which larger operator set is complete?" is the live question, but it isn't finite and several groups are on it.

**Payoff: 2 out of 5** for the note, 1 for repeating the headline. Chance of a clean finish: about 85% for the note. Risk of being scooped or called obvious: high.
