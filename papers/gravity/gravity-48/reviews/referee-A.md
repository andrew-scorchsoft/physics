> **Version 4 qualification.** This historical review uses a conserved massive current. The [independent check](../regge-audit/) confirms the leading powers and ranks, but shows why the attribution in point 4 and the finite-energy interpretation need qualification.

# Referee A: is the claim in arXiv:2311.00022 wrong, or only different in scope?

30 December 2026. An AI agent, working from the paper's LaTeX, notebook and JHEP text. I reached the verdict before reading Gravity 48. No specialist has checked it.

## Verdict: error

The statement "the scattering amplitude grows strictly faster than s² in any such theory" is false within the paper's own assumptions. Confidence: about 98% that it fails, about 95% that the sign of p₄ is why.

## What the paper assumes

- Tree level, flat space, d = 4. One massive spin-2 particle, a massless graviton, and optional spin 0 and 1. Z₂ is neither required nor excluded; parity-odd couplings are allowed.
- Minimal coupling, 2g₁ = g₂ = 2g₃ ≠ 0. All other cubic couplings are free and may vanish.
- Contact terms with any finite number of derivatives.
- Fixed t < 0, not fixed angle, for every polarisation: no s³ or higher power.

## Evidence

**1. A counterexample (NUMERICAL).** `refA_bigravity.py` expands the Hassan–Rosen action directly, using no published amplitude. At β₁ = β₃ all 625 amplitudes stay within s² at fixed t:

| Case | Largest amplitude ÷ s², at s/m² = 400, 1,600, 6,400 |
|---|---|
| β₂ = 0.7β₁, equal Planck masses | 2.591, 2.614, 2.620 |
| β₂ = 0, M_f² = 2M_g² | 0.837, 0.845, 0.847 |
| Control: β₃ = 0 | 3.1, 12.5, 50.0 (grows as s³) |

This is t = −0.7m²; t = −2.3m² and the helicity basis agree. `refA_link.py` checks that the example fits the assumptions. Its graviton vertex has g₁:g₂:g₃ = 1:2:1 with g₄ = g₅ = 0, and with equal Planck masses its massive cubic vertex vanishes. Its contact terms have at most two derivatives, so it also contradicts the paper's "maximally natural" case.

**2. The sign.** The paper's appendix defines A₅, A₆, A₇ as ε₁, ε₂, ε₃ dotted into p₄. The notebook's swap rules, such as `A₃ → −A₃−A₇` for 1↔2, need p₁+p₂+p₃+p₄ = 0. The notebook then inserts `p4a = (e, p sinθ₄, 0, p cosθ₄)`, the outgoing momentum, with no minus sign. Its exchange diagrams do use −p₄ where needed, so this affects only the contact terms.

**3. The ranks (NUMERICAL).** In `refA_rank.py` I retyped the rules and got 201 structures, as the paper says. With p₄ incoming the rank is 97, the paper's own number. With the notebook's p₄ it is 197. The two spaces share only 14 dimensions. The counterexample's contact part lies in the correct space to 10⁻¹⁵ and misses the notebook's by 2–5%, whatever the exchange normalisation.

**4. It changes the answer.** `refA_cause.py` solves the growth conditions with contact terms of at most two derivatives. With p₄ incoming, minimal coupling is allowed and a₂ is free, so it can be zero. With the notebook's sign, minimal coupling forces a₂² = −4g₁² in the notebook's normalisation. The notebook prints exactly that: g₂ = g₃ = 2g₁, a₂ = ±2i g₁, a₃ = ±4i g₁. The paper drops it because couplings must be real.

## Is there a reading that saves it?

None found. The paper rules out a fixed-angle reading. Strong coupling is no way out: for m ≪ M_Planck the window m ≪ √s ≪ Λ₃ exists.

Fair replies from the authors:

- The conclusion that a lone massive spin-2 particle is in the Swampland may still be true for other reasons.
- The example is special. Other couplings we tried grow faster than s².
- We haven't rerun the Mathematica, so a different version could lie behind the paper. The matching printout makes that unlikely.

## Gravity 48 should add

One of the authors has already flagged a tension in public. A footnote in [2405.10100](https://arxiv.org/abs/2405.10100), by J. Quirant alone, says the conclusion is "in tension" with Chowdhury and others (2311.17015) on massive gravity, and that this "deserves further clarification". Cite that, and credit Chowdhury and others for the first sign of trouble.

## Wording we may fairly use

> Kundu, Palti and Quirant state that the amplitude grows strictly faster than s² in any such theory. We find a counterexample within their stated assumptions: bimetric gravity at β₁ = β₃. Two separate codes find no growth beyond s² at fixed t in any of the 625 amplitudes. The difference appears to come from a sign in the ancillary notebook: its contact terms use the outgoing p₄ in rules written for incoming momenta. In our port, fixing it changes the rank from 197 to 97, the number the paper gives, and allows minimal coupling with real couplings. We haven't rerun the original Mathematica or redone the general classification. Their physical conclusion may still hold. A tension with massive gravity results was already noted in 2405.10100.

Keep "appears to". Don't say the Swampland conjecture is refuted, the whole paper is wrong, or that the corrected theorem is known.
