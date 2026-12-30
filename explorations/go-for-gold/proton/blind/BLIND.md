# Can gauge-boson nucleon decay be hidden? Blind derivation

Scripts are in `scripts/`. No specialist has checked this.

**Notation.** a, d₁ᶜ, d₂ᶜ, eᶜ_α are the gauge-basis flavour vectors of the light singlet mass states (a = first column of U_C). u, d_i, e_α, ν_l are those of the doublets. r = k₁²/k₂² = (M_X'/M_X)².

## 1. Operators (PROVED; checked with explicit 16×16 SO(10) generators, `so10_sign.py`)

In 4-2-2 language both bosons sit in (6,2,2), so the operator is ε_ABCD ε_αβ ε_ab (Fᶜ†ᴬᵃ σ̄ Fᴮᵅ)(Fᶜ†ᶜᵇ σ̄ Fᴰᵝ). After Fierzing to a common form:

- c(e_α,dᶜ_β) = k₁²⟨a,u⟩⟨dᶜ_β,e_α⟩ **+** k₂²⟨dᶜ_β,u⟩⟨a,e_α⟩
- c(eᶜ_α,d_β) = k₁²[⟨a,u⟩⟨eᶜ_α,d_β⟩ + ⟨a,d_β⟩⟨eᶜ_α,u⟩]
- c(ν_l,d_α,dᶜ_β) = k₁²⟨a,d_α⟩⟨dᶜ_β,ν_l⟩ **+** k₂²⟨dᶜ_β,d_α⟩⟨a,ν_l⟩

The relative sign is +1, for every colour assignment, and no field rephasing can change it. This agrees with hep-ph/0403286, hep-ph/0410198 and 1612.09178. The first two use k = g/M, the third g/(√2M). The third looks right for current-current operators; the difference is a factor 4 in rate.

## 2. Amplitudes

Lattice |W₀| in GeV² (2111.01608, continuum, RL type; parity gives LR):

- p→π⁰ℓ, ηℓ and n→π⁻ℓ: c(e,dᶜ) and c(eᶜ,d), added in quadrature. W(π⁰) = 0.112.
- p→K⁰ℓ: the same with s. W = 0.085.
- p→π⁺ν, n→π⁰ν, n→ην: c(ν,d,dᶜ). W(π⁺) = 0.159.
- p→K⁺ν: 0.040 c(ν,d,sᶜ) + 0.109 c(ν,s,dᶜ).
- n→K⁰ν: 0.044 c(ν,d,sᶜ) − 0.109 c(ν,s,dᶜ).

The relative signs match leading-order chiral perturbation theory. The muon-mass term W₁ mixes chiralities but does not move zeros where both coefficients vanish.

## 3. Zeros

**(a) X only: no exact zero, for proton or neutron (KNOWN; re-proved).** K⁺ν = 0 forces a = d₃, so |⟨a,u⟩| = |V_ub| ≠ 0. Then e₁,e₂ would both have to be orthogonal to d₁ᶜ,d₂ᶜ, which is impossible in three dimensions.

**(b) X' only: everything can vanish (KNOWN, hep-ph/0409190).** ⟨d₁ᶜ,d₁⟩ = ⟨d₁ᶜ,d₂⟩ = ⟨d₂ᶜ,d₁⟩ = 0 and a = e₃.

**(c) Both.**

*All proton two-body channels can vanish exactly (PROVED).* Necessary and sufficient, up to phases:

- a ⊥ u, d₁. This fixes a, with |⟨a,d₂⟩| = |V_ub|/√(|V_us|²+|V_ub|²) = 0.0166.
- d₁ᶜ = a and eᶜ₃ = u.
- e₃ = a (or d₃ᶜ = u).
- |⟨d₂ᶜ,d₁⟩| = (0.109/0.040)(1+r)(0.0166), with the phase fixed by p→K⁺ν = 0.

The last condition needs r ≤ 21, i.e. M_X' ≤ 4.6 M_X. Explicit matrices (`hide.py`; |U_C†U| etc. printed) give every proton amplitude below 10⁻¹⁷ with the CKM exact; the PMNS matrix stays free. For r = 1, |D_C†D| has first row (0, 0.017, 1.000) and second row (0.091, 0.996, 0.017).

*Why it must be so.* The plus sign means p→π⁺ν = 0 requires ⟨a,d₁⟩ = ⟨d₁ᶜ,d₁⟩ = 0. The four charged-lepton channels require ⟨a,u⟩ = 0. Together with p→K⁺ν = 0 these force d₁ᶜ ∥ a.

*All nucleon channels cannot vanish exactly (PROVED).* K⁺ν and K⁰ν together need c(ν,d,sᶜ) = c(ν,s,dᶜ) = 0, hence a = d₃, which conflicts with the charged channels because V_ub ≠ 0.

*But they can nearly vanish.* Take a = d₃+εd₂ and d₁ᶜ = d₃−rεd₂, with |ε| = |V_ub/V_us|. Everything is then exactly zero except c(ν,s,dᶜ) = k₁²(1+r)|ε|², or 5.5×10⁻⁴k₁² at r = 1. Here the X and X' terms do cancel, to leading order. The numerical optimum over all channels is 1.9×10⁻⁵ GeV² in combined amplitude (NUMERICAL), against 3.3×10⁻⁴ for X alone and 0.25 generically.

**Minimal sets that cannot all vanish** (PROVED; `minimal2.py` agrees):

- (c), r ≲ 21: unique set {p→π⁰e, π⁰μ, K⁰e, K⁰μ, K⁺ν; n→K⁰ν}. π⁰ℓ may be replaced by ηℓ or n→π⁻ℓ. Pion-neutrino channels are not needed.
- (a): {the four charged channels} plus either p→K⁺ν or n→K⁰ν.
- (b): none.

## 4. Yukawa sectors

**10+126bar (symmetric).** F_C = F up to phases, so |⟨a,u⟩| = 1 and hiding is impossible (PROVED). Fixed by CKM and r:

- Σ|c(ν,d,dᶜ)|² = k₁⁴|V_ud|² + k₂⁴ + 2k₁²k₂²|V_ud|².
- Γ(p→K⁺ν)/Γ(p→π⁺ν) = 0.012 at r = 1, rising to 0.048 for X alone.
- Γ(n→K⁰ν)/Γ(p→π⁺ν) = 0.014 at r = 1, rising to 0.056.

Charged-lepton ratios are not fixed without a fit.

**10+126bar+120 (NUMERICAL, `cont.py`).** I fitted 17 approximate GUT-scale masses and mixings, with type I+II seesaw. Few points were found, all finely tuned:

- r = 1: χ² = 1.0 with every proton amplitude below 8×10⁻⁴ GeV² (generic about 0.1), but n→K⁰ν at 0.039. Units are k₁²+k₂².
- M_X'/M_X = 48: χ² = 0.007, all seven channels at a few ×10⁻⁴.

Pushing towards the exact zero drove χ² up to thousands. So realistic fits can approach the proton hiding point; I did not reach it. The all-nucleon near-zero at r = 1 was not reached either (χ² = 747). Seesaw scale, perturbativity, running and scalar-triplet exchange were not checked.

## 5. What survives

At the exact proton zero, all light-quark operators with e or μ vanish, as does c(ν,d,dᶜ). So ρ, ω, K*ℓ, ππℓ, Kπℓ and ℓγ vanish at tree level too. The strange-neutrino operator survives, because p→K⁺ν is zero only through a hadronic cancellation. Limits are PDG 2026, with M_X = M_X' = M, α = 1/40, renormalisation factor 2.5:

| Mode | Limit (yr) | Implied |
|---|---|---|
| n→νK⁰ | 7.8×10³² | τ = 1.2×10³⁹(M/10¹⁶)⁴ yr, so M > 2.8×10¹⁴ GeV |
| p→νK*⁺ / n→νK*⁰ | 5.1 / 7.8×10³¹ | a few % of n→νK⁰, phase space only |
| p→νKπ | none listed | about 1% of n→νK⁰ (contact estimate), so ≳6×10³⁴ yr |

The generic limit from p→π⁰e is 4.5×10¹⁵ GeV, so hiding lowers the reach on M about 16-fold. At the analytic near-zero, p→K⁺ν gives M > 4×10¹³ GeV.

Top–W loops should regenerate light operators at roughly 10⁻⁵–10⁻⁴ (estimate only). That is comparable with the near-zero, so its floor needs a loop calculation. The single p→K⁺ν condition can be retuned.

## 6. The published bound

hep-ph/0410198 gives τ_p ≤ 1.5×10³⁹(M_X/10¹⁶)⁴/α² yr (α_H = 0.003): "These bounds are applicable to any GUT regardless whether the scenario is supersymmetric or not." It minimises the two contributions "independently", so misses interference. 2306.02401 repeats "an upper bound on the proton lifetime for any GUT with or without SUSY", with 6.0×10³⁹.

Our result **contradicts it as an any-GUT bound**. It stands for X alone, up to the factor 4. With both bosons the proton two-body width can be exactly zero. A finite bound on the inclusive nucleon rate still exists, but is far weaker.

## Prior work (searched 30 December 2026)

INSPIRE (including papers citing the three main ones), OpenAlex and Zenodo: we found no earlier exact proton zero with both bosons, and no minimal channel list. But:

- 1612.09178 already saw interference push SO(10) lifetimes about 10³ above SU(5) numerically. It gave no exact zero.
- Nandi, Stern and Sudarshan (1982) treat "an arbitrary gauge group". It is paywalled and we could not read it; **it may contain part of this**.
- Barr (1307.5770) suppresses the decay with extra fermions.
