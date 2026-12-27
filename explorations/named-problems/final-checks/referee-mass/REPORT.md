# Referee report on MASS-PROOF.md (Theorems 1 to 6)

Referee: an AI agent, working cold from MASS-PROOF.md and GROWTH-PROOF.md only. No specialist has checked this report or the proofs. My repairs below are my own and nobody has refereed them.

Bottom line: I could not break the main results (Theorems 1 to 5 and the blow-up half of 6). I found **one false or misleading statement that touches the headline** (fault 1: in 4D, at fixed density, the average of the mass-inserted link propagator is not the massive average for all time, and itself grows), one false aside in Proposition C (fault 2), and several statements that need a missing condition. The 2D headline can be made exact, with a closed formula for the growth rate.

## Verdicts

| Part | Verdict | Why |
|---|---|---|
| "Averages are always fine" | SURVIVES WITH CHANGE | True as an identity. The gloss "it is the massive average" fails in 4D at fixed density (fault 1) |
| T1 count kernels | SURVIVES | Shorter bound available (repair 8). It grows at every large τ, not only along a sequence |
| T1 remark on sums | SURVIVES | D_A is linear; the average of the sum must not vanish identically |
| T2 entire case | SURVIVES | |
| T2 singular case | SURVIVES WITH CHANGE | Every step checked. Conclusion is a lim sup only, and needs R > 0 stated (faults 3, 4) |
| T3 | SURVIVES WITH CHANGE | Must exclude λf(0) = 1, which is a second bad value (fault 5) |
| T3 examples | SURVIVES | 1.1229ρ correct; eq. 46 of 2604.24812 is as quoted |
| T4 | SURVIVES WITH CHANGE | Needs R > 0 in the last sentence (fault 4) |
| T5(a) | SURVIVES WITH CHANGE | J must be a fixed source, K strictly retarded (fault 7) |
| T5(b) | SURVIVES WITH CHANGE | Time-dependent V, notation and finiteness wording (fault 7). In 2D it is empty for static V |
| T5(b) 4D numbers | SURVIVES | √2/(4πr), 0.005171, 1.8463 and 0.147 reproduced |
| T5(c) | NOT PROVED AS WRITTEN | The mean-square equation is right. "Exactly when" is asserted. Proof in repair 6 |
| T6 blow-up | SURVIVES | |
| T6 cure | SURVIVES WITH CHANGE | "Bounded in x" needs sup of KJ finite (fault 7) |
| Prop. C, no growth | SURVIVES | |
| Prop. C, last remark | BROKEN | k(0) ≠ 0 does not make K invertible (fault 2) |
| Headline, 2D | SURVIVES | Exact. Clean statement and proof below |
| Headline, 4D | NOT PROVED AS WRITTEN | "Same average" only approximate, and only for τ well below ℓ⁻²m⁻³ |

## Faults, most serious first

**1. In 4D the average of the inserted-mass field goes wrong by itself.** Take K = c√ρ L, c = 1/(2π√6), density 1. The transform of the average of K(1+m²K)⁻¹ is cL̄/(1+m²cL̄), with

cL̄(p) = 4πc ∫τ³ [K₁(pτ)/(pτ)] e^{−πτ⁴/24} dτ = 1/p² + 12c ln p + const + o(1) as p → 0,

because K₁(z)/z = 1/z² + ½ln z + …, ∫τe^{−πτ⁴/24}dτ = ½√6 and ∫τ³e^{−πτ⁴/24}dτ = 6/π. So 1 + m²cL̄ = 0 near p = ±im gives (Rouché, m → 0)

**Re p = 3πc m³ (1+o(1)) = (3/(2√6)) m³ ≈ 0.612 m³ℓ² > 0.**

A pole at Re p > 0 means the average cannot be bounded by e^{στ} with σ < Re p. So the average field grows exponentially, at any fixed density, for small m. Two methods agree (avg4d.py): roots 0.01774, 0.0762, 0.3321 for mℓ = 0.3, 0.5, 1, and time-stepping the averaged zero-momentum mode gives 0.01774, 0.0762, 0.3321. I proved it for small mℓ only.

What it changes: Johnston's statement ([0806.3083](https://arxiv.org/abs/0806.3083)) is a ρ → ∞ limit and is fine. But "averages are always fine" and "same average, different noise" are not true at fixed ρ for all τ in 4D. *Repair:* say "E G_V is exactly the repeated insertion of E K. If E K is exactly the massless propagator (2D, K = ½) it is exactly the massive one. For 4D links this holds only as ρ → ∞ at fixed τ. At fixed ρ the average itself grows, at about 0.61 m³ℓ² for small mℓ, so the two averages agree only for τ ≪ 1/(m³ℓ²), up to a logarithm."

**2. Proposition C, last remark, is false as worded.** "If k(0) ≠ 0 or a diagonal is added, φ also obeys K⁻¹φ = J." With no diagonal, K is strictly triangular, so nilpotent, and has no inverse. Example: two unrelated elements above one element always have equal φ = k(0)J. *Repair:* "If a non-zero diagonal is added …". The rest then holds: if the weights obeyed (H) and (N), Theorem A would make the mean square of K grow, but it is bounded.

**3. "Grows exponentially" has two meanings.** T1 gives a lower bound for every large τ. T2 (singular case), T3 and T4 give only lim sup ln E|F(U)|²/τ > 0, along a sequence. Say so in each statement and in the abstract. "Safe" (entire f) likewise means slower than every exponential, not bounded.

**4. T2 and T4 need R > 0.** Finite sums make F(U) meaningful even for R = 0, and T2 says nothing there. T4's last sentence should read "any function of L with a positive radius of convergence". T3 is unaffected.

**5. T3: λ = 1/f(0) is another excluded value.** If f(0) ≠ 0, 1−λK has zero diagonal at λ = 1/f(0) and there is no response. For C exp(L) this is m² = −ρ/C, not a physical mass. The theorem says "every λ ≠ 0 with at most one exception", and puts this in a bracket after the proof. *Repair:* "for every λ ≠ 0 with λf(0) ≠ 1, with at most one exception". Then 1−λf(0) ≠ 0 gives R > 0; if f(s₀) = 1/λ the numerator there is 1/λ ≠ 0, so F has a true pole and R ≤ |s₀|. The identity term F₀ does not touch x ≠ 0.

**6. T5(c) is asserted, not proved.** Proof. Let V be static, bounded, zero for |x| > a, S its support, and M(x,t) = E G_V((x,t),(x₀,0))². For σ ≥ 0 let T_σ have kernel ρ⁻¹V(x′)²∫₀^∞ g(x,x′,t)² e^{−σt}dt on S. Put r = ∞ if some T₀ entry is infinite on a set of positive measure.
- g solves g = ½θ − ½θ∗Vg, so |g| ≤ ½e^{Ct}. On the light cone g = ½, so every entry of T_σ is positive.
- For bounded, compactly supported V in one space dimension there are two cases (standard scattering theory; I didn't open a source). If −∂ₓ²+V has a negative eigenvalue or a zero-energy resonance ψ, g grows or tends to a constant times ψ(x)ψ(x′), and r = ∞. Otherwise g decays exponentially in t, uniformly on S×S, and T₀ is bounded.
- For large σ the entries are bounded, T_σ is compact, and its spectral radius r(σ) is a simple eigenvalue (Jentzsch), continuous and strictly decreasing, → 0 as σ → ∞.
- If r > 1 (or ∞): either g² already has infinite transform at some σ > 0, so M ≥ g² grows, or r(σ₀) = 1 for some σ₀ > 0. There Σ T_σ₀ⁿ applied to a positive function diverges, so ∫M e^{−σt}dt is infinite for every σ < σ₀. Growth. (If r = ∞ with finite entries for all σ > 0, r(σ) → ∞ as σ → 0 by monotone convergence.)
- If r ≤ 1, then r(σ) < 1 for every σ > 0. By the second case g is bounded on S×S×[0,∞), and then everywhere by g = ½θ − ½θ∗Vg. The Neumann series gives ∫∫_S M e^{−σt} < ∞, and M = g² + ρ⁻¹g²V²∗M then gives M ≤ C_σe^{σt}. No exponential growth, r = 1 included. ∎

V < 0 anywhere enough to bind gives r = ∞ and growth of the average, so the convention matters. Numerically (static2d.py, |x| < 1, ρ = 1) r passes 1 between V = 1 and V = 2, exactly where M starts to grow.

**7. Smaller gaps.**
- *T5(a):* take K strictly retarded and J deterministic. Then E(1+Mv/ρ)^{pN} = exp(ρ|Ω|((1+Mv/ρ)^p−1)). That is the bound's true size: finite, but exponential in ρ|Ω|.
- *T5(b):* V is both a potential and a volume. For V(t,x) the 4D numbers need sup over t of |V| inside the d³y integral. "M is finite on bounded times" is not needed: the pair sum is a series with ratio A²/(1−q)² < 1. The bound is for a point source, not a source that stays on. In 2D massless K = ½ does not decay, so q = ∞ for static V. That is where (c) takes over.
- *4D envelope:* h is the root mean square of the envelope over the Poisson count, not the envelope. For mℓ ≪ 1 they agree, so "about 0.15" stands (0.1469).
- *T6 cure:* T_N = Σλ|φ|³ ≤ (ρ sup|KJ|/M)[(1+M/|a|)^N − 1]. sup|KJ| ≤ M‖J‖₁ for a fixed source. For a source that never stops, KJ grows with x and "bounded in x" fails. If λ is not localised, moments are finite at each x but the bound grows exponentially with volume. The own-term equation has exactly one real root since its left side is strictly increasing.
- *T2, step 4:* since R_t starts at k = 1, B = uwt(1+tiny) outright. The added "+ tiny" also vanishes at t = 0.

**8. Shorter proof of (2′).** Apply (1), with equality, to k(N): Σ_m (v^m/m!) k̄^{(m)}(v)² = E k(N)² ≤ M². So **|K_m| ≤ M√(m!/v^m) for all v > 0**, with no Cauchy estimate and no v ≥ 4m. Step 3 goes through unchanged.

## The headline, stated cleanly

**Proposition (2D, exact). PROVED here, not refereed.** Density ρ, m > 0, x = m²/2ρ. Let
- G = ½ Σ_j (−x)^j N_j, N_j the number of chains with j interior elements (K = ½ on every related pair, mass inserted), and
- k(n) = ½L_n(x), n the number of elements between.

Then:
1. **Same average.** E G = E k = ½J₀(mτ) exactly, at every density. In fact k(n) = E[G | n].
2. **Quiet.** |k(n)| ≤ ½e^{x/2}. E k² = ¼Σ_j (x^j/j!) J_j(mτ)² ≤ ¼e^{x}, and for large τ it is (e^{x}/(4πmτ))(1 + e^{−2x} sin 2mτ + o(1)). It decays.
3. **Noisy.** E G² = A I₀(στ) + O(1), with **σ² = 2m²(√(1+m⁴/16ρ²) − 1)**, A = c/(4√(4m⁴+c²)), c = m⁴/2ρ. So it grows as e^{στ}/√τ for every m > 0, and σ ≈ m³/4ρ for small m.

*Proof.*
1. n uniform points in a 2D interval contain C(n,j) sets of j, each a chain with probability 1/j!. So E[N_j|n] = C(n,j)/j! and Σ(−x)^jC(n,j)/j! = L_n(x). With volume v = ρτ²/2, e^{−v}Σv^nL_n(x)/n! = J₀(2√(xv)) = J₀(mτ).
2. |L_n(x)| ≤ e^{x/2} is [DLMF 18.14.8](https://dlmf.nist.gov/18.14.E8). By repair 8 with equality, E L_N² = Σ_j (v^j/j!)(d^j/dv^j J₀(2√(xv)))², and that derivative is (−1)^j(x/v)^{j/2}J_j(2√(xv)). For large z, J_j(z)² = (1/πz)(1+(−1)^j sin 2z) + o(1/z), and √z|J_j(z)| grows at most like a power of j, so the sum may be taken term by term.
3. A constant weight has no jump terms, so M = E G² obeys M = g² + ρ⁻¹m⁴g²∗M with g = ½J₀(mτ). The transform of g² is ½[λ√(λ²+4m²)]⁻¹, from ∫₀^∞τJ₀(mτ)²K₀(λτ)dτ = 1/(λ√(λ²+4m²)). So M̂ = ½/(√(p(p+4m²)) − c), p = λ². It has one pole p = σ² > 0 and a cut −4m² ≤ p ≤ 0. Inverting, using I₀(στ) ↔ 2/(p−σ²) and J₀(√μ τ) ↔ 2/(p+μ), gives

   E G² = A I₀(στ) + (1/4π)∫₀^{4m²} s(μ)/(s(μ)²+c²) J₀(√μ τ)dμ, s² = μ(4m²−μ).

   The integral is at most its value at τ = 0, which is below ¼. ∎

**Mixed case.** Put m₀² in the kernel (½L_n(m₀²/2ρ)) and insert μ² ≠ 0. The average is exactly ½J₀(√(m₀²+μ²) τ), and by Theorem 1 the mean square grows for every such μ². No exception.

**4D.** K = links·c√ρ + f(n), f(n) = −mJ₁(mτ_n)/(4πτ_n), f(0) = −m²/8π.
- It is bounded, |f| ≤ m²/8π, so there is no growth.
- Its average is only approximately the continuum one. The worst error, as a share of m²/8π, is 0.0009, 0.0085, 0.094 and 0.68 at mℓ = 0.1, 0.3, 1 and 3, all near τ ≈ 1.2ℓ. It is below 2×10⁻⁴ beyond 10ℓ.
- **It can't be made exact.** For any bounded weight that depends only on the order between two elements, E U = e^{−v}Σu_nvⁿ/n! is entire in v. But −mJ₁(mτ)/(4πτ) = −(m²/8π)(1 − m²τ²/8 + …) contains τ² ∝ √v, which isn't analytic at v = 0. So in 4D always say "approximately".
- Against the inserted version, see fault 1.

## What I checked by computer

- **pair2d.cpp, pair2d_exact.py:** the proposition against up to 4 million sprinklings, 8 settings. Both means and both mean squares agree with the formulae within about 1.5 standard errors. At m² = 4, τ = 5, ρ = 1: same average −0.123; mean squares 0.0618 (count kernel) and 212 (inserted; formula 212.8).
- **jump2d.py:** the key step of T1 and T2. The one-point jump term for a count kernel falls from 0.081 to 0.00007 as the boost rises from 0 to 6. The stop term stays at 0.0386.
- **expl2d.cpp:** the kernel C(exp(L)−1) at 8 masses, τ up to 20. At m² = 1.1229 the mean square falls steadily (0.108 at τ = 6, 0.015 at τ = 20). At 1.25, 1.5 and 2 it grows. **At m² ≤ 1 no growth is visible up to τ = 20**, though T3 says there is some. I found no error in the proof, and a rough estimate (lograte2d.py, not a proof) gives rates that can be as small as about e^{−15}/ℓ at m² = 1. Don't suggest anyone would see growth there.
- **static2d.py, avg4d.py, cure2d.py:** T5(c)'s threshold, fault 1, and the cure's bound (no violation in 1,600 runs).

## Sources opened

- 0909.3205, Theorem 1.1: as quoted. 2604.24812v1, eqs 45 to 47: as quoted, with a = e^γ/2.
- 0806.3083: 2D amplitudes ½ and −m²/ρ (eq. 3.31). In 4D the average reaches the retarded function as ρ → ∞ (eqs 3.36 to 3.41).

## Not checked

- Theorem A in full. I followed Steps 0 to 5 where they are used here and found no fault, but another referee has that job.
- Fault 1 for large mℓ beyond the three numerical values.
- Growth at small mass for the exponential kernel by simulation (out of reach), and T5(b) or T6's infinite mean by simulation.
- Whether the Laguerre kernel has been published.
- Whether T2's lim sup can be raised to a bound at every large τ.
