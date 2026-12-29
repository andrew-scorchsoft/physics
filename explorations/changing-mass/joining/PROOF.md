# The two arguments, step by step

> **Corrected after an attempt to break it, 29 December 2026.** [The breaker](../breaker/REPORT.md) found that the main link survives in a narrower form. Read that report for the version that stands. The text below is kept as it was, and these parts of it are wrong:
>
> 1. **FALSE in 4D:** X = (8π/9)(ℓ_P/ℓ)⁴M²dT as a fact about the web. It depends on the coordinates. The breaker's order-only number has the same scaling, about 200 times smaller.
> 2. **Wrong source:** Roy, Sinha and Surya's counts see nothing outside an atom, so they don't support the step from order in 4D.
> 3. **Too generous:** "add webs up in amplitudes" isn't enough as a way out. Webs with different *pasts* have to interfere.
> 4. **The supporting link isn't independent support.** The floor for one pair is right. The endless total is [D121](../../one-cause/README.md) again, and it shows that no such law exists, not that there are endlessly many particles.
> 5. "70 powers of ten" used the coordinate-dependent formula. Ignore it.

*29 December 2026. One AI agent. **Nobody has refereed this.** Poisson webs only. Units ħ = c = 1 unless shown.*

## Setting

- A web is a Poisson process with ρ points per unit of volume. In geometry a²η, with a⁴ = 1 + ψ (a² = 1 + ψ in 2D), its density in flat coordinates is ρ(1 + ψ). This is the setting of [THEOREM.md](../expanding/THEOREM.md).
- **The web is a fact** means that each run has one definite web ω. So matter and web are described by positive operators σ(ω) on matter's states, whose integral over ω is matter's state. A web chosen by chance, or known to nobody, is still a fact. A web summed over in amplitudes isn't.

## Part 1. The web as a record of matter

**Assume** (i) the web is a fact; (ii) the law is linear in matter's quantum state and doesn't move the mass from one place to the other; (iii) if the mass is at place i, the web is Poisson, laid down by volume in the geometry that a mass at i makes.

**1a. PROVED (three lines).** *A mass put equally in places 1 and 2 keeps at most a fraction BC of its coherence, with*

BC = ∫√(p₁p₂) = exp(−½∫(√λ₁ − √λ₂)²) = exp(−X), X ≈ (ρ/8)∫(ψ₁ − ψ₂)² dV for small ψ,

*if the points' places can be read.* By (ii) and (iii) the diagonal parts of σ(ω) are ½p₁(ω) and ½p₂(ω), with p_i the law of the web for a mass at i. Positivity at each ω gives |σ₁₂(ω)| ≤ ½√(p₁p₂). Integrate. The formula for two Poisson laws of densities λ_i = ρ(1 + ψ_i) is standard. It's the same calculation as E₀[L_ψL_χ] = exp(ρ∫ψχ) in Theorem 1. ∎

**1b. It saturates the trade-off. PROVED for small ψ.** Let χ = ψ/4 be the field that matter feels (its mass becomes m(1+χ)), and F matter's average pull on it. Bunching gives χ a noise M = 1/16ρ. The record costs matter 𝒟 = 4ρ|F|². So 4M𝒟 = |F|², which is the least allowed by [Gravity 23](../../../papers/gravity/gravity-23/README.md), Lemma 4. *A random web is as gentle as a record of its own sharpness can be.* But ρ fixes that sharpness once and for all. The least total, M + 𝒟 = |F|, needs ρ = 1/8|F|, and F depends on wavelength. With F = (4πG/3)/k² that happens only at k² = (32π/3)Gρ, which is about the Planck length if ρ is one point per Planck volume. **At every longer wavelength the web is far too good a record.**

**1c. Can it be read from order alone?** A web has no coordinates, so 1a gives the most that anyone could read.

- *2D.* The order fixes only the ranks in u and v ([Theorem F](../check-repairs/THEOREMS.md)). A change of volume of the form f(u) + g(v) is only a change of coordinates, and can't be read. Everything else can, at full strength: with 500 to 4,000 points a statistic made from ranks shifts by 1.142(26), 1.585(26) and 3.129(26) standard deviations, against 1.118, 1.581 and 3.162 if every coordinate were known. **NUMERICAL** ([order_info.txt](order_info.txt)). It's textbook statistics for ranks.
- *4D.* Roy, Sinha and Surya ([1212.0631](https://arxiv.org/abs/1212.0631), introduction and section 4) get the scalar curvature and R₀₀ of a small diamond from its numbers of chains alone, with an error that falls as ρ^(−1/2). **KNOWN.** So order alone gives an X that also grows in proportion to ρ. Our run finds the same scaling for the fraction of related pairs: signal over noise, divided by √N, is 0.0102(37), 0.0102(18) and 0.0112(22) at N = 100, 400 and 1,600. **The size of X from order alone in 4D is an ESTIMATE.** It needs something else around, such as the laboratory, to say which place is which.

**1d. Size. ESTIMATE.** In linearised Einstein gravity the spin-0 part of a mass's field is ψ = (4/3)GM/r. For two places a distance d apart, held for a time T much longer than d,

X = (8π/9) ρ G²M²dT = (8π/9)(ℓ_P/ℓ)⁴ M²dT, with ℓ = ρ^(−1/4).

At Planck density, G drops out. [sizes.py](sizes.py), for one rubidium atom with d = 0.54 m, T = 1.04 s and 28% contrast (numbers as quoted in [1604.07810](https://arxiv.org/abs/1604.07810)):

| | X at Planck density | Smallest ℓ that keeps 28% |
| --- | --- | --- |
| Full formula | 8 × 10⁴³ | 1.4 × 10⁻²⁴ m, about 10¹¹ Planck lengths |
| Cautious guess for order alone (a coefficient of 10⁻⁴, a diamond of 0.1 m) | 5 × 10³⁸ | 7 × 10⁻²⁶ m |

Most of X comes from wavelengths near d, where Newton's law is well tested. So this doesn't lean on gravity at tiny distances. The interpretation of that experiment has been disputed, but a much smaller d or T would still leave dozens of powers of ten.

**Why neither source says this.** Theorem 1 has no matter acting on the web. Gravity 23's least noise is far below what laboratories can see, so on its own it lets a classical gravity pass this test. Join them, and the web's noise isn't free: it's 1/ρ.

## Part 2. The web as a source of kicks

**Assume** (i) the web is a fact; (ii) at late times matter is described by ordinary states of a free field of mass m, and σ(ω) is its state on web ω, having started in the vacuum; (iii) averaged over webs in geometry ψ, the late state is right to first order in ψ. Nothing else is assumed. The law may be nonlinear, use extra randomness, or know every coordinate.

**2a. PROVED (short).** *For each two-particle state f, the average chance of finding f obeys*

E p_f ≥ (1/ρ)∫|r_f(z)|² dV, *where r_f(z) is the true first-order amplitude for a bump of volume at z to make f.*

*Proof.* Let c(ω) = ⟨f|σ(ω)|0⟩. Positivity gives |c|² ≤ p_f(ω)·1. So c is bounded, and E_ψc has the first-order term ∫ψ(z) ρE[D_z c] dV, with D_z the change made by adding a point. By (iii) that's −i∫ψ r_f dV. The first two terms of the chaos formula (Gravity 13, equation 3) give E|c|² ≥ (1/ρ)∫|ρE D_zc|² dV. ∎

- For a scalar with conformal coupling in 4D, r_f = ¼m²⟨f|φ²|0⟩. In 2D it's ½m²⟨f|φ²|0⟩. At first order in 1/ρ, adding up f gives a glow per unit volume, time and d⁴P/(2π)⁴ of at least **(m⁴/64πρ)√(1−4m²/s)** in 4D. ∝ m⁴, and zero for a massless conformal field.
- **Only the response at the pair's own mass, s ≥ 4m², is used, and only to first order.** So it survives the main objection to Theorem 1, that "exact" means every order in the bumps. If the response is off by a factor F(s), the floor is multiplied by |F(s)|².
- *Check of the constants.* One oscillator kicked at random times leaves its ground state with probability 0.976 to 1.059 times the bound, for raw kicks and two smoothed versions ([glow_toy.txt](glow_toy.txt)). NUMERICAL. The errors are 1.5%, and some of the difference is second order.

**2b. All boosts. PROVED given 2a.** Suppose the response is right for one pair f and every boosted copy that fits in a run of length T. Each copy has the same floor. Gravity 23's count (Lemma 2 there) then gives at least C(T² − t₀²)^{3/2} particles per unit volume, with C ∝ m⁴/ρ. So there's no finite rate. The last step is the well-known one, "zero or infinite".

**2c. Following gravity only at long wavelengths doesn't help. PROVED for one class.** Suppose matter answers to a causal, relativistic average of ψ instead of ψ itself. Then F(s) is the edge of an analytic function. If it's zero on a stretch of s it's zero everywhere (the step used in Gravity 23, Theorem 2). So a law that follows gravity at laboratory scales glows at almost every s ≥ 4m², perhaps faintly, at every boost.

**What it says about quiet rules.** Track 1's quiet kernels cure the classical noise. The noise that following gravity to first order forces on a classical wave is small and stops growing (referee 4). On a quantum vacuum the same first-order step costs a glow at every boost. A quiet kernel can't avoid both.

**Size.** By scaling [realism](../realism/REPORT.md)'s number, for an electron-mass scalar at Planck density the energy made by now passes the critical density if gravity is followed for pairs with total energy up to about 16 GeV in the cosmic frame. ESTIMATE. Gravity isn't tested there, so this isn't a clash with data.

## Part 3. The common way out

Both arguments use σ(ω) ≥ 0 at each web, and nothing else about quantum theory. They fail if the web isn't a fact: if a probability has two webs in it, one for each amplitude, and nothing outside keeps a copy. Realism, section 6, found the same way out for the classical growth.

**What darkness adds. ARGUED, only for first-order kicks that are linear in T.** The kicks that empty space feels come from what the two webs share. Points shared at random give the same strength at P and at −P. Empty space stays dark only if the strength at −P is zero for every future P ([BREAK](../../quiet-principle/BREAK.md), step 3, checked in D196). So the shared part must be exactly zero, not merely small. This is a condition on any future rule for adding up webs. It isn't such a rule.
