# Short proofs about the noise after a switch in time, D = 4

Written on 28 December 2026 by the tester. **Not refereed.** They build on the referee's Repair A (a step means one insertion) and on Theorem 15. "Proved" below means that there's a written proof here, and nothing more.

**Setting.** Density ρ, k_m(n) = A[n=0] − f_m(n), A = √ρ/(2π√6), f_m(n) = m J₁(mτ_n)/(4πτ_n), τ_n = (24n/πρ)^¼. The label is a before a spacelike surface and b after it, a, b > 0, Δ = b − a (masses squared). τ(y,x) is proper time, V = πτ⁴/24. The source y is before the surface and the receiver x after it. C is any constant that depends only on a, b and ρ.

**One insertion.** If z is after the surface, μ(z) = μ(x) and it drops out. If z is before it, so is everything between y and z, so K(y,z) = k_a(y,z). Hence, exactly and web by web,

K(y,x) = k_b(y,x) + (Δ/ρ) Σ_{z before} k_b(z,x) k_a(y,z).  (1)

**Size of one kernel.** Let H_m(τ)² = max over j = 0, 1 of E k_m(N+j)², with N Poisson of mean ρV. Since |J₁(u)| ≤ C min(u, u^-½), k_m(n)² ≤ C (1+n)^-¾. By Jensen, E(1+N)^-¾ ≤ (E 1/(1+N))^¾ ≤ min(1, (ρV)^-¾). So **H_m(τ) ≤ C (1+τ)^-3/2**.  (2)

**Proposition A.** ‖K(y,x)‖_rms ≤ C(1 + |Δ|τ) for every y, x and every such surface. So after a switch in time the noise can't grow exponentially: it grows no faster than τ.

*Proof.* By Mecke's formula the mean square of the sum in (1) is a double integral over z ≠ z′ plus a single one over z. Write A_z = k_b(z,x) k_a(y,z). Adding z′ changes each count by 0 or 1, and the two counts in A_z use disjoint intervals, so they stay independent. Cauchy–Schwarz gives |E A_z A_z′| ≤ H_a(y,z)H_b(z,x)H_a(y,z′)H_b(z′,x). So

‖K‖ ≤ H_b(τ) + |Δ| [ I₁ + (I₂/ρ)^½ ], I₁ = ∫ H_a H_b d⁴z, I₂ = ∫ H_a² H_b² d⁴z.  (3)

In the rest frame of the pair put s₁ = τ(y,z)², s₂ = τ(z,x)². Then d⁴z = (πr/τ) ds₁ds₂ ≤ (π/2) ds₁ds₂. By (2), I₁ ≤ C(∫₀^{τ²} (1+√s)^-3/2 ds)² ≤ Cτ and I₂ ≤ C(∫₀^∞ (1+√s)^-3 ds)² < ∞. ∎

[bound.py](bound.py) evaluates (3) at ρ = 1, a = 1, b = 2: 0.14, 0.36, 0.83, 1.8 and 4.0 at τ = 10, 20, 40, 80 and 160. The true noise is far smaller, because (3) drops all signs.

**Proposition B (a receiver that waits).** Fix y and the surface t = t_s, with y at t = 0. Let x = y + τû, with û a fixed unit timelike vector of rapidity η. Then for τ > 4t_s e^η, ‖K(y,x)‖_rms ≤ C(t_s, η) τ^-3/2. That's the rate at which the true wave itself falls.

*Proof.* A point z = y + ζ before the surface with y ≺ z has ζ in a compact set, and ζ·û ≤ e^η t_s. So τ(z,x)² = τ² − 2τ ζ·û + ζ² ≥ τ²/2, and H_b(z,x) ≤ Cτ^-3/2. In (3), restricted to points before the surface, both integrals run over a set of finite volume. ∎

So for a switch at a fixed time, noise over signal levels off, between any two single points. It doesn't grow for ever. The 2D runs in [the referee's report](../referee-1/REPORT.md) look different because they move the switch to the middle of each longer run. The same proof works in D = 2, where H falls as τ^-½, the rate of the signal there.

**A smooth source and detector.** Now the rule is summed over sprinkled source and receiver points in bounded regions. The mean square involves two sources, two receivers and two insertions, so other marked points can change a count by at most 5. Take the maximum in H_m over j ≤ 5, which doesn't alter (2). Cauchy–Schwarz then bounds every term by products of the point-to-point bounds, integrated over bounded regions. So both results hold, with constants that depend on the regions. In Proposition B the source must lie before the surface.

**The steady drift.** Theorem 15 of [the blind proofs](../blind/PROOF.md) covers any μ that only rises along causal curves within a bounded range: the noise is at most exp(Cτ^⅘). That rules out an exponential, and nothing more useful.

**What isn't covered.** A wall at rest, a mass that rises and falls for ever, and how big the constants are.
