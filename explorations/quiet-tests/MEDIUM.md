# Returning the slow-sound field to its source

D88, 28 December 2026. [Search before calculation](MEDIUM-PRIOR.md) · [failure test](BENCHMARK.md) · [original law](../joining-up/way-out/PROOF.md#5-a-plain-delay-is-dead). A builder of a classical record theory needs to know whether returning this field to a conservative material is safe. The earlier referee had already identified both signs of work.

**FALSE** that the exact R222 mean law is stable against all positive-energy linear loads. **PROVED below** in the plane sector. A transverse stress wave travelling at light speed splits the light pole in two. One solution grows, for arbitrarily weak coupling. An ordinary lossless shear model gives a second example away from the light pole. Neither example establishes instability of a particular star. No specialist review.

## Equations and energy

Use units with light speed one and dependence exp(i k z − i ω t). Put C = 16πG, D = k² − ω² and

    g = [(1 + a sqrt(k² − ω²/s²))(1 + a sqrt(D))]⁻⁸,

where 0 < s < 1, a > 0 and the roots have positive real part above the real ω axis. Write h for the metric perturbation. The coupling is h_ab T^ab/2, so the trace-free responses here have h_ab = C g T_ab / D. The pull conjugate to T is h/2. Thus the convention agrees with 8πG in R222. Repeated off-diagonal components count twice. Take fields uniform in x and y, for instance in a periodic box. Plane waves have finite energy per period. Work per unit transverse area.

There is a simple causal implementation with an energy bill. Feed the stress J successively through eight stages of each speed c = s, 1, then drive the usual light wave with the final output. At a stage put y ≥ 0, u_tt = c²(u_yy + u_zz), u − a u_y = f at y = 0, output U = u(0). The decaying solution upstairs in frequency has U/f = 1/(1 + a sqrt(k² − ω²/c²)). With no incoming radiation, an arbitrary positive normalisation r gives

    E = (r/2) ∫ dz [∫ dy (u_t²/c² + u_z² + u_y²) + U²/a],
    dE/dt = (r/a) ∫ dz f U_t.

This follows from the boundary term −r u_y U_t. The momentum along z, −r ∫ dz dy u_t u_z/c², changes by −(r/a) ∫ dz f U_z. Neither balance debits the preceding stage. With h = h_xy the final light field has energy ∫ dz (h_t² + h_z²)/(2C) and gains ∫ dz U_last h_t per unit time. The load below loses ∫ dz J h_t. A controller must supply the difference and the boundary work. An autonomous reciprocal coupling would change the equations. The proof below also tests other implementations returning exactly this same field.

## The two light waves

Use a real field Q with Lagrangian density

    (Q_t² − Q_z²)/2 − b h Q_t.

Its free energy is positive on nonconstant modes. Its only linear stress is T^xy = T^yx = J = −b Q_t, conserved identically by plane symmetry. This is a linear constitutive model for stress perturbations. It does not purport to specify all components of a nonlinear stress tensor. The coupling shifts canonical momentum, leaving the sum of the bare wave energies positive. With g = 1 that sum is conserved. With R222,

    D Q = −i ω b h,     D h = C g i ω b Q,
    D² = δ² ω² g,       δ = sqrt(C) |b|.

This is the full retarded response. The roots found next have D ≠ 0 and nonzero Q and h. The matter response to an external force has numerator D, so it sees these poles.

**Proof.** Choose k > 0 with g₀ = g(k,k) = [1 − i a k sqrt(1/s² − 1)]⁻⁸ non-real. This always works at sufficiently small positive k. Set ω = k + δ z and divide the determinant by δ² k². Uniformly on any compact disc strictly in the upper z half-plane it tends to 4z² − g₀, with error O(√δ) at fixed k. The slow root approaches the negative imaginary lip and the light root is O(√δ). Exactly one of ±√g₀/2 lies in the upper half-plane. On a small circle around that simple zero the error is eventually smaller than the limiting modulus. Rouché's theorem gives a zero inside, with

    Im ω = δ |Im sqrt(g₀)|/2 + O(δ^(3/2)) > 0.

It is on the retarded sheet. The growing solution decays into the past and into each auxiliary half-line. No incoming wave is needed. The same proof works whenever the multiplier has a continuous upper limit outside the nonnegative real axis at some positive light frequency, dropping the error rate if necessary. A bounded contact term of order b² in the field equation proportional to h contributes only O(δ² D) to the determinant. A fixed damping width at zero coupling can change the conclusion.

**A physical stress with these entries.** In the plane sector take a Maxwell wave A_y = Q in a uniform electric field F_tx = b, with metric g_xy = h. The electric and magnetic perturbations produce no linear density or energy flux. Directly contracting the Maxwell action gives

    L = (b² + Q_t² − Q_z² − 2 b h Q_t)/(2 sqrt(1 − h²)).

The quadratic terms give exactly the coupling above plus b²h²/4. In this action convention J = −b Q_t + b²h/2 and the right side of the determinant becomes δ² g (ω² + D/2). The instability survives this contact. This is a check of the **local vertex**. A uniform field has background stress and cannot itself support a flat Einstein solution. Boundaries, background curvature and propagation over the growth time have not been included. Applying the growth rate to a magnet, cavity or sky would require all three.

**Finite speed still holds** for the ideal tensor load. Each free inverse wave operator with retarded conditions and each filter stage has support within the light cone. In the response to an external matter force, iterate the round trip δ² ω² g / D². On Im ω = Y > δ at real k, |D| ≥ Y |ω| (minimise over k²) and |g| ≤ 1. The series converges uniformly with ratio bounded by δ²/Y². As distributions after exponential time weighting this preserves the common support. The contact variant works too by increasing Y, since |D| ≥ Y². A finite signal speed therefore coexists with exponential growth.

## A shear wave away from the light pole

A second action, with 0 < v < 1, is

    (ψ_t² − v² ψ_z²)/2 + b (h_0x ψ_z − h_zx ψ_t).

The currents J⁰ = T^0x = b ψ_z and Jᶻ = T^zx = −b ψ_t are identically conserved. Equivalently a displacement u has action ρ[(u_t + h_0x)² − v²(u_z + h_zx)²]/2 with inertial density ρ and b² = ρv². Indeed set ρ(u_t + h_0x) = J⁰ and −ρv²(u_z + h_zx) = Jᶻ. Conservation is the u equation and compatibility of its two derivatives is the ψ equation. This is linear shear dynamics with a positive bare energy.

Now h_0x = −C g J⁰ / D, h_zx = C g Jᶻ / D. The ψ equation has right side b(∂_t h_zx − ∂_z h_0x). The numerator cancels D exactly, giving

    ω² − v² k² = C b² g.

In particular Einstein's law shifts the squared frequency up by C b². Choose s < v < 1. At ω = vk the phase of g is 8 arctan(a k sqrt(v²/s² − 1)). It has positive sine on an open interval starting at k = 0. At any fixed interior k the upper lip continues analytically through a neighbourhood, since neither root vanishes. The simple matter root moves to

    ω = vk + C b² g(vk,k)/(2vk) + O((C b²)²).

Its imaginary part is positive, so the continued solution lies on the physical sheet. Taking weak coupling first and then small ak gives a growth rate 64πGρ v a sqrt(v²/s² − 1) to leading order (replace a by a/c in SI with speeds as fractions of light speed). For ρ = 5 × 10¹⁷ kg/m³, v = 0.2, s = 0.1 and a = 1.5 nm this gives about 1.16 × 10⁻⁸ per second. These are illustrative inputs. No claim that stellar matter supports such a shear wave without much greater damping. A bare term 2γ ψ_t in the equation subtracts γ from the growth to first order in γ and C b².

For v < s the weakly shifted pole stays real at fixed k. The squared-frequency change relative to replacing s by 1 is, to first order in C b²,

    C b² [8ak (sqrt(1 − v²) − sqrt(1 − v²/s²)) + O((ak)²)].

This quantifies a preferred-frame effect in one material model, not a loop bound on fundamental particles. A steadily translating body below s still has no dissipative force in the prescribed response. Its modes need not have its translational speed.

The sign test is wider. Give the tensor load speed v instead of 1. Its weak frequency shift is −C b² vk g(vk,k)/(2D) evaluated at ω = vk, opposite in sign of absorption to the shear response for spacelike momentum. Thus either sign of a non-real multiplier on a regular spacelike band destabilises one of these conservative loads if the full Einstein tensor structure is universal. The shear sign follows also from T*·T = −2 b² D |ψ|², whereas for the tensor load it is +2 b² ω² |Q|². Both traces vanish. A smooth, long stress pulse in the corresponding direction does negative net work on the field since the work density in frequency is proportional to ω Im(T*·h). For shear use the conserved potential ψ to envelope the pulse.

## Checks and scope

[medium.py](medium.py) solves the reduced complex equations to high precision. Independently it multiplies the sixteen boundary transfers and counts phase turns of the unsimplified matrix determinant on circles strictly above the real axis centred on the analytic predictions. For ak = 0.01, aδ = 10⁻⁶, s = 0.1 and shear v = 0.2, each circle gives one turn with both 512 and 2,048 steps. **NUMERICAL** checks only.

| Load | Leading Im(aω) | Solved Im(aω) |
| --- | ---: | ---: |
| Shear | 3.18977 × 10⁻¹¹ | 3.18977 × 10⁻¹¹ |
| Tensor | 1.89414 × 10⁻⁷ | 1.89590 × 10⁻⁷ |
| Maxwell vertex with contact | 1.89414 × 10⁻⁷ | 1.89581 × 10⁻⁷ |

Additive zero-mean independent record noise leaves the homogeneous mean poles unchanged. Even if the mean starts at zero, a seed with variance in a growing eigenmode grows in variance as exp(2 Im ω t). A stationary noise prescription N ≥ |F| needs separate regularisation at the light pole, as the [previous referee](../joining-up/way-out/REFEREE-SOUND.md) noted. Damping the propagator changes the determinant. Merely limiting the calculation to finite time can hide a slow instability.

With zero background in the auxiliary waves their own quadratic energy and momentum first source gravity beyond linear order. They cannot repair this linear sign while leaving the same response. A material background carrying stress could change the linear law. The cascade above lacks a conserved total stress without the controllers. No fully gravitating passive medium has been constructed.

## What remains open

Can a model change the tensor structure on spacelike momenta and regularise the light pole, while keeping a quiet timelike response and a conserved total stress? For an actual finite Maxwell source, can a positive growth exponent survive escape, electromagnetic losses and self-gravity? The calculation rules out universal stability of the stated scalar law. It does not rule out every material or every classical channel.
