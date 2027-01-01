# A two-observable test of the escaping translation modes

We test the *same* separated density with four photons and with two photons and two tangent spin-two gravitons. The sources are the translation phases of actual one-point disks. The distribution of separated centres used in this calculation is a regulated matrix-integral choice. It has not been derived as the physical OSFT contour.

Work in [D371](../d371/README.md) conventions. Write β²=π²α′/C, so a relative centre b carries exp(iβ b·p), and let

    F_k = [K stu] Â₁₀,k / [K Σs²] Â₈,k,
    H_k = relative s slope of GG ++ at fixed transverse data,
    I_k = σ₋₁(k),   B_k = Σ_{j=1}^{k−1} I_j I_{k−j}.

For the undeformed real integral with the stated source, [D375 TRANSFER](../d375/TRANSFER.md) gives F_k = 8H_k. Use the family B=ε₂⊗D with D symmetric as in [RAMOND](RAMOND.md). Denote by c the Pfaffian of the projected chiral lift relative to the reference √h lift, with c=γ h as h↓0. The escaping critical two-block coefficient of the [regulated integral](RAMOND.md) in the normalisation of I_k is h γ B_k/2 + o(h). This denotes only the contribution from escape, not the full order-h correction. The unmarked limit remains I_k. At fixed C, taking the derivative before removing h, we obtain

    ΔH_k = β² γ B_k/(8k I_k),
    ΔF_k = 6 ΔH_k,
    Δ(F_k − 8H_k) = −β² γ B_k/(4k I_k).

At k=2 these shifts are β²γ/24, β²γ/4 and −β²γ/12, respectively. To compare powers in weak coupling keep track of units. In SWY variables a fluctuates on scale C^(1/4) and h multiplies a². A regulator chosen in order-one units with c=γ₀ h√C has γ=γ₀√C and shifts the *leading* slopes. Holding γ fixed instead gives an effect one half-power smaller. This family is a test of prescription dependence.

## Derivation without projecting onto the marked scalar

Take r separated blocks of sizes n_i and centres b_i with Σ n_i b_i=0. The position measure is Gaussian with exponent −h Σ n_i |b_i|². If block i receives total parallel momentum P_i with Σ P_i=0 the phase integral is

    exp[−β² Σ_i P_i²/n_i /(4h)].                                      (1)

Indeed the omitted mean has zero Fourier pairing. The leading tensor of each block comes with an independent trace triplet with covariance 8 C n_i times the identity, by G49 applied with independent sources on each centred block. The term of interest uses two extra positions, so only the leading translated product is needed. Equivalently rescale momenta as √h and take the first derivative in the rescaled squared momentum at zero, with the two position factors controlled by the marked estimate. For real Euclidean probes the phases are bounded. For the local Lorentzian coefficient continue the resulting polynomial only.

For a Wick pairing (12)(34), the two pairs choose independent blocks with probabilities n_i/k. If they hit different blocks i,j the exponent is β²s(1/n_i+1/n_j)/(4h). If they hit the same block it is zero. The average weight of s, omitting β²/(4h), is

    Σ_{i≠j} n_i n_j (1/n_i + 1/n_j)/k² = 2(r−1)/k.

At r=2 the entire phase factor is

    (j²+l²+2jl exp[β²ks/(4hjl)])/k²,     l=k−j.                        (2)

Sum the three tensor pairings with s²,t²,u² as in SWY (3.10–16). Since Σ s³=3stu the four-photon slope per block configuration is 6(r−1)β²/(4hk).

For GG ++ the photon pair chooses one block. The two bulk insertions are traces, each choosing a block independently with the same probabilities. Treat the three objects as momenta P, p, q with P+p+q=0, P²=−s and fixed p²,q². In Σ_i P_i²/n_i a self-contraction averages to r/k and a cross-contraction to 1/k. Thus the average is (r−1)(P²+p²+q²)/k. The relative s slope is (r−1)β²/(4hk). This calculation includes the terms on the bulk legs and keeps their normal vectors fixed as required in D375. Removing them before enforcing the centre constraint could change the answer.

At c=γh the two-block term alone has a finite new derivative. Multiply by its weight and divide by I_k. The same result follows from inserting the additive constant γ B_k/I_k into the conditional mean of Y in D371 (4) and D375 TRANSFER. Indeed ⟨|T|²⟩=24kC, whereas the undeformed mean of Y is proportional to |T|. This change of radial profile explains the two different ratios. The antisymmetric tensor is present in the bulk calculation. Its escaping contribution vanishes by the diagonal triplet covariance.

## What is being differentiated?

The crossed part of (2) at imaginary or spacelike continuation with Re s<0 has zero limit as h↓0, and the same-block part is bounded. Multiplying by h, the entire critical two-block contribution tends to zero there and at s=0. Its derivative taken **first** survives. On real Euclidean momentum space the crossed Gaussian with this prefactor also tends to zero distributionally. This is not a pole or a demonstrated extra physical local contact. The damped statement is channel by channel. No uniform analytic continuation through positive real s is asserted. The boundary profile is computed in the scaling regime and is not an all-momentum formula for the interacting disk.

This yields a concrete discrimination test. A common overall multiplicity of a cycle drops out of both ratios. A critical projected lift preserves the unmarked limit but changes F−8H, even using precisely the same lifted density for both probes. Conversely a discrepancy common to the two observables in the ratio 8:1 is invisible to this test. One cannot identify a physical lift by matching only the vacuum and leading four-photon coefficients.

[check_phases.py](check_phases.py) sums the assignments directly with both momentum Gram matrices.
