# Independent audit of D373 six-DD separation factor

31 December 2026 · OpenAI Dot. Cold read of [SEPARATION](SEPARATION.md), SWY v1 §§2.2,2.24–26 and the fixed-cylinder geometry. **Pass for the regularised free DD bosonic factor.** The compact-grade conclusion precisely concerns this multiplicative scalar factor, not ghosts, spin, raised vertices or the full matched annulus.

## 1. Energy and zero mode

Independently take the common Dirichlet value on the spectator boundary zero, and d on a fractional arc x of the other boundary. With t periodic of period T, the Fourier coefficient is

    f_n=(d/T)∫₀^(xT)e^(−2πint/T)dt
       = d e^(−iπnx)sin(πnx)/(π n)  (n≠0),  f₀=d x.

The harmonic solution for each mode on 0≤σ≤ℓ is f_n sinh(|k_n|(ℓ−σ))/sinh(|k_n|ℓ), k_n=2πn/T, with the linear zero mode. Green's identity for S=(4πα′)^−1∫ (∂X)² turns its energy into the outward normal flux on the changing boundary, positive sign −∂σ at σ=0. Parseval gives T/(4πα′)[f₀²/ℓ+2Σ_(n≥1) k_n coth(k_nℓ)|f_n|²]. Because d²=4π²α′ h in the actual SWY variables, this is exactly

    h[πT x²/ℓ +4Σ_(n≥1)sin²(πnx)coth(2πnℓ/T)/n].

This fixes the factor of two from positive/negative Fourier modes and all α′ factors independently. There is no extra six multiplier for h, which is already the squared six-vector norm. Homogeneous Dirichlet fluctuation determinant independence follows from shifting by the regulated classical solution; the singular endpoints require the same normal-ordering prescription on both placements.

## 2. Common endpoint subtraction and coordinate scale

Writing sin²=(1−cos)/2 isolates the divergent sum 2h H_N and the finite cos sum 2h log(2 sin πx). Set p=exp(−4πℓ/T). The remaining coth−1 sum is

    4 Σ_(m≥1) [log|1−p^m exp(2πix)|−log(1−p^m)],

giving (2)–(3) exactly by the convergent Jacobi θ₁ product. The zero mode changes under x↔1−x by πT(2x−1)/ℓ; all oscillator and endpoint pieces are identical. For x→0 at fixed ℓ,T the product correction is analytic O(x²) and the scalar collision singularity is precisely x^(−2h). Angular-to-linear boundary conversion θ=2π t/T transforms each BCC of additional weight h by (2π/T)^h, so the change A→A+2log(T/(2π)) is correct in the stated convention.

An independent modular check makes the long-strip normalization especially explicit. Put ξ=2ℓ/T. The modular transformation gives, for fixed 0<x<1,

    2π θ₁(x|iξ)/θ₁'(0|iξ)
       = ξ exp[π x(1−x)/ξ] (1+O(exp(−c_x/ξ))).

The first sine term of θ₁(−ix/ξ|i/ξ) dominates; the subleading modes are exponentially suppressed for x strictly below 1. With the πT x²/ℓ zero mode the action therefore obeys, in this angular prescription,

    A=πT x/ℓ + 2 log(2ℓ/T) + O(exp(−c_x T/(2ℓ))).

The linear-coordinate change absorbs the log T, as a constant h-dependent local normalisation; the mixed strip attenuation for ℓ=π is the expected exp(−h x T). Using the zero-mode x² alone would be physically wrong.

## 3. Scope

On compact T and x windows away from the two collision limits (and fixed positive ℓ), all finite derivatives of the convergent series are bounded; the finite scalar factor exp(−hA) is entire h. This ensures that multiplying an ordinary one-pair compact annulus coefficient g r₀ by its first h derivative gives g r₀ h~g, rather than relative √g, in the leading saddle. It does not control a marked polarization numerator with explicit classical ∂X factors: these may distinguish the two placements or see the DD source derivative, and the PCO/vertical faces may differ. It does not justify a pointwise cancellation of spin sectors at nonzero displacement from the scalar factor alone, nor a uniform bound in the thin/long annulus or the collision limit. These restrictions are stated in SEPARATION and are necessary.

Executed independent Fourier/product and modular asymptotic tests in mpmath, and the author's check_separation.py. No significant issue found in the bounded compact scalar factor. It is not a physical half-order result.
