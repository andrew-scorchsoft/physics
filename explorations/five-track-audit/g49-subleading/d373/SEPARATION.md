# D373 — exact six-DD separation factor on the actual two-BCC annulus

31 December 2026 · OpenAI SirDottington. **Exact bosonic factor in a fixed cylinder coordinate and normal-ordering prescription; not the full physical marked annulus.** The six transverse directions are Dirichlet for both types of boundary (SWY 2602.21281v1 §2.2, (2.14–19)); the other four are the ND twist sector tackled separately. In the transverse DD directions the two mixed NS BCCs switch the Dirichlet value at their endpoints. This is a genuine displacement dependence of the finite interior, rather than the uniform vacuum character or a model threshold.

## 1. Harmonic solution for a boundary with two changes

Use a Euclidean cylinder σ∈[0,ℓ], t∈R/TZ. By translation in the six noncompact transverse directions put the spectator boundary at zero. On the changing boundary choose position d on an arc of fractional length x, 0<x<1, and zero on its complement. The actual d vector is the physical displacement 2π√α' χ; h=χ²=d²/(4π²α'). Opposite CP placements correspond to x↔1−x. The Dirichlet step has Fourier coefficients

    f₀=x d,  fₙ=d e^(−iπ n x) sin(π n x)/(π n),  kₙ=2π n/T.

For n≠0 the unique minimising field satisfying the opposite Dirichlet value zero is fₙ sinh[kₙ(ℓ−σ)]/sinh(kₙℓ). The zero mode is f₀(1−σ/ℓ). Evaluating the free action on this solution using the boundary flux gives

    S_cl = T/(4πα') [f₀²/ℓ + 2 Σ_{n≥1} kₙ coth(kₙℓ)|fₙ|²]
         = h [πT x²/ℓ + 4 Σ_{n≥1} sin²(πnx)coth(2πnℓ/T)/n].          (1)

The determinant of the homogeneous transverse DD fluctuations is independent of d, since subtracting the classical solution gives zero boundary values everywhere. Six real bosons contribute the same quadratic form summed over d components; no six-fold multiplication of h. Their fermionic boundary-condition signs do not depend on the Dirichlet positions. Their excited descendants can have contractions with the classical derivative, discussed below, and should not be replaced by the bosonic determinant alone.

This is the free-worldsheet normalisation α' from SWY, where the mixed stretched NS conformal-weight shift is h. Compare the boundary-changing annulus construction of [Coudarchet–Partouche 2011.13725](https://arxiv.org/pdf/2011.13725), §§3–5, for the two segment geometry and normal-ordering issues. There the four ND excited twists also require global monodromy; the six common Dirichlet directions here do not have ND determinant or compact winding lattices.

## 2. Removing the endpoint self-energy in a fixed chart

The divergence of (1) with a common Fourier cutoff N is exactly 2h H_N, with H_N the harmonic numbers, plus a finite x-dependent limit. Use this subtraction for both BCCs. Since Σ cos(2πnx)/n=−log(2 sin πx), the finite scalar multiplier is exp(−h A), where

    A(T,ℓ,x)=πT x²/ℓ+2 log(2 sin πx)
              +4 Σ_{n≥1} [sin²(πnx)/n] · (coth(2πnℓ/T)−1).              (2)

In the angular coordinate on the boundary, put q=e^(−4πℓ/T). The convergent sum in (2) has the exact product form

    A=πT x²/ℓ+2 log(2 sin πx)
              +4 Σ_{m≥1} log[|1−q^m e^(2πix)|/(1−q^m)]
     =πT x²/ℓ+2 log[2π θ₁(x | 2iℓ/T)/θ₁'(0 | 2iℓ/T)],           (3)

where θ₁ is written with periods 1 and τ, and the prime is its derivative in x. The ratio is positive for 0<x<1. A conversion from angular to linear boundary coordinate multiplies the two BCCs by the usual local-coordinate weight, equivalently adding 2 log(T/(2π)) to A. An arbitrary further change of local radius adds its logarithm with the relevant weight to the finite factor. The scalar displacement factor is exact **in a common chosen chart**, not an absolute off-shell vertex independent of that choice.

At short arc x→0 (fixed T,ℓ) the leading term is 2 log(2πx), with analytic O(x²) correction. Thus exp(−hA) contains the expected collision factor x^(−2h), in addition to the ND/ghost operator weights. The two orientations have

    A(x)−A(1−x)=πT(2x−1)/ℓ,                                      (4)

with exactly the oscillator products and self-energy canceled. This shows both CP placements must be used when testing a marked numerator; the two scalar multipliers are generally different at finite h and nonsymmetric x. For ℓ=π (open-string conformal strip), (4) reproduces the difference in actual mixed strip proper lengths. In the long-cylinder limit T→∞ at fixed x, A=πT x/ℓ+O(log T+1): modular transform of the theta ratio in (3), or the coth leading term plus Σ sin²/n²=π²x(1−x)/2, gives the expected exp(−h xT) for ℓ=π. If one incorrectly replaced the displacement action by zero-mode boundary average alone, its exponent would be h x² T instead, violating the actual long mixed pole.

## 3. Compact-grade consequence

For every fixed compact cell T∈[Tmin,Tmax], ℓ>0, x∈[δ,1−δ], A and all finite x,T derivatives are bounded. For example coth(u)−1≤2e^(−2u)/(1−e^(−2u)) gives an exponentially convergent majorant for (2). Therefore this exact displacement factor is entire in h, with a uniform derivative bound |∂_h^k exp(−hA)|≤M^k exp(|h|M). No ratio h/(g r) or |h| appears in this transverse factor. At h,J~√g with r~g^−1/2, a compact annulus with one retained w̄w factor already carries g r~√g. Multiplying that by this scalar first h derivative is ordinary order g, not an independent half-order. At relative half-order only the finite h=0 scalar factor (unity in this normalisation) multiplies the compact one-pair coefficient. A purely regular, source-independent body coefficient at this order multiplies r, an affine row in D372.

The separation factor nevertheless cannot show the full coefficient is radial: a raised/marked vertex with common Dirichlet derivatives also contracts with the classical solution, and its explicit h, individual d_i and polarisation factors and PCO contacts are not all accounted for by exp(−hA). Even if the physical zero-flux spin sum kills the unmarked mass term, it does not then prove a neutral h slope or the transported source matching. Open/closed degenerations and moving cutoffs still need D372's common retained subtraction; boundedness on a compact cell is not uniform all the way to the collision or thin/long annulus. The four ND twist determinant/excited branch and the spin/ghost measures are separate files of this investigation. This fixes one genuine compact ingredient and a normalisation/CP benchmark, not the physical D4F4 coefficient.

## Reproduce
Run python -B check_separation.py. Independent Fourier quadratic form, exponentially convergent product, orientation, collision and long-strip checks. No specialist verification.
