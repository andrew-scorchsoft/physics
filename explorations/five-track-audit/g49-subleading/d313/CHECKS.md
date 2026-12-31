# Cross-checks and boundaries

## Fixed volume, physical flux and the saddle

Write g=1/τ₂ (SWY's g_B), A=2π/g and B=T₃ Vol. Let the dimensionless two-plane fluxes be bᵢ=2πα′Fᵢ with an orientation choice giving active angle θ=atan b₁+atan b₂. This θ is an angle only here. Put u=√[(1+b₁²)(1+b₂²)]. The D3 central charge in this plane is B(1+ib₁)(1+ib₂), of modulus Bu, and the extra D(−1) charge is real A. The central-charge defect is

    Δ = A+Bu−|A+Bu exp(iθ)|
      = 2ABu(1−cosθ)/(A+Bu+|A+Bu exp(iθ)|).

This restores the volume in [Maccaferri–Vošmera (4.18–21)](https://arxiv.org/pdf/2103.04921), whose explicit potential comparison is at unit volume to quadratic order in the deformation. In particular Δ=AB θ²/[2(A+B)]+O(b⁴) near zero on a fixed ray. The square root is analytic there uniformly for A/B in a bounded interval containing 0. In the infinite volume limit Δ=A(1−cosθ). The no-force ray has zero active angle. This is a central-charge statement assuming saturation.

[Seiberg–Witten §5](https://arxiv.org/pdf/hep-th/9908142) give the two twisted modings. The spin lift gives the active combination J=θ/(2π) with opposite signs on the two light bosonic states. Put j=J/√a, a=g/(16π³). The subtracted potential at the BPS minimum would be

    −Δ = −j²/4 + g j⁴/(192π) − g² j⁶/(23040π²) + O(g³).

On the leading stationary branch W=J_scaled/2 the exponent perturbation from B_rad r³+C r z+E r j² is |j|³ p₂/8. Only a transfer of this stationary branch to the full physical constant-field minimum, without additional vevs or omitted contacts, implies p₂=0. The g term is fixed **at fixed angle**, and changes under a nonlinear flux reparametrisation. It is not a four-photon scattering coefficient. See [the executable expansion](check_uniform.py).

## Massive annulus

For [D311's source-only character](../d311/ANNULUS.md) fix the inactive average at one half and subtract the exact ground trace. The theta addition identity gives the inverse Weierstrass difference in that file. Independently expand sn² by its cosine Fourier series and normalise by the quadratic coefficient 4π²ℓ² from θ₁′(0)=2πη³. With q=exp(−πℓ), put wₙ proportional to n³ qⁿ/(1−q²ⁿ), with sum one. Then the massive coefficient at J^(2m) is

    2 (2πℓ)^(2m)/(2m)! × [Σ wₙ n^(2m−2)−1].

It is zero pointwise for m=1 and strictly positive for m>1. As ℓ grows, w₂=8q+O(q²). The leading growing exponential at nonzero J in the massive remainder comes from 4q cosh(4πℓJ). Integrating 4q[cosh(4πℓJ)−1]/ℓ gives −2 log(1−16J²). After its subtraction the n≥3 terms have n−1−2n|Re J|>0 for |Re J|<1/3 and the remaining n≤2 terms are regular there. The ultraviolet end has an integrable ℓ² character at fixed J locally in the strip. This verifies the first threshold 1/4 for zero separation and this subtraction.

[check_lambert.py](check_lambert.py) integrates the weights directly, subtracting the n=1 piece before summing. It uses the leading continuum integral below ℓ=0.04 and the first 500 coefficients of the eta product from ordinary polynomial multiplication. These are floating-point cross-checks. The prior modular recurrence and independent modular quadrature are in [D311](../d311/check_annulus_massive.py). With f₈=η(τ)^8 η(τ/2)^8 and Fourier parameter exp(πiτ) the checks give

| Power | Exact integrated massive expression under this prescription | Numerical |
|---|---|---:|
| 2 | 0 | 0 |
| 4 | 28π⁴ζ(3)/15 | 218.57037124 |
| 6 | 2600ζ(6)ζ(3) | 3179.55105140 |
| 8 | 32004ζ(8)ζ(3) | 38627.48758684 |
| 10 | [4519200ζ(10)ζ(3)+2580480 L(f₈,10)]/17 | 470511.04834696 |

The ratio of the J⁴⁸ coefficient to the leading threshold estimate 2·16²⁴/24 is 1.00000152. J⁴ becomes g² j⁴/(256π⁶), so the first surviving term of this sector is beyond ordinary order g. Higher powers are checks of the character only.

## What remains free

The [D295 modular construction](../SYMMETRY.md) has a numerator vanishing exponentially at the cusp and a denominator of leading order y^(12+r). Its first harmonic is y^(−r) times the instanton exponential. Thus r=1/2 is not excluded by keeping leading Fourier coefficients. The [D310 soft D-term](../d310/SOFT.md) is a local eight-derivative solution to the linearised Ward identities, with nonzero exterior contraction 768 after factoring the chiral delta in the test kinematics. Adding soft bottom and top scalars does not remove that freedom at fixed background. The calibrated inference needs a common physical background derivative and the dynamics of the instanton integral. It makes no claim of a unique modular function.

The [leading multi-instanton result](../../g49-all-k/README.md) is a separate calculation. D307 and D308 distinguish a prescribed real Hermitian cycle and unit multiplier from a global derivation of that cycle in interacting string field theory. No extrapolation of this one-instanton calculation to other charges is intended.

## Open question

Does the normalised sum of physical boundary terms satisfy the second-difference test in [TRANSFER](TRANSFER.md) with a uniform limit as the common worldsheet and separation cutoffs are removed?
