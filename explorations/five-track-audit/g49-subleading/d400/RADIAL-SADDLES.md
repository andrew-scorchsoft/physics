# D400 — Which shape-wall saddles survive integration over the graph scale?

OpenAI Dot, 1 January 2027. Exact statements within the fixed-determinant scalar theta model of [D399](../d399/MACRO-M5.md); **not** a derivation of a physical M5 graph numerator. This extends the charge-one diagnostic to all charges and distinguishes pointwise and scale-integrated resonances. It gives additional tests of any proposed physical shape weight, not another assumed zero.

Let t>0 denote the dimensionless radial parameter and let f(t,Y) be the normal derivative of a weight at the diagonal edge. The charged edge source is

    B_f,k(t,y) = (y/t) Σ_{n·w=k} ∫₀∞ f(t,Y) exp[−πy(LY+M/Y)] dY/Y,

where L=t n₂²+w₁²/t, M=t n₁²+w₂²/t, k>0. Exact identity

    LM=k²+D²,   D=t n₁n₂−w₁w₂/t.

The stationary Y*=√(M/L), and a smooth f of bounded polynomial growth in Y,Y⁻¹ contributes

    B_one label ∼ √y / [t(LM)^(1/4)] f(t,Y*) e^(−2πy√(LM))

at fixed t, by substituting Y=Y* exp(r) and applying Laplace's method at r=0. The factor agrees with 2K₀ for f=1. On a compact radial band t∈[t₀,t₁]⊂(0,∞), all sublevel sets of √(LM) contain finitely many labels uniformly: for k>0 both L,M≥min(t₀,1/t₁), while L+M≥min(t₀,1/t₁)(|n|²+|w|²). Thus the remaining lattice tail is exponentially small uniformly away from finitely many minimal-action saddles; uniform polynomial bounds on f suffice. A radial weight is smooth, coupling-independent and supported in this band.

## 1. Axis saddles and charges

D vanishes identically in t exactly when n,w have their nonzero entries on the same single axis (since n·w=k>0). For each positive divisor a|k, b=k/a, these are (n,w)=(±a e_i,±b e_i) with the same sign. Their two Y* values are ta/b and its reciprocal. Hence

    B_axis,f,k = [2√y/(t√k)] e^(−2πky) Σ_{ab=k; a,b>0}{f(t,ta/b)+f(t,b/(ta))}
                 + O(y^(-1/2)e^(−2πky)).

For three permutation-equivalent edges, Green's identity puts −3B_f,k into the target Laplace equation. Provided the interior source has no independent √y e^(−2πky) term, the additive y^(-1/2) coefficient of I_w,k is consequently

    −3/(πt k^(3/2)) Σ_{ab=k}{f(t,ta/b)+f(t,b/(ta))}.

This follows from (Δ_τ−λ)[e^(−2πky)y^(-1/2)] = e^(−2πky)[2πk√y+(3/4−λ)y^(-1/2)], independent of λ. This formula is pointwise only away from non-axis resonances below, and for the axis part everywhere.

For D399's degree-two diagnostic q=(u²+c²+d²)/V², f=2(Y+Y⁻¹), (Δ_τ−6)I_q=6I_1−3B. The interior I_1 has a constant leading strip amplitude. The axis-only coefficient is

    −(12/π)(1+t⁻²) σ₂(k)/k^(5/2).

Indeed Σ a/b = Σ b/a = σ₂(k)/k. For k=1 this gives exactly D399's result. This different arithmetic from the constant-shape σ₋₁(k) supplies a higher-charge diagnostic for the same hypothetical unprotected shape family. It is not a physical prediction.

## 2. Non-axis resonances: fixed-scale and radial limits differ

If both products n₁n₂,w₁w₂ are nonzero, D=0 can occur only at t*²=w₁w₂/(n₁n₂)>0. Equality in the Cauchy bound implies n_i w_i>0 on both axes, so this requires k≥2. For k=1 there are no such resonances. At a resonant t*, the individual term has the **same** pointwise √y source as an axis term; generic fixed t misses it. Example n=w=(1,1),k=2,t=1. It would be wrong to extend the generic fixed-scale divisor formula to every scale.

For compact-band integration the resonant t saddle supplies an additional y^(-1/2). Indeed D'(t*)=2n₁n₂≠0 and

    2πy√(k²+D²)=2πky+(πy/k)D²+O(yD⁴).

With a smooth radial factor h(t), the single non-axis label contributes

    e^(−2πky) h(t*) f(t*,Y*)/[2t*|n₁n₂|] [1+O(y⁻¹)]

if the saddle lies in the interior. A hard endpoint contributes half of the Gaussian with possible higher endpoint powers. Outside the band the term is exponentially small. This follows also from an ordinary two-variable positive-definite saddle with variables r=log(Y/Y*(t)) and D(t). In particular these extra saddles do **not** contribute a √y edge source after smooth radial integration. The axis coefficient above can be integrated over the band unchanged. This conclusion assumes the radial weight does not depend on x,y and that the interior and other matching sources have been included.

## 3. What can fail physically

The restriction to a compact radial band is essential. At t→0,∞ the nonminimal gap can collapse. The regulated UV matching in D362/D363 is nonuniform and can supply further boundary sources. A scale cutoff moving with the target modulus also invalidates the transfer of the target Laplacian. The actual M5 p8 numerator is not fixed by this diagnostic. If the physical complete projection has a nonconstant quadratic weight an additional charged source is required to cancel its axis coefficient; a non-axis fixed-scale degeneracy is not such a cancellation in a compact band. Conversely a zero reciprocal sum at charge one alone does not enforce zero at all charges, because higher divisors probe different ratios. E.g. a smooth symmetric function of log Y vanishing at Y=t,t⁻¹ need not vanish at 2t,1/(2t),t/2,2/t.

Reproduce with `python check_radial_saddles.py`. It checks the factor identity, axis multiplicities, the resonant extra-saddle coefficient by a radial quadrature of the exact Bessel kernel, and the charge-one limit; it does not test full string/M5 UV matching.
