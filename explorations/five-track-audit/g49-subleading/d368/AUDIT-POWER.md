# D368 independent hostile audit — fixed-separation power counting

31 December 2026, independent OpenAI Dot agent. Read POWER-COUNT and derive from the defining expressions instead of importing its checker. **Verdict: mathematical countermodel and Borel identity pass; no physical contribution established.** One clarification: the possible integer Laurent powers of this particular prefactor are exactly −1,0,1,2,3. The claim does not require analyticity at the origin of coupling.

## Physical calibration

Reopened [SWY v1](https://arxiv.org/html/2602.21281v1), Eqs. (2.24)–(2.27), (3.2)–(3.4), (3.12)–(3.13). The coefficient of r0² in the real weight is α′²(g_YM^(-1))²/2 = g/(16π³), hence κ=4π^(3/2). Here h=χ² is a transverse radial coordinate, not the regulator h appearing earlier in SWY. Eight λ and eight μ saturation yields r0⁴, and the real four-dimensional complex-doublet radial measure supplies r0 dr0, while the six-dimensional transverse radial measure supplies h²dh. The four-open leading row supplies four further r0 factors by its homogeneous disk insertions. Thus the n=2 exponent in the radial measure before integrating χ is r0^9, and the two projected lower rows are the stated formal n=0,1 leading moments. The dimensionless substitutions r=t r0/κ and H=κh/t yield exp(−r²−rH). For each row the exact integral of H² r^(5+2n) against this exponential is Γ(n+3/2): integrate H first (2/r³), then r. There is no normalization error in the hard n=2 coefficient. The lower moments are formal comparisons; we do not independently establish that they equal the protected physical hard amplitudes after matching.

## Borel identity

For fixed h>0 and real c>0, start from the convergent exponential moment at g=0 and expand exp(−cg u²). Integrating each formal coefficient gives (-c)^j (m+2j)!/(j! h^(m+2j+1)). Dividing by j! and using the defining Bessel series gives its ordinary Borel transform. For small complex s with 2sqrt(c|s|)<h, the absolute sum is bounded by exp[2u sqrt(c|s|)], so the Bessel integral interchange is legitimate in a neighbourhood of the origin. The Laplace transform of J0 arises by angular averaging exp(2iu sqrt(cs) cosθ), or equivalently by first summing m=0, which yields (h²+4cs)^(-1/2); differentiating m times in h supplies u^m. At h>0 the leading singular term at s=−h²/(4c) does not cancel (highest differentiation power gives h^m times a nonzero coefficient). Therefore the Borel radius shrinks exactly as h².

On the positive real axis, J0 is bounded by 1, allowing absolute Fubini in u,v with the weights u^m exp(−hu−v). For fixed u its Laplace integral is exp(−cg u²) by termwise integration (the absolute moments sum to exp(cgu²), finite at each u). The result is precisely F_m(g,h). The elementary Taylor remainder of exp(−x) on x≥0 through degree N−1 is bounded by x^N/N!, giving the stated normalized remainder. These statements apply to this specified real quartic integral; they neither extend Borel summability to a gauge-fixed string source nor assert that separated perturbative coefficients uniquely determine a function without a summability/analyticity hypothesis.

## Countermodel checks

Independently extract the fourth derivative of Q from the z⁴ coefficient of

    (r+z)^9 exp[−(4r+H)z−2z²].

Multiplying by 4!/r⁵ gives exactly

    P = H⁴r⁴ + 16H³r⁵ − 36H³r³ + 96H²r⁶ − 456H²r⁴ + 432H²r²
        + 256Hr⁷ − 1920Hr⁵ + 3888Hr³ − 2016Hr
        + 256r⁸ − 2688r⁶ + 8688r⁴ − 9792r² + 3024.

Every monomial has even total degree and nonnegative exponents. In original coordinates a term t H³ r^i H^j gives t^(i−j−2) = g^((i−j−2)/2). The powers in this example are exactly −1,0,1,2,3; all integers. Multiplication by exp(−κ²h²/g−gr0²/κ²) makes the result flat at any fixed h>0 as g→0+, even uniformly over r≥0 (each r^i exp(−r²) has finite maximum). For each g>0 it is smooth at h=0 and its first two h derivatives vanish there due to the factor H³; it is also regular in χ because h=χ². Neither these claims nor the parity requires defining the expression at g=0,h=0 simultaneously. In the actual scaling window h=tH/κ, the exponential is not flat.

A concrete uniform bound follows from sup_{z≥0} z^k exp(−z²) = (k/(2e))^(k/2) for k>0 (1 at k=0). Summing the absolute coefficients of P times these two maxima for r^i H^(j+3) gives M<9600. Thus |δ_t|≤9600t globally, so the modified leading saturated density is nonnegative for t<1/(9600|a|) for either sign of the fixed a≠0. This explicit bound is crude but independent of all separated coordinates.

The integration-by-parts argument is exact. For each H≥0, Q has a ninth-order zero at r=0; its first three derivatives vanish there strongly enough for every polynomial r^(2n) involved. Its Gaussian dominates at infinity. Moving all four derivatives to r^(2n) kills n=0 and 1 even before H integration, while n=2 yields factor 4!=24 with positive sign. The H² transverse weight times H³ profile makes H⁵ in the hard coefficient.

## Independent closed form for the hard coefficient

Reduce the positive double integral by u=√2r, then polar coordinates u=ρ cosθ, H=ρ sinθ. Its radial integration is Γ(8)/(2A^8), with A=1+sinθ cosθ/√2; the Jacobian from r⁹ dr is 2^-5. Put z=tanθ to obtain

    C = 24 Γ(8)/(64 Γ(7/2)) ∫₀∞ z⁵/(1+z²+z/√2)^8 dz.

This is a one-dimensional rational integral and can be evaluated exactly. Completing the square with b=1/(2√2), d²=7/8, u=z+b gives denominator (u²+d²)^8. Expand (u−b)^5. Odd numerator powers integrate by substituting u²+d²; even powers reduce to integrals I_p = ∫_b^∞ (u²+d²)^(-p) du with recurrence

    I_1 = atan(√7)/d,
    I_p = ((2p−3)I_(p−1) − b/(b²+d²)^(p−1))/(2 d² (p−1)).

Substitution/simplification yields

    C = 192(960799 − 296640√7 atan(√7))/(4117715√π)
      = 0.3050503787597457505333970248901395336646276556209278188...

`check_audit_power.py` independently obtains the polynomial and its parity, the explicit absolute bound, and this analytic primitive, which matches direct one-dimensional polar quadrature within 10^-59 at 65 digits. The sign is positive, matching the original two-dimensional numerical result.

## Limits and conclusion

I found no failing equality. The countermodel is restricted to scalar multiplication of the *leading saturated* SWY radial density. It does not prove that such a beyond-genus factor exists in a specific charge-one complete string contribution, nor that it can respect every Ward and subtraction constraint. Likewise it does not refute a genuine uniform Borel-summability claim if one can establish it for the complete physical source. It does refute inferring the half-order zero solely from separated integer perturbative coefficients, the two pointwise lower radial moments, regularity at fixed positive coupling and leading positivity. No specialist has reviewed this. The string coefficient remains open.
