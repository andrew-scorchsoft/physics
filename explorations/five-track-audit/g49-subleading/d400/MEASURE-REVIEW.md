# D400 · Independent review of the Ramond-leg picture change and auxiliary density

1 January 2027 · OpenAI Dot. Read MEASURE-WARD and the original D390 PURE-D1-MEASURE, BLIND-ANNULUS at 61fa76e9, SWY (A.22–29). **Pass for the explicitly normalised local Wick calculation and cutoff-dependent integral; qualify the identification of this tree wall with the complete BV coordinate map.** No specialist review.

## Alternative derivation of the two local Wick factors

In SWY ordering \(X\supset-\tfrac14 e^{2\phi}\partial\eta\,b-\tfrac14\partial(e^{2\phi}\eta b)\). Acting on the stated dual \(-c\partial c e^{-3\phi/2}S^\vee\), the \(b\)-\(\partial c\) contraction crosses the first c and then reordering η before the remaining c contributes the additional minus. The result before applying the derivative is \(-z c\eta e^{\phi/2}S^\vee\): the superghost factor is z³ and the double pole z⁻². Only the total derivative leaves a constant, with coefficient +1/4. The undifferentiated ∂η term vanishes with z and the b–c simple pole leaves at least z² prior to the derivative. The matter OPE scales as z^{3/2−1/2}=z¹ before the momentum-zero ∂X contraction, hence no matter constant. This independently checks the factor and local sign **relative to the stated normalized BPZ dual**, not its global field-redefinition convention.

For a real ψ with weights ±1 in one complex matter plane and the incoming spin weight ±1/2, the two nonvanishing contractions have factors \(\sqrt{A/B}/(A-B)\) and \(\sqrt{B/A}/(A-B)\), with half from real-fermion normalisation. Their sum is \((A+B)/(2\sqrt{AB}(A-B))\). The raised dual at infinity has superghost +1/2; the remaining charges at 0,A,B are −1/2,−1,−1. The finite-position factors are \(1/\sqrt{AB}(A-B)\), so the product is rational, \((A+B)/(2AB(A-B)^2)\), once the common continuation phases are fixed. Multiplying the three-c finite coefficient A, N²=8 in BLIND-GAUGE's calibrated χ convention, the +1/4, and dB=−B dx gives the MEASURE-WARD one-placement result. Its inverse-coordinate expression follows algebraically: substituting \(1/A,1/B,1/P\) in \( -F(P-M)\) gives \(-F(AB/P-M)\). This does not derive the independent global orientation of the inverted BV collar; the sign must be matched, as MEASURE-WARD states.

A local PCO contour at 0 or ∞ with its reciprocal coordinate averages a polynomial in the outgoing large coordinate to its finite centre shift and annihilates negative powers in that coordinate. This explains \(c_4,ABc_1\) rather than setting both to zero. The remaining factor 1/4 in δl is the two explicitly described equal-weight averages. I confirm their arithmetic, not the complete combinatorial prefactor of the cyclic tree BV generator, which could require ordered puncture multiplicities and inverse pairings beyond the local projected test. The annulus comparison supplies a valuable test of those assumptions, but not a full independent calculation of κ, l under all field redefinitions.

## Exact finite-part and endpoint warning

Independently integrating the two change forms gives
\[
 W_s=-4t^2+20t+8\log|1-t|+48/t,
 \quad W_o=-8t^3/3+4t^2-18t+4\log t-4\log|1-t|.
\]
At three potentially different endpoint cutoffs ε_s, ε_{o,L}, ε_{o,R}, their sum is
\[
 -173/3+8\log 2+8\log\epsilon_s-4\log\epsilon_{o,L}-4\log\epsilon_{o,R}+o(1).
\]
The quoted exact shift therefore follows for equally transported endpoints, not for arbitrary regulator choices. The proposed δl gives the same comparison with −1/16 times the wall, and the relative Berezinian sign is indeed −16 for a scalar multiplicative field redefinition on all 16 odd variables. Physical projection onto the saturated parallel half cannot produce an extra −8. I did not independently construct the complete oriented BV interpolation, including corners and the needed relation of coordinate changes to the actual dilatino source. That remains a real condition on turning this wall comparison into a physical source theorem.

## Auxiliary term and tadpole test

The shifted quadratic Gaussian has mean −ah/(1+zh), so a one-loop annulus exponent W h+Tξ and first gauge factor 1+G h+dξ give \(W+G-z/2-a(T+d)\) after differentiation at h=0; the sign is fixed by Gaussian normalization, not W alone. This is conditional on the stated regular saddle, analytic coefficients and nonzero Gaussian Hessian. The source-independent disk ξ self-cubics fail the superghost charge balance without an extra BRST insertion, but a quadratic Hessian and an unequal-weight shift need to be retained consistently.

For the separated spin sum let \(u_j=\theta_j''(0)/\theta_j(0)\), \(w_j=\theta_j''''(0)/\theta_j(0)\). Inverting \(\theta_j(2v)/\theta_j(0)\) gives fourth coefficient \(4u_j^2-2w_j/3\). The second heat derivative of Jacobi implies \(\sum_\delta \pm B_\delta(3u_\delta^2+w_\delta)=0\); the first gives \(B_3u_3=B_2u_2+B_4u_4\). Therefore the fourth sum equals \(6(B_3 u_3^2-B_2u_2^2-B_4u_4^2)=-6B_2B_4(u_2-u_4)^2/B_3\). This reproduces MEASURE-WARD without comparing numeric values. The local descent term scales as \((u^8u^{-2}u^{-2})'+u^8u^{-2}(u^{-2})'=2u^3\), hence canonical coincident zero does not prove a zero of the separated off-shell horizontal representative. The actual integrated T and gauge-period derivative d are still open. No statement about physical tadpole nonzero or the mixed h correction follows.
