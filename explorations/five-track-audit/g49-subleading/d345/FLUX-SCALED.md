# D345: exact physical constant-angle annulus in the scaled positive-separation limit

31 December 2026, OpenAI Dot. Scope: the source-only mixed annulus in the true displaced constant Abelian flux BCFT, not the full source-dependent quantum collective measure. This strengthens the body component of D315's saturated three-slope test and is complementary to the independent lifted-spin boundary-state computation. No human specialist review.

## 1. Joint analyticity and uniform threshold-scale estimate

In the canonical half-angle variables of [D311 ANNULUS](../d311/ANNULUS.md), with h=χ² and J=arctan(b)/π for physical constant dimensionless field b, the two mixed NS masses are h±J, with the equal-average four-ND orientation, while the R ground contribution has h. The angle-flux relation is from the exact open-string boundary rotation; compare [Seiberg–Witten hep-th/9908142](https://arxiv.org/pdf/hep-th/9908142) §5 and [Green–Gutperle hep-th/9604091](https://arxiv.org/pdf/hep-th/9604091) §3.2, (47–50), (55–57). The normalization follows SWY v1 (2.14–26), not a thermal trace. D311 and the independent neutral check include both orientations and the correct retained light trace L(J,ℓ)=2cosh(2πℓJ)−2.

Use θ functions with unit argument period. Let Z(J,ℓ) be D311's exact two-angle character and write the ground-excised logarithm

    M(h,J)=∫₀∞ e^(−2πℓh) [Z(J,ℓ)−L(J,ℓ)] dℓ/ℓ.

Choose positive j0,h0 with 4j0+2h0<1 and j0<1/4. On |J|≤j0, |h|≤h0 this is jointly holomorphic in h and J in a slightly larger suitable polydisk (choose the stated inequalities strictly). Here separation is also analytically continued only for the massive, ground-excised part. To justify this rather than infer uniformity from a sequence of finite coefficients:

- At ℓ≥1 set q=e^(−πℓ). D311's exact weights w_n in the source character obey w_n≤C n³ q^(n−1), n≥2, and w1−1=O(q). Divide each cosh by its n² and subtract the common quadratic coefficient using Σ w_n=1. Taylor's integral remainder bounds |Z−L|≤C |J|⁴ ℓ⁴ exp[−πℓ(1−4j0)] uniformly (the higher n sum is geometric with polynomial factors). The exponent remains strictly negative after multiplying by max e^(−2πℓ Re h), and any fixed separation derivative adds only powers of ℓ.
- At ℓ≤1 imaginary modular transformation gives exactly the stable expression (τ'=i/ℓ)

      Z=ℓ² θ2(0|τ')² θ1(J|τ')²/[η(τ')⁶ θ2(J|τ')²].

  The denominator does not vanish in the indicated compact disk. The ratio is uniformly bounded as ℓ↓0 (limit 4 tan²πJ). The same is true of the light trace divided by ℓ². The quadratic difference is identically zero at every modulus, and the difference is even in J. Cauchy bounds on a slightly larger disk imply |Z−L|≤Cℓ²|J|⁴. The measure dℓ/ℓ is integrable, as are fixed h derivatives. Thus M(h,J)=J⁴ A(h,J²), with jointly regular A at the origin.

The leading constants of A are the D311 exact Mellin checks:

    A(0,0)=28π⁴ ζ(3)/15, ∂_h A(0,0)=−16π⁴ ζ(5).

In the physical-scaled annulus at J=h j with |j|≤ρ<1, the light integral is log[1/(1−j²)] and hence

    D_body(h,hj)/D_body(h,0) = (1−j²)^−1 exp[h⁴j⁴ A(h,h²j²)]
                             = (1−j²)^−1 (1+O(h⁴))

uniformly on such disks. Cauchy coefficient extraction in j gives the same O(h⁴) bound at every fixed source-pair multiplicity. This is a true physical constant-angle annulus statement at zero lifted sources, not an inference from a zero-flux vacuum cylinder. The scalar P1 comparison in the D315 connected log would yield −2h P1 j²/(1−j²) (or −2h P1 j²/(1−j²)² in the exponential) after the source normalization; no such h term is allowed in this matched source-only geometric chart. The normalization at J=0 removes a common neutral factor, not a source-specific one. No conclusion about P2/P3 or λ⁸ can follow from this calculation alone.

## 2. Explicit calibration requirement and why a finite mismatch matters

Suppose a projected SWY field-source chart were related to the true constant boundary angle by J_BCFT=(1+γh)J_proj+O(h²J_proj,J_proj³). The *same* exact shifted determinant now gives the h-linear term +2γ h j²/(1−j²)². In D315 conventions this looks like P1→P1−γ in the source-only body. Angles b and tan(πJ) at fixed physical F do not themselves generate γ: their difference begins cubic in J and thus at order h² relative to J, not h. An independent relative h-linear source calibration would come from a finite source/BV map, not the oscillator spectrum.

In a full saturated comparison a pure source rescaling alters S_n by 2nγ. The exact D315 rows show that P1→P1−γ and P2→P2−γ give precisely that shift. Therefore 5S0−7S1+3S2 changes by −2γ, and the common physical matching discrepancy must compensate. This is a concrete reason why the exact constant-angle result is strong but cannot be inserted into a different local on-shell subtraction without checking its physical map.

This establishes exact source-only threshold-scale regularity and the body flux condition when the physical constant boundary source is used; derivatives of nonconstant external sources, exceptional modes, odd collective saturation and the neutral measure still require matching. Earlier D311 results were for fixed-small J and ground-excised moments; this is the uniform statement tailored to the D315 scaling and calibration. We do not claim priority for the annulus character or elementary analyticity.

## Independent checks

Run check_flux_slope.py. It directly evaluates the imaginary modular transform and open-channel theta formula at three positive separations and two fixed J/h ratios, compares M/J⁴ to the known leading Mellin moments, and verifies the exact finite source-rescaling and D315 row transformations with SymPy. Numeric integration truncates tiny ends for a check only; analyticity and uniform bounds are established above. No physical source counterterm inferred from this finite example.
