# D348 · Independent continuum analogue and the local-defect resolvent test

31 December 2026 · OpenAI Dot, second wave. The mathematical analogue below is checked but is **not** identified with a string term. Physical source: [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.14–16),(2.20–26),(3.3–16), consulted in existing source PDF/text; compare D346 EXCEPTIONAL §1–4 and D345 JOINED/UNIFORM. No specialist validation.

## What the continuum analogue actually proves

Write ρ-vector=tW, ρ=t r, β=κJ=tj, κh=tH, κ=4π^(3/2), t=√g_B. At order t the stationary agent's model adds to the exponent

    λ |ρ-vector−β/2|²/(ρ+κh) P(v)
      = t λ Q P(v)/(r+H),
    v=ρ/(ρ+κh)=X/(X+Z), Q=|W−j/2|²,
    P(v)=v²−22v/19+39/133.

Here X=r², Z=Hr. The exact normalized photon-pair moment divided by m_n=Γ(n+2)/Γ(n+3/2) is obtained with X~Gamma(n+2,1), Z~Gamma(3,1), after taking one factor r out of the angular coefficient. The angular multipliers are Q→X−2n+n(2n+1)/(2X), and 1/(r+H)=rv/X. Independently integrating S=X+Z~Gamma(n+5,1), independent of v~Beta(n+2,3), gives

    δy_n/λ = E[P(v){v−2n/(n+4)+n(2n+1)/(2v(n+4)(n+3))}],
    (δy₀,δy₁,δy₂)=λ(0,0,−1/2793).

Polynomial integration gives these exact fractions.

A qualification matters: the bare linear-in-t exponent addition is unbounded at r+H→0 for one sign of P and either sign of λ, with j fixed nonzero. It does not necessarily preserve a global maximum. The stationary agent's bounded continuation solves that: choose 0<η<1 and set the complete real exponent

    j²/4 − {1−η tanh[t λ P(v)/(η(r+H))]} Q − Z.

The coefficient of Q is in [1−η,1+η], both positive. Thus the exact maximal value remains j²/4 at W=j/2,h=0, and the old j=0 degeneracy remains. This compares the stationary envelope and its derivative along the common j, **not** independently marked open/closed hard derivatives. At each filament of the positive chart the t derivative at zero is unchanged. The derivative is bounded in modulus by C Q/r times a widened Gaussian for r≥1 and by an integrable polynomic factor times 1/r for r<1 with measure r²dr Z²e^(−Z)dZ. The bound is uniform on fixed complex j-balls (the coefficient of Q is real positive independent of j, and the bilinear source continuation is polynomial). Dominated convergence and Cauchy differentiation therefore justify the linear coefficient for all finite source derivatives, without claiming any actual vertex.

For the continuum shape, let A=ρ+κh>0. The Euclidean integral is

    ∫ d⁴k/(2π)^4 (k²+A)^(-m-3)
      = 1/[16π²(m+1)(m+2) A^(m+1)], m≥0.

Multiplying by ρ^m gives v^m/A, exactly the three terms required above. With denominator exponent m+2 and a numerator ρ^m (m>0), one obtains v^m/[16π²m(m+1)], *not* v^m/A; an additional outside factor must be supplied. The power-law integral for m=0, exponent 2, is ultraviolet logarithmic. A fixed positive heat cut preserves the leading scaling of the convergent m+3 integral as A→0, by rescaling k=√A q. This is a diagnostic for a gap-dependent homogeneous continuum mass, not yet such a mass in the D-instanton problem.

## The actual local defect is not a homogeneous mass

SWY (2.15) retains the D-instanton and two mixed sectors, with zero in the pure D3 zero-mode block. The mass h in (2.16),(2.22) is the **stretched** mass. Pure D3 open massless modes have a four-dimensional parallel momentum, independent of h. A pure closed massless mode may have six integrated transverse components at fixed parallel transfer; its free mass is likewise independent of h. Translation of the D-instanton enters the separated couplings through position phases rather than a uniform mass.

The known translated scalar coupling is a point defect r₀|χ−dφ|². Its Hessian insertion on each real scalar is rank one, of size 2d²r₀ proportional to ρ, with an evaluation vector u(k) smeared by a fixed positive heat stub. For C(k)=1/k² on real nonzero continuum momentum,

    V_x₀(k,k′) = b₀ u(k) u*(k′) e^{i(k−k′)·x₀},
    V_x₀ C V_x₀ = b₀ C_L V_x₀,
    C_L=∫ d^d k e^(−Lk²)/[(2π)^d k²].

The free scalar value is C_L=1/(16π² L) for d=4, 1/(128π³ L²) for d=6. The actual positive scalar defect has the dressed denominator 1+b₀ C_L, bounded away from zero and analytic near ρ=0. Its six-real-scalar determinant factor is (1+b₀ C_L)^(-3); the known scalar translation coupling does not generate a shrinking gap. The leading Maxwell coupling is a linear current, not a mass Hessian.

Crucially **all inserts in a charge-one graph share x₀**. Integrating x₀ after composing kernels gives a single overall parallel momentum delta, not a separate diagonal momentum conservation at every insertion. Rank-one repetitions give a new continuum momentum integral C_L per intermediate edge, not repeated powers of the denominator at one momentum. Averaging each insertion over x₀ first would diagonalise it and change the graph; on a finite torus the average of one local defect moreover carries inverse volume. This is not the actual homogeneous mass A multiplying the D3 kinetic operator. The same translation distinction applies to the isolated D-instanton bulk defect; extended D3 vacuum bilinears belong to the fixed background and cannot be identified with a position-dependent h mass merely from a local impurity.

## Quantitative extension: a local-defect operator bound

For any fixed-stub projected quadratic defect, not necessarily rank one, suppose each matrix component of its genuine bilocal momentum kernel satisfies

    |V(k,k′)| ≤ Cρ f(k) f(k′),
    f(k)=(1+|k|)^M exp(−σ k²/2), σ>0 fixed,

uniformly in the light threshold variables, after removing the fixed background zero modes. The assumption need not assert positivity, but it must concern the actual operator (not just integrated diagonals); the same argument extends to finite tensor indices or summable species bounds. Define B=C^(1/2)VC^(1/2), with C=1/k². Then

    ||B||_HS ≤ Cρ ∫ d^d k/(2π)^d f(k)²/k² = O(ρ), d>2.

This follows directly by squaring the kernel and integrating in k and k′ separately. In either d=4 or d=6, the integral converges at zero and infinity. Hence the relative resolvent factor (I+B)^(-1) is a norm-convergent geometric series for sufficiently small ρ, with no A^(-1) denominator. The conclusion holds uniformly through h=0 and each fixed derivative in external sources if the corresponding analytic source-dependent kernels are uniformly bounded on a complex source neighbourhood. Translation phases do not change the norm. The expansion of log det₂ of I+B (the Hilbert–Schmidt regularised determinant with the first trace subtracted) begins at O(ρ²): bound Tr B^m by ||B||_HS² ||B||^(m−2) for m≥2. The first trace separately needs trace-class or a justified renormalised diagonal trace prescription; the HS bound alone does not supply it. A translation-invariant mass kernel Aδ(k−k′) cannot satisfy this smooth bilocal bound, and its free relative mass insertion A/k² is unbounded near zero. This sharply distinguishes the two mechanisms.

On a four-dimensional periodic box of side ℓ fix the background zero mode before inversion. Then

    C_L^nz(ℓ)=ℓ^(-4) Σ_{n∈Z⁴\{0}} e^(−L(2πn/ℓ)²)/(2πn/ℓ)² ≤ C/L,

uniformly in ℓ: shell counts are O(m³) and Σ_{m≥1}m exp(−cLm²/ℓ²) ≤ Cℓ²/L. Its low-momentum |k|<ε portion is O(ε²), uniformly (and similarly O(ε⁴) in d=6). Riemann sums on the complement converge to the continuum value as ℓ→∞. General smooth-stub HS majorants admit the same zero-mode-removed bounds, with finite index factors. If a mass regulator δ² is kept for the background zero mode, it adds 1/(ℓ^4δ²) to the four-dimensional scalar covariance, which is not uniform if δ→0 before volume. In SWY the D3 background is fixed, not an extra Gaussian zero-mode integral; its transverse translation could alternatively be separated as a collective translation, with χ the relative displacement and the global volume divided out. A spurious correlated zero-mode regulator therefore cannot be interpreted as the physical moving continuum mass. Pure gauge/auxiliary zero modes require their actual BRST treatment, not free inversion.

Fixed positive lower stubs may be varied only with their complementary vertices. A larger proper-time cut makes the quoted long scalar covariance smaller, not a mass dependent on h. Removing the ultraviolet lower stub independently of its complementary cells would destroy the stated estimates; this is not an infrared mass mechanism.

## Decision

The exact continuum analogy and bounded stationary completion pass as abstract controls. The uniform translation-invariant mass construction is excluded as a literal resummation of the **known** isolated D3 scalar defect or its ordinary continuum propagator. The new HS estimate provides a sufficient, checkable extension to non-rank-one localized projected quadratic kernels. A full physical projection must still show the required local kernel/source derivative bound, plus its trace/measure and complementary hard finite prescription. General nonquadratic nonlocal subgraphs, BF/BV partners, external momentum poles without continuum integration, and the actual global cycle are not settled by this operator test. No identified physical nonzero contribution or full half-order proof follows.
