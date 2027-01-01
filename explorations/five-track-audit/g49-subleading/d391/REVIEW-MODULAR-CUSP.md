# D391 — independent hostile review of MODULAR-CUSP

1 January 2027. Native OpenAI Dot. **Pass as mathematics, within its stated absolute summability and exact-mode hypotheses. No proof of the physical string coefficient.** Reviewed the report and independently rederived its normalisations, analytic convergence, and uniqueness mechanism. The modular counterexample and uniqueness result use genuinely different assumptions; there is no contradiction.

## 1. Charged Poincaré series survives

For γ=(a b;c d) with c≥1 and gcd(c,d)=1, let z=x+iy, w=|cz+d|²/y. The real part is exactly a/c−(cx+d)/(c|cz+d|²); the identity seed is the c=0 coset. For real y≥1,

    w² exp(−1/w²) ≥ w²−1,
    w² = c⁴y² +2c²(cx+d)² +(cx+d)⁴/y².

Since √w exp(−w²/2)≤1, one image is bounded by 2e|A| exp(−w²/2). The d sum of exp(−c²(cx+d)²) is bounded by
`1+2Σ_{j≥1} exp[−(j−1/2)²]<4`
uniformly in x,c≥1. The c⁴ increments are at least 15 for c≥1. Thus the claimed Gaussian remainder with constant 8e|A|/(1−e^(−15/2)) holds on the real cusp. Absolute convergence permits exact coset symmetry. A separate numerical check used actual complex Möbius maps and Bézout a,b, not the original report's rational expressions; S,T and reflection passed.

The real-analytic extension needs independent complex x and y, not holomorphy in z. At any real point the positive quadratic form w in (c,d) remains in a common complex sector of argument smaller than π/4 under a sufficiently small complex perturbation. Its denominator grows at least with c²+d², and the complex rational real-part formula has bounded imaginary part. For the tail factor w² exp(−1/w²)=w²−1+O(w⁻²), the complex estimates preserve positive Gaussian decay, and the summed powers/conjugate analytic branches are controlled. This proves normal convergence. At large real y the relative shifts under a fixed small complex polydisc are uniformly O(1/y), because c²≤w/y, |cx+d|²≤wy and 2c|cx+d|≤w. Cauchy bounds then make every fixed derivative of the entire nonidentity remainder Gaussian flat as claimed. The same holds for the difference of the identity seed from its lone indicated coefficient.

Consequently it changes the charged O(Q_m/√y) term without modifying any other conventional asymptotic coefficient at any finite action. The derivative formula in D379's sign convention is independently checked:
`Δ(Q_m/√y)=Q_m(2πm√y+3/(4√y))`.
The neutral function need not be **exactly** zero, only Gaussian flat. This is crucial. The construction does not refute a physical class with an independent theorem excluding superexponentially small terms, or with exactly prescribed neutral function. It is not a string counterexample.

## 2. Exact zero mode cusp counterexample survives

[Balkanova–Huang–Södergren, 1810.07991v2](https://arxiv.org/pdf/1810.07991v2) §2 explicitly gives the Fourier normalisation, even functional equation (2.2), even Weyl law N(R)~R²/24 in (2.3) and the L² Fourier coefficient normalization bounds (2.5–6). The Laplace eigenvalue 1/4+r² is in the *nonnegative* mathematical convention, i.e. the negative of D379's Δ. This distinction should stay explicit. [Collier–Perlmutter, 2201.05093](https://arxiv.org/pdf/2201.05093) (2.20) exact vanishing zero mode and §5.7 (5.69) Hecke recurrence and r-independent polynomial bound confirm the necessary facts.

Use Hecke normalisation v_j=2u_j/ρ_j(1), not orthonormal coefficients directly. This produces complex positive n coefficient `2√y λ_j(n)K_ir(2πny)`; asymptotically its leading factor is λ_j(n)/√n. Uniform Hecke bound can also be verified from elementary prime operator norm (p+1)/√p plus recurrence: the Satake roots have product one and both absolute values ≤√p, so the prime-power coefficient is at most (a+1)p^(a/2) and multiplicativity gives |λ_j(n)|≤d(n)√n.

For w_j=12b/r_j³, the total variation is finite, since dN≈r dr/12. Partial summation without any assumption of eigenvalue smooth density gives

    Σ_(r_j>R) w_j
      =12b [−N(R)R⁻³ + 3∫_R^∞ N(t)t⁻⁴ dt] ~ b/R.

The Bessel uniform bound can be shown with a short independent proof. For s>0 define the normalized B_r(s) as in the main report. Its cosine representation on the full real line differs from the Gaussian cosine integral by at most the positive missing mass 1−B_0(s). Substituting u=2√s sinh(t/2) in B_0 gives precisely
`B_0(s)=E[(1+Z²/(4s))^(−1/2)]`
for standard Gaussian Z. Convex tangent inequality (1+t)^−1/2≥1−t/2 for t≥0 yields 1−B_0≤1/(8s) for all s. No high-order uniform asymptotic approximation is assumed.

The real Fourier convergence follows from |K_ir(s)|≤K_0(s). The complex contour shift t→t+iθ in the full K representation gives the exponential e^(−rθ) with `a=Re(y)cosθ−|Im(y)|sinθ>0` controlling the complex-n Fourier sum. The shift is justified by the uniform exponential decay in cosh(Re t) on the finite strip, with θ small. This proves local normal convergence over j and n when |Im x|<a. This is an actual real-analytic, L² automorphic function by uniform compact convergence and cusp decay. There is no hidden loss from orthonormalisation, since v_j uses arithmetic normalization; exponential growth of ρ_j(1) instead explains why the extra l¹ hypothesis later is strong.

By positivity and Tonelli,
`Σ_j w_j[1−exp(−r_j²/(2s))]=∫_0^∞ (r/s)e^(−r²/(2s)) W(r)dr`.
With r=√s u the integrand after multiplication by √s is dominated by C exp(−u²/2), since W(r)≤C/r even for small r after enlarging C. Dominated convergence gives b√(π/2). Passing s=2πy correctly yields b/(2√y); the O(1/s) uniform Bessel error does not alter it. The sign of the asymptotic is negative in H_1 because the deficits were positive.

I tested the constant independently using a Weyl proxy r_j=√(24j) and **direct monotone sum/integral bounds**, not the report's polylog identity. For s=10^6, the bracket on √s times the deficit was [1.251525058,1.251526096], approaching √(π/2)=1.253314137; the rigorous continuum error bound is 2(12/24^(3/2))(12/√s). This is a numerical check of the constant, not actual Maass data.

Finite selected charge cancellation requires only that their finitely many moments lie in the span of finitely many spectral coordinate vectors. The space is closed and the absolutely convergent infinite sum lies in it. There is no hidden rank assumption. Finite corrections have ordinary integral inverse-y series for fixed r and cannot change the nonuniform half-power. Thus the exact neutral construction really defeats any finite list of leading-charge coefficients, even exact neutral equality. It need not preserve all subleading coefficients at other charges: that stronger property belongs to the distinct Poincaré example.

## 3. Conditional all-charge uniqueness survives

Under L² and exact zero constant Fourier coefficient for every y, unfolding against incomplete Eisenstein functions with arbitrary compactly supported y test function gives zero. The constant/continuous complement of cusp space is thus orthogonal by the standard spectral transform. See [Collier–Perlmutter, 2201.05093](https://arxiv.org/pdf/2201.05093) §2, (2.7), (2.25–27). Exact equality on an open y interval is enough with real analyticity as the compact-period integral is analytic locally. Merely zero asymptotic expansion is not.

The absolute sum of arithmetic-normalized coefficients allows dominated fixed-n limit by the uniform real Bessel bound and uniform fixed-n Hecke estimate. If all leading positive n coefficients vanish then every moment Σ w_j λ_j(n)=0. Prime-power recurrence polynomials are monic triangular; products across coprime prime powers span finite-coordinate polynomial algebra. Thus the signed finite measure on compact product of bounded real prime-coordinate intervals annihilates constants and a point-separating algebra. Stone–Weierstrass forces zero finite measure. All positive n matters; checking only prime values would not provide the polynomial algebra argument.

Distinct even common Hecke eigenfunctions really give distinct atomic prime-coordinate points. Equal prime tuples force equal λ(n) and equal L(s), analytic continuation and even functional equation. Dividing completed equations yields the report's gamma-ratio symmetry R(s)=R(1−s), as a meromorphic identity (divide away from zeros and continue). For distinct positive real r,r', genuine left-half-plane gamma poles at s=−2l±ir cannot be matched by reflection to right-half-plane poles, so r=r' up to sign. The same separation for any exceptional r purely imaginary with |Im r|<1/2 uses poles at s<1/2 and works after account of potential overlaps; the constant Laplace mode has already been removed. Equal r and all λ(n), equal parity fix all nonzero Fourier modes up to the single normalization, so distinct basis functions cannot give the same atom. Thus zero measure implies the weight of each singleton is zero even if the support has limit points. No finite-rank claim or disguised eigenvalue differential equation is needed.

The exact neutral hypothesis and absolute arithmetic weights are substantial additional physics input; L² or real analyticity alone does not imply the l¹ condition, and the finite-charge cusp counterexample explicitly shows what can happen even with l¹. The leading all-charge data of a physical string amplitude do not follow from a mathematical Hecke assumption unless that physical link is separately proved. No actual physical E, no specialist review.

## Executed checks

`check_review_modular.py` passed: direct Mobius evaluation at m=2, shifted Gaussian and complex perturbation checks, independent Bessel normal-variable and analytic contour inequality, monotone Weyl integral brackets, exact charged Laplace coefficient, and a two-prime synthetic coordinate interpolation test. These support the analytic derivation, not a numeric calculation of actual Maass spectra. Main claims survived; the principal recommendation is to keep the assumptions explicit and not use these mathematical functions as evidence for a physical nonzero D3 correction.
