# A uniform soft test at the small separation mass endpoint of the retained integral

1 January 2027. Independent Dot calculation in D393. Complements the normal-infinity Mellin tail test of [D389 TAILS](../d389/TAILS.md) and the ordinary/ND light denominator distinction of [D372 NONUNIFORM](../d372/NONUNIFORM.md). This is a quantitative mathematical test on the actual leading SWY retained density, not an identification of a missing physical diagram. The mixed stretched state does **not** carry an ordinary continuous D3 momentum in SWY; an arbitrary shifted retained pole is a diagnostic of a hypothetical failed subtraction or regulator change, not a new physical vertex.

Use [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.14–26),(3.3) and the same saturation as D372 and D389: h=χ², R=w̄w, a=g_B/(16π³)>0. Strip the source-row normalization and write the positive scalar comparison measure h²R^(2n+5)exp(−hR−aR²)dh dR. Here n=2 is the four-photon row, not the instanton charge. Let u=h/√a and t=√a R. Its dimensionless joint probability is

    dP = u² t^(2n+5) exp(−ut−t²) du dt / Γ(n+3/2).

This follows by direct integration in u. Its u marginal f_n satisfies

    f_n(u)=u² I_n(u)/Γ(n+3/2),
    I_n(u)=∫₀∞ t^(2n+5) exp(−t²−ut)dt,
    f_n(u)=C_n u²+O(u³), C_n=Γ(n+3)/(2Γ(n+3/2)).

In particular C_2=32/(5√π). The small-u bound follows by dominated differentiation of I_n; positivity supplies f_n(u)≤C_n u² globally. At large u, I_n(u)≤Γ(2n+6)/u^(2n+6), so this density is polynomially tight at infinity. The inverse moment for p≥0 is exactly

    E[u^(−p)] = Γ(3−p) Γ(n+3/2+p/2)/(2Γ(n+3/2)), p<3.

There is a genuine logarithmic endpoint divergence at p=3 and a power divergence for p>3. These are small-h bounds, independent of the previously derived χ-infinity moment criterion. Insertion of a nonnegative integer h^r in the *same* regular body shifts the small-h threshold to p<3+r (the R power must still give an integrable large-h and small-R moment). Altering the Grassmann saturation, adding other inverse factors or replacing the actual measure may change the threshold; the test is conditional on the given density.

## Exact leading soft difference on the half-order scale

For a real nonnegative dimensionless shift z of the retained denominator, put x=z/√a and define

    D_p(x)=E[u^(−p)−(u+x)^(−p)],   0<p<3.

The sign is positive. At every fixed a>0, x→0 gives D_p→0 by dominated convergence for p<3. More sharply:

* 0<p<2: D_p(x)=p x E[u^(−p−1)]+o(x) by the mean-value bound and dominated convergence.
* p=1: D_1(x)=x E[u^−2]−C_n x² log(1/x)+O(x²). Exact identity u^−1−(u+x)^−1=x/u²−x²/[u²(u+x)], and f_n/u²=C_n+O(u) near zero.
* p=2: D_2(x)=2 C_n x log(1/x)+O(x). Split at u~x and at a fixed positive u; on x<u<1, f_n times the difference has leading 2C_n x/u, and the remainder integrates to O(x). The region 0<u<x is itself O(x) by f_n≤C_n u².
* 2<p<3: scale u=xv in the difference. The integrand after dividing by x^(3−p) is dominated by C_n v²[v^(−p)−(v+1)^(−p)], integrable at both ends. Thus the exact leading coefficient is

      D_p(x) ~ C_n x^(3−p) ∫₀∞ v²[v^(−p)−(v+1)^(−p)]dv
             = 2 C_n x^(3−p)/[(p−1)(p−2)(3−p)].

  In the last step write the bracket as p∫₀¹(v+s)^(-p−1)ds and integrate a beta function. At p=5/2 the multiplier is 16/3. This includes a half-integer degree relevant to an inverse Ramond gap in a regular reduced estimate; it is not a claim that a particular marked Ramond propagator supplies this power.

For p=3, E[(u+x)^−3]=C_n log(1/x)+O(1). For p>3 the leading term is C_n x^(3−p) B(3,p−3), obtained by the same scaled dominated argument. Thus even a fixed soft-first calculation can be dangerous if a putative residual term contains a third inverse h without compensating numerator/measure factor. For several positive shifts and exponent sum p, the difference between their product and u^-p is bounded by D_p(max shift); this follows pointwise from monotonicity. The estimate does not apply across a complex shifted pole or arbitrary contact terms.

## Why the order of limits matters physically

The actual weak scale is √a ∝ √g_B. When a term has a compensating overall (√a)^p factor multiplying a hypothetical (h+z)^−p, the normalized observable depends only on x=z/√a. If z is fixed nonzero while g_B shrinks, x→∞ and the difference tends to E[u^−p], not zero. Along a joint scaling z~√a the difference is finite. A physical dimensionless invariant z=α′p_phys² at fixed Einstein M, with α′=g_B^−1/2/M², would make x proportional to p_phys²/(g_B M²). Such a hypothetical shifted kernel would be controlled in the ordered p_phys→0 at fixed g_B, not uniformly when weak coupling is taken first. The actual D(-1) mixed eigenvalue has no continuous parallel momentum of this kind; D372 explicitly excludes the elementary fictitious shifted-denominator interpretation. The result is a **test** for claimed exceptional/projector corrections in the common retained chart: count uncompensated inverse powers and orders, keep the actual full retained Hessian in its original integral, and show that any positive cutoff deformation is compensated before extraction. It cannot replace D390's actual finite-wave gluing or the D393 physical massless factorization test.

The moment and endpoint calculation does not determine E or c_half. No specialist review. check_retained_endpoint.py verifies independent gamma moments, direct exponential-integral quadrature for p=1,2 and the fractional beta integral for p=5/2; slow logarithmic convergence is explicitly printed. No claim of priority for elementary Laplace/beta estimates.
