# D391 — exact modular spectral controls, including all finite-action asymptotics

1 January 2027. Native OpenAI Dot independent calculation while D390 handles the microscopic marked source. No specialist validation. **No physical half-order decision.**

D361's positive modular countermodels already defeated finite moment/positivity arguments. D382 established the first-absolute-moment Fourier–Bessel criterion and a Cauchy one-mode illustration, but that illustration was not a global automorphic function. Here we close precisely that gap and identify a different, potentially useful sufficient condition: *exact* neutral-mode equality plus *all* leading charged coefficients plus an absolute summability estimate imply uniqueness, without a finite-order Laplace equation. We also construct an analytic modular family which preserves every other finite-action asymptotic sector while changing the target. Thus formal all-orders input is weaker than this sufficient criterion.

## 1. A charged extension of D380: a real-analytic Poincaré counterexample with precisely one finite-action coefficient changed

Write z=x+iy, Γ=PSL(2,Z), Γ∞ translations. For an arbitrary positive integer m and real A define a periodic seed

    s_m(x,y) = 2 A cos(2π m x) y^(-1/2) exp(-2π m y - y^(-2) exp(-y²)),
    P_m(z) = Σ_(γ in Γ∞\Γ) s_m(γ z).

Use the identity coset and one representative bottom row (c,d), gcd(c,d)=1, c≥1, d∈Z. The top row (a,b) has ad-bc=1; changing it by translations does not alter the seed. Put

    w = 1/Im(γz) = c² y + (cx+d)²/y,
    Re(γz) = a/c − (cx+d)/(c((cx+d)²+c²y²)), c≠0.

The real-domain tail is uniformly bounded as y→∞ because

    w² = c⁴y² + 2c²(cx+d)² + (cx+d)⁴/y².

For y≥1, w≥1. Since w² exp(-1/w²)≥w²−1, |s_m(γz)|≤2e|A| exp(-w²/2); w^(1/2) is absorbed into the Gaussian. Sum over all d, dropping primitivity, and then c. The sums Σ_d exp[-c²(cx+d)²] are bounded uniformly in x and c≥1 (compare nearest integer plus two tails). Thus

    |P_m(z)−s_m(x,y)| ≤ C_A' exp(-y²/2), y≥1,

uniformly in x (for example C_A′=8e|A|/(1−e^(-15/2)), using the shifted Gaussian bound <4 and consecutive c⁴ difference ≥15). Γ-invariance is exact by absolute convergence and coset permutation. The reflection z↦−bar z permutes the rows and changes Re(γz) by a sign modulo translation; P_m is even and real. On compact real regions the positive quadratic form w bounds c²+d² from below. For local complexification of real coordinates x,y around any real point, w=((cx+d)²+c²y²)/y remains in a common right-half-sector with |arg w|<π/4 and Re(w²)>δ(c²+d²)², uniformly in all c,d: this follows by continuity of the quadratic form on the unit circle. The displayed rational expression for Re(γz), complexified as a function of x,y, has a uniformly bounded imaginary part there, because the quadratic denominator stays away from zero after dividing by c²+d² and a/c is real. Choose the common analytic square root of w. The terms have factors exp(-2πm/w) and exp[-w² exp(-1/w²)] with w² exp(-1/w²)=w²−1+O(w^-2) for large w, and now converge normally on a smaller complex neighbourhood. Hence the sum is genuinely **real analytic on H**, not a smooth cut-and-paste construction. Its exponential cusp decay also makes it square integrable on the quotient.

Extract complex Fourier coefficient n by integrating e^(-2πinx) on a period. Then

    (P_m)_n(y) = A δ_(|n|,m) y^(-1/2) e^(-2πmy) + O(e^(-y²/2)).

The identity seed differs from this pure half-order term only by O(y^(-5/2)e^(-2πmy-y²)), using 1−e^-u≤u. The nonidentity remainder is also derivative-flat: on fixed small complex polydiscs about x,y with real y≥1, the relative change in w is O(ρ/y) uniformly in c,d (use 2|cx+d|c≤w and c²≤w/y, as D380 REVIEW-MODULAR does). Thus Re(w²)≥w_real²/2, and the same summation with a smaller positive Gaussian exponent holds on those polydiscs. Cauchy gives every fixed ordinary derivative with Gaussian suppression, and powers of y from Δ do not undo it. In D379’s Δ convention the only non-flat charged source is therefore

    (ΔP_m)_±m = A e^(-2πmy) [(2πm)√y +(3/4)y^(-1/2)] + O(e^(-a y²)),

for some a>0. This is an exact check that a modular deformation changing the half-order really does violate the enhanced source identity; there is no cancellation hidden in a differentiated flat remainder.

This preserves the leading charge coefficient for **every** n, changes the relative half-power at m alone, and preserves *every other finite-action asymptotic coefficient* at all n, even at n=m, including the neutral mode n=0. It also preserves all neutral perturbative orders. The bound is stronger than any e^(-C y) for fixed C; it does not assert exact equality of the neutral mode. For m=1 and the D379 F₁ convention, replace F by F+P₁ to shift c_half by A/(4π⁴), of either sign, without changing the leading 4π⁴ or other finite-action data. Choosing A=0 gives the original function.

This is not a nonlinear string completion or a physical D3 counterexample. It admits a remainder flat in the conventional expansion at *all* finite instanton actions; whether a physical resurgent/transseries class excludes that remainder is an additional hypothesis. Even moderate growth and global real analyticity do not exclude it. A proof of a unique exact neutral function is stronger than a formal expansion. This is a direct charged extension of D380 DUAL-ORDINARY and REVIEW-MODULAR, which already established real analyticity and the exp(-y^-2 exp(-y²)) cutoff for an uncharged p10 shift. It applies that known method to the charge-one p8 half-order, instead of D382’s j-function examples, which generally modify additional neutral finite-action sectors. No novelty is claimed for the Poincaré method.

## 2. Exact neutral zero and any finite list of leading charge data still do not fix the half-power

Use real even Hecke–Maass cusp forms u_j, orthonormal on the modular quotient with Laplace eigenvalues 1/4+r_j², r_j real positive (ignore finitely many possible exceptional forms here). Write the usual Fourier expansion

    u_j = √y Σ_(n≠0) ρ_j(n) K_(ir_j)(2π|n|y) e^(2πinx),
    ρ_j(±n)=ρ_j(1) λ_j(n), λ_j(1)=1.

The arithmetic normalisation ρ_j(1) is nonzero because otherwise the Hecke relations and evenness make the entire expansion zero. Define v_j=2u_j/ρ_j(1); its positive complex Fourier coefficient is 2√y λ_j(n)K_(ir_j)(2πny). Here and below n≥1. [Balkanova, Huang and Södergren, 1810.07991v2](https://arxiv.org/pdf/1810.07991v2), (2.3), give the even Weyl law N(R)~R²/24 citing Kuznetsov. Their preceding formulas and (2.2) fix the Fourier and functional-equation normalisations. [Collier–Perlmutter 2201.05093](https://arxiv.org/pdf/2201.05093), §5.7 and (5.69), show the polynomial bound in n on λ_j(n) independent of j; one may use their quoted proven prime bound followed by Hecke recurrence. Alternatively the normalised prime Hecke correspondence is a self-adjoint Markov contraction as D382 derives, and λ_j(p) is bounded by (p+1)/√p. Recurrence then gives |λ_j(n)|≤d(n)√n.

For b>0 and r_j≥1 set w_j=12b/r_j³ and H=Σ_j w_j v_j. The weights are absolutely summable by Weyl's law. Global convergence is not inferred from a formal spectral ansatz. In the real domain |K_(ir)(s)|≤K_0(s) for s>0, from the integral representation with cosine. This and the uniform polynomial λ_j(n) bound give a uniform exponentially small cusp bound for v_j, independent of j, and uniform boundedness on every compact region. Thus Σ_j w_j v_j converges in L² and locally uniformly. For real analyticity use

    K_(ir)(s) = (1/2) ∫_R exp[-s cosh t + irt] dt.

For s=2πny with y complex near positive y₀, shift t→t+iθ for any fixed small θ>0. The integrand then has modulus bounded by exp[-2πn a cosh t−rθ], where a=Re(y)cosθ−|Im(y)|sinθ>0. The change is justified by decaying vertical ends on a finite contour then taking its real endpoints to infinity. For complex x near a real point with |Im x|<a, the Fourier series is bounded by Σ_n poly(n)K_0(2πn a)e^(2πn|Im x|) e^(-rθ). It converges normally and uniformly over j. This proves analytic convergence of the global sum in independent complex x,y and consequently real analyticity. There is no difficulty from the L² Fourier normalisation: we explicitly divided it out before estimating the kernels. All v_j have exact zero constant Fourier term for any y, so H has it too.

Define

    B_r(s)=sqrt(2s/π) exp(s) K_(ir)(s).

By D382 and direct Gaussian comparison,

    |B_r(s)−exp(−r²/(2s))|≤1−B_0(s)≤1/(8s),

uniformly in real r: cosh t−1≥t²/2, the Gaussian cosine integral is exp(−r²/(2s)), and replacing the Gaussian by exp[−s(cosh t−1)] loses total mass 1−B_0. Therefore

    e^(2πny) H_n(y) = n^(-1/2) Σ_j w_j λ_j(n) B_(r_j)(2πny),

and the leading coefficient is the absolutely convergent expression n^(-1/2)Σ_j w_j λ_j(n). For n=1 the exact Weyl tail of the weights satisfies

    W(R) = Σ_(r_j>R) w_j ~ b/R,

because Σ_(r_j>R) r_j^(-3) = −N(R)/R³ +3∫_R^∞ N(t)t^(-4)dt ~ (1/12)/R. By integrating the increasing function 1−exp(−r²/(2s)) against the positive discrete weights,

    Σ_j w_j [1−exp(−r_j²/(2s))]
      = ∫_0^∞ (r/s) exp(−r²/(2s)) W(r) dr
      ~ b sqrt(π/(2s)).

To justify the asymptotic, put r=√s u; W(r)≤C/r for r>0 (also true at small r after enlarging C). Dominated convergence then applies after multiplication by √s. Consequently

    e^(2πy) H₁(y) = Σ_j w_j − b/(2√y) + o(y^(-1/2)).

This realises the nonuniform spectral mechanism of D382 in an actual globally modular regular function, not just a proposed one-mode measure.

Now fix any finite set S of desired charge numbers, including 1. The vectors V_j=(λ_j(n)/√n)_(n∈S) lie in a finite-dimensional real space. Their span is closed; the absolutely convergent vector Σ_j w_j V_j belongs to it. Choose any finite subset spanning that span and represent the vector as a linear combination of those V_j with coefficients β_j. No full-rank assumption about the selected charges is needed. Subtract Σ_(finite) β_j v_j from H. This kills all the leading coefficients in S exactly, including charge 1. Each finitely many subtracted fixed-index Bessel functions only changes integral inverse powers at the cusp, so the −b/(2√y) remains. Multiplying the deformation by either sign gives either half-order shift. The difference still has exact zero neutral term for all y. No specialist physics hypotheses were used; the result is a global mathematical obstruction to using a finite leading-charge census plus exact neutral equality alone.

## 3. A conditional all-leading-charge uniqueness theorem

Let G=F−F_E with F_E the D382 finite-part Eisenstein solution (and fix its additive constant). Suppose:

1. G is real analytic, CP-even, modular invariant, square integrable on the quotient, and its neutral Fourier coefficient G₀(y)=0 exactly for all y (not just perturbatively or as a conventional transseries).
2. In the cuspidal expansion G=Σ_j w_j v_j the *unnormalised Bessel weights* satisfy Σ_j |w_j|<∞. This is not merely a standard L² spectral coefficient bound. For example L² coefficients a_j in the u_j basis give w_j=a_jρ_j(1)/2, and the first Fourier coefficient grows exponentially at large r: Balkanova et al. (2.5–2.6) have |ρ_j(1)|²/cosh(πr_j) subpolynomial up to reciprocal powers. Thus the required estimate is genuinely additional, not implied by smoothness or ordinary L². Finitely many exceptional real Bessel orders, if present, cause no change to the argument.
3. The leading charged differences are zero at *every* positive charge: lim_(y→∞) e^(2πny) G_n(y)=0 for each n≥1.

The exact neutral equality implies no Eisenstein or constant component: unfold against incomplete Eisenstein series with a compactly supported y seed to get zero. Those span the constant/continuous subspace (equivalently use the Rankin–Selberg transform of the exact zero mode in Collier–Perlmutter (2.25–2.27)). The L² hypothesis legitimises this orthogonality, and real analyticity would extend the exact neutral equality from any open cusp interval to all real y>0. The absolute summability bound then justifies taking each leading fixed-n coefficient through the sum, by the estimate above. It implies Σ_j w_j λ_j(n)=0 for all n≥1.

To show all weights vanish, let Ω be the compact countable-product space of closed bounded intervals containing the Hecke eigenvalues at primes. Associate to form j its point ω_j=(λ_j(p))_p. The signed finite measure μ=Σ_j w_j δ_(ω_j) annihilates the constant and each λ(n). The prime recurrence λ(p^(a+1))=λ(p)λ(p^a)−λ(p^(a−1)) and coprime multiplicativity imply every polynomial in finitely many prime coordinates is a finite linear combination of λ(n), including n=1. Thus μ annihilates the whole coordinate polynomial algebra. The algebra separates all points of Ω and contains constants; Stone–Weierstrass makes it uniformly dense in real C(Ω). Finite total variation then gives μ=0.

Distinct even level-one Hecke eigenforms define distinct points. For completeness one can avoid an extra multiplicity-one citation: equal prime coordinates imply identical Dirichlet series L(s) and same even completed functional equation (Balkanova et al. (2.2)). If r and r' were different up to sign, the gamma-factor quotient

    R(s) = Γ((s+ir)/2)Γ((s-ir)/2) / [Γ((s+ir')/2)Γ((s-ir')/2)]

would have to obey R(s)=R(1−s). The genuine unmatched numerator poles at s=−2ℓ±ir lie on the left and cannot match reflected poles on the right. For possible exceptional purely imaginary r with |Im r|<1/2 the same separation of left/right poles holds, excluding the constant mode. Consequently r=r' up to sign. Equal λ_j(n), r and parity now make the normalised Fourier expansions identical, so they are the same eigenform. As a result every singleton atom's weight is zero. Hence G=0, giving the exact full Eisenstein result, not just c_half=0.

This theorem does not assume an exact Hecke law on the physical F, unlike D382's one-prime rigidity result. It instead asks for exact neutral agreement, a controlled absolute spectral coefficient estimate, and *all* leading instanton charges. It is stronger than finite leading data but may be hard to use for a physical amplitude: opposite-charge sectors can produce neutral exponentially small contributions even when all perturbative coefficients agree; section 1 shows that every finite-action asymptotic test can miss neutral information. Neither the exact neutral equality nor absolute summability is a consequence of S-duality, nor is every physical leading instanton coefficient proved by G49. Therefore no physical c_half verdict. A concrete route is to compute the exact neutral difference including the instanton–anti-instanton contributions or derive the spectral moment estimate from a physical integral in the common source scheme; either would sharply clarify the possible use of this theorem. Alternatively, if exact nonzero neutral defect is proved, the continuous spectrum is directly related to it by Mellin transform and must not be discarded.

## Scope and source search

Searched the repo for Maass/cusp Fourier–Bessel half-power and spectral all-charge moment uniqueness (no direct match; D382 is closest). Checked original [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), §5 after (5.8), where the independent two-axiodilaton D-term precludes the usual six-point differential equation argument. Read [Balkanova, Huang and Södergren 1810.07991v2](https://arxiv.org/pdf/1810.07991v2), (2.2–6), for parity-specific Weyl and normalization; [Collier–Perlmutter 2201.05093](https://arxiv.org/pdf/2201.05093), §2 and §5.7, for spectral decomposition, Mellin neutral transform, and bounded Hecke coordinates; their arguments concern N=4 SYM Borel radii and special observables, not this D3 amplitude. [2309.00611](https://arxiv.org/html/2309.00611), (19–22), (70–72), treats a Weyl-based approximation for cusp correlations in 2d CFT random matrix statistics; our use of Weyl law is an asymptotic tail proof, not an assumed statistical replacement. [Dorigoni–Kleinschmidt 1903.09250](https://arxiv.org/abs/1903.09250) constructs Poincaré representations of IIB higher-derivative coefficients from actual inhomogeneous Laplace equations, with neutral instanton-pair sectors. That is not our invented flat seed and does not determine the unresolved physical D3 coefficient. Search variants on spectral superpositions, Poincaré seed asymptotics, exact neutral modes, Hecke moment uniqueness and S-duality surfaced these and related mathematical sources. Indexed GitHub and Zenodo searches for the same terms did not return a closer relevant construction; coverage is incomplete, and neither novelty nor publication readiness is claimed.

The accompanying `check_modular_cusp.py` passed all checks, including explicit real-domain Poincaré invariance, the extracted Fourier deformation, Gaussian kernel comparison, a Weyl-law proxy spectrum tail coefficient, and finite moment adjustment algebra. It does not compute physical string vertices or actual high Maass eigenvalue data. No new laboratory prediction or programme breakthrough follows.
