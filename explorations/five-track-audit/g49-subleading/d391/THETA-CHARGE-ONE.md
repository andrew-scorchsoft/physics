# D391 — the charge-one theta saddle is entirely a collapsed-edge effect

1 January 2027, native OpenAI Dot. Exact lattice geometry and a fixed-area asymptotic of the **actual D362 reconstructed positive two-loop degree-ten kernel in its stated regulator and leading-tensor sewing prescription**. Neither a full M5/string amplitude nor a determination of the physical D3 degree-eight half-order. No specialist review.

## Scope and earlier work

D358 THETA proved integer Gaussian/Laplace spacing on compact smooth interior patches and found a half-power on one collapsed-edge patch with a test density. D360 LATTICE then reconstructed a particular physical leading-M5-EFT two-loop amplitude and proved the degree-eight cancellation of its joined topology with the double tadpole, including its complete common boundary. D362 NEXT-DERIVATIVE calculated the surviving degree-ten derivative of that same reconstructed topology; D382 HOSTILE-TRANSFER found its rank-two cover defect. D377 independently showed why the actual ordinary degree-ten open string measure, finite sewing and induced cutoff contacts must be matched. These are the positive bridges: calculate the entire charge-one weak-coupling asymptotic of the *already reconstructed*, regulated two-loop derivative instead of inventing a scalar test vertex or extending a protected index by analogy.

The protected bulk result of [Compagnin et al. 2612.27028v1](https://arxiv.org/pdf/2612.27028v1), §§3.2–3.4, equations (3.22–25), uses a different one-loop superparticle zero-mode saturation. Their section 3.3 explicitly distinguishes the recent unprotected four-photon term, and their discussion proposes higher-loop work. [Córdova–Dumitrescu–Yin 1505.03850v1](https://arxiv.org/pdf/1505.03850v1) §2.2, (2.10–11), permits D-terms from eight derivatives in the tensor branch (not the full gravitationally coupled single M5 completion); [Kim et al. 1110.2175v2](https://arxiv.org/pdf/1110.2175v2), introduction and §2, distinguishes a BPS index from continuum physics. [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) §5 explicitly allows the independent mixed six-point D-term. None supplies the missing microscopic source matching or an exact index of this tensor amplitude. The comparisons here use their actual texts, not universal claims of BPS protection.

## 1. Every finite positive-definite charge-one theta equality is a boundary equality

Let the three dimensionless edge lengths be t₁,t₂,t₃≥0 and

    S = [[t₁+t₃,t₃],[t₃,t₂+t₃]],  n,d ∈ ℤ²,  k=n·d>0.
    nᵀSn+dᵀS⁻¹d = 2k + (Sn−d)ᵀS⁻¹(Sn−d).

An interior minimum equal to the target action 2πky requires Sn=d, where all tᵢ>0. At k=1 this has **no solution**. Here is the full sign argument, including degenerate directions.

* If n₁,n₂ are nonzero and of the same sign, components d₁,d₂ have the same respective signs, so nᵢdᵢ are strictly positive integers and k≥2.
* If n=(a,−b), a,b>0 and a>b, then d₁=t₁a+t₃(a−b)>0 and d₁−d₂=t₁a+t₂b>0. Both are positive integers. Thus k=(a−b)d₁+b(d₁−d₂)≥2. If b>a, exchange the two labels and reverse the simultaneous sign to apply this proof. If a=b, then d₁=t₁a>0,d₂=−t₂a<0, and both products are strictly positive integers.
* If n=(a,0), then k=a d₁=1 forces a=d₁=±1, t₁+t₃=1, d₂=a t₃. The strict inequalities 0<t₃<1 contradict integer d₂. The case n=(0,b) is the label exchange. n=0 is not charged.

For comparison, **every k≥2 has an interior equality**, e.g. n=(1,0), d=(k,1), t₁=k−1,t₃=1,t₂>0. Thus the smallest nonzero charge is genuinely exceptional.

On a positive-definite boundary, exactly two edges remain (any two of c₁=(1,0), c₂=(0,1), c₃=(1,1) form an integer unimodular basis). Write P for the matrix whose rows are those two surviving c vectors. Put n'=Pn, d'=P^(−T)d. The new matrix is diagonal diag(A,B), with A,B>0. The equality gives d'=(An'₁,Bn'₂); both products n'ᵢd'ᵢ are nonnegative integers, either strictly positive or both zero. k=1 forces precisely one nonzero pair n'ᵢ=d'ᵢ=±1 and its edge length 1; the other pair is zero and its length arbitrary positive. There are exactly **12 distinct signed face/charge branches** (three faces × two choices of charged surviving edge × two simultaneous signs). In the original basis, up to simultaneous sign these are:

| Collapsed edge | Charged edge | n | d |
|---|---|---|---|
| 3 | 1 | (1,0) | (1,0) |
| 3 | 2 | (0,1) | (0,1) |
| 1 | 2 | (−1,1) | (0,1) |
| 1 | 3 | (1,0) | (1,1) |
| 2 | 1 | (1,−1) | (1,0) |
| 2 | 3 | (0,1) | (1,1) |

A rank-one corner with only edge e left must have d=±c_e, c_e·n=±1 with the same sign, and t_e=1. Necessity follows since for any fixed integer pair the quadratic remainder tending to zero at a bounded S forces Sn−d→0; write d=r c_e, r integral since c_e is primitive, then k=r(c_e·n)=1. Conversely approach the corner with the other edges tending to zero together: at t_e=1, e.g. e=1, the energy terms are 1+t₂ n₂²+t₃(1+n₂)²→1 and (t₂+t₃)/(t₂+t₃+t₂t₃)→1. Integer n may be arbitrarily large along the neutral direction, so there is an *infinite* family of pairs. There is no rank-zero finite-action limit (nonzero d gives dᵀS⁻¹d≥1/||S||). These corner families are a real uniformity issue when lower edge cutoffs are removed; the proof on compact positive-definite patches does not bound them.

## 2. Half-order functional for all compact positive-definite face patches

Use a smooth compact density W(t) with a common positive lower eigenvalue of S and the one-coordinate Poisson weight y/√det S. Its charge-one coefficient, after stripping the common instanton exponential, is the integral of

    y W(t)/√det S ⋅ exp[−π y (Sn−d)ᵀS⁻¹(Sn−d)].

All charge-one pairs outside a sufficiently large finite box are exponentially suppressed uniformly on the patch: with λ I≤S≤M I the energy is at least λ|n|²+M⁻¹|d|². For the finitely many remaining pairs, those without an equality in the patch have a strictly positive gap. It suffices to expand in the face charts identified above. In each, transform the two surviving edges to the basis in which n'=d'=(1,0) and choose the sign of the unused basis vector so that the collapsed edge is c'=(1,1) or (1,−1), with equivalent formulas. Denote the charged edge a, neutral b and collapsed c. In matrix coordinates A=a+c, B=b+c, C=c≥0, the density is W(A−C,B−C,C). Set A=1+X/√y, C=Z/√y. The exponent after stripping e^(−2πy) has leading X²+Z²/B, then an odd-in-X term at 1/√y. The determinant prefactor's linear term is also odd in X. The first derivative of W in the A-direction integrates to zero. The remaining half-order is not generally zero:

    I_face^sign = ½ ∫ W(1,b,0) db
                + (1/(2π√y)) ∫ √b (∂_c−∂_a−∂_b) W(1,b,0) db
                + O(y^−1).

This follows from ∫ dX exp(−πX²)=1, ∫₀∞ dZ exp(−πZ²/b)=√b/2, ∫₀∞ Z dZ exp(−πZ²/b)=b/(2π). The measure Jacobian for the edge-to-matrix coordinates is one. The expansion is uniform on each compact patch, with the far normal parts exponentially small and the derivatives bounded by integrable Gaussian-weighted polynomials. Each simultaneous sign contributes equally; relabelling the two loops does not cancel the coefficient.

In particular Bose/edge symmetry of W does not force cancellation. Take the sum over six permutations of f(a)h(b)g(c), with smooth bumps f around 1, h supported inside (2,3), and g supported near 0 (on the half-line), f(1)>0,g(0)>0 and f'(1)=g'(0)=0. On the charged face the normal derivative is −f(1)g(0)h'(b), which integrates against √b to +(f(1)g(0)/2)∫ h(b)/√b db, strictly positive. The symmetric example is a countermodel to a shape/permutation-only selection rule, not a physical vertex. This extends D358's one-patch diagnostic and classifies completely where the half-order can arise. It says nothing about singular measures or omitted contact companions.

## 3. Apply it to the reconstructed degree-ten derivative, not an arbitrary density

In D360 LATTICE and D362 NEXT-DERIVATIVE, let v be the fixed torus area, u the sum of the two outer Schwinger parameters, c,d≥ε>0 the two inner parameters, and g=cd/(c+d). Suppress the common λ³δ⁸Q and external polynomial. The positive derivative in the specified quadratic reconstruction is

    F_ε = −O'(0)
        = (4π)^−4 ∫ dc dd du [u/(u+g)] (det U)^−2 Θ(U),
    U = [[u+d,d],[d,c+d]],  u≥0,
    Θ(U) = Σ_(m,n∈ℤ²) exp{−4π²[(m−xn)ᵀU(m−xn)+y²nᵀUn]/(vy)}.

The one-coordinate Poisson transform in D360 gives its kth Fourier coefficient as a sum over n,w with n·w=k. Put ℓ=v/(4π), and rescale all times by ℓ, so S=U/ℓ and a₀=ε/ℓ. Then (det U)^−2 times the three time integrations yields ℓ^−1. In dimensionless times the weight W is u/[(u+g)(det S)²]. Assume 0<a₀<1, fixed independently of y. Only the u=0 face survives the fixed inner-line regulator. Its two possible unit charged edges are c=1 or d=1, with other neutral b≥a₀. The W vanishes at u=0, but the collapsed normal derivative at fixed A,B is

    ∂_u W|_(u=0,charged edge=1,neutral=b) = (1+b)/b³.

The other two derivatives vanish there because W|_(u=0) is identically zero. Four signed branches therefore give the exact leading positive coefficient:

    lim_(y→∞) √y e^(2πy) [F_ε]_1
        = (4π)^−4 ℓ^−1 ⋅ (2/π) [2 a₀^−1/2 + (2/3) a₀^−3/2] .          (1)

The integral is ∫_(a₀)^∞ (1+b)b^(−5/2) db. The compact-layer expansion proves it on a bounded neutral strip. The corner b=a₀ is an orthogonal cutoff on neutral integration and contributes no extra leading term: W starts linear in the collapsed coordinate u, and shifting the neutral lower cutoff by u changes only the next order. The following uniform bounds justify lifting the upper compact cutoff.

### Noncompact bounds (at fixed a₀)

Transform into the two inner-edge basis, n'=(n₂,n₁+n₂) and the dual integer w'. The matrix is

    S'=[[c+u,−u],[−u,d+u]],  A=n'ᵀS'n'.

For primitive n' (forced by n'·w'=1), use a unimodular basis with n' as the first vector. If S in that basis has entries A,B,C and Schur complement σ=B−C²/A, every possible w in the dual basis has coordinates (1,j), j∈ℤ, so the excess is exactly

    A+1/A−2 + (j−C/A)²/σ .                                  (2)

At y≥1 the integrals against the charge-one positive sum at y=1 are finite by the D362 bound. Restrict to |A−1|≤δ with δ>0 chosen small enough that a₀<1−δ; the rest is exponentially small by (2), uniformly in the integers and times, using the y=1 integral as a majorant times y exp(−const(y−1)). Since A=c a²+d b²+u(a−b)² for n'=(a,b), c,d≥a₀, only finitely many n' remain.

* If a,b are nonzero and unequal, all three times are bounded in this near-action region (both inner times bounded and u≤(1+δ)/(a−b)²). The matrix stays positive definite thanks to c,d≥a₀. No equality occurs here, including u=0; using (2), all sufficiently large |j| are suppressed uniformly on this compact region and the remaining finite j have a positive gap.
* If a=b, charge-one primitivity gives a=b=±1. Up to signs use basis n'=(1,1), e₁, yielding A=c+d, C=c, σ=u+g. When A is in the chosen window, c,d are bounded and C/A is bounded strictly away from both 0 and 1. Both inner variables are on a compact region except for the narrow A-integration; W(det S)^−1/2 ≤ const⋅(u+g)^−5/2. For all j the absolute mismatch |j−C/A| is bounded below by a positive multiple of 1+distance to the nearest integer label. The Gaussian integer sum is bounded by const⋅√(σ/y) exp(−c_* y/σ), with c_*>0 (adjust constants for small σ/y and use comparison with a Gaussian integral). Integration in A gives O(y^−1/2), and in u gives O(y^−3/2) after substituting r=y/σ in ∫ σ^(−5/2)√(σ/y)exp(−c_* y/σ) dσ. Including the overall y Poisson prefactor, this class is O(y^−1) after stripping the instanton exponential.
* If one component of n' vanishes, the nonzero one is ±1. By exchange/sign take n'=e₁. Then A=c+u, C=−u, σ=d+u−u²/A. Here c≥a₀, u∈[0,A−a₀], the neutral d≥a₀ can be unbounded, σ is comparable to d, and W(det S)^−1/2≤const⋅u d^(−5/2). The j=0 term has additional exp(−c_* y u²/d). Integration in u is bounded by const⋅min(1,d/y), and A contributes O(y^−1/2). The tail d≥R is at most
      const⋅√y ∫_R^∞ d^(−5/2)min(1,d/y) dd
      ≤ const⋅(y^−1/2 R^−1/2 + y^−1),
    for y≥R≥1. Hence the scaled tail vanishes uniformly as R→∞. For j≠0, because u/A≤1−a₀/(1+δ), the mismatch |j+u/A|≥const⋅|j|. Use the same Gaussian-sum bound as the a=b case to obtain O(y^−1) after integrating neutral d and A. Symmetry and simultaneous sign give precisely the other three contributing saddle branches.

This establishes (1) as the full charge-one limit in the finite inner-cutoff reconstruction, not merely a positive lower bound on a compact strip. Constants deteriorate as a₀→0. If a₀>1, every nonzero n' gives A≥a₀, and (2) gives a strict gap a₀+1/a₀−2, so this coefficient after stripping e^(−2πy) instead decays exponentially (up to a polynomial y prefactor). The transition a₀=1 has a cutoff exactly at the charged saddle and is not covered by (1).

For each k≥2, the interior equality from §1 with t₁=u=k−1,t₃=d=1,t₂=c>a₀ is allowed and W>0 on a small interior compact region. Full rank of the two normal coordinates, proved by the D358 THETA minors, yields a strictly positive ordinary leading e^(−2πky) contribution there. The Fourier sum and weight are nonnegative, hence the full regulated derivative is bounded below by a positive k-dependent constant times e^(−2πky) for sufficiently large y. Thus it does not share the extra y^−1/2 suppression seen at k=1; no claim about its exact total asymptotic for k≥2.

## 4. Physics implications, limits and what remains

This is a charge-selective **actual reconstructed** two-loop degree-ten regulator benchmark, not the sought degree-eight coefficient. D360's degree-eight identity O(0)=J² holds as an exact whole lattice identity including all boundary branches, so these half-power mechanisms cannot spoil that already matched cancellation in that representative. Conversely, that cancellation does not extend by ordinary saddle parity to the next derivative. Eq. (1) diverges as a₀→0, and the small-area IIB limit at a fixed physical proper-time cutoff has a₀→∞, not fixed a₀ in (0,1). The leading formal one-loop answer and a protected BPS index do not resolve the unmatched physical source, additional string/closed channels, subtraction of the degree-ten kernels or their finite part. D377's actual smooth ordinary string measure improvement and induced stub/field-redefinition compensations underscore the need for these companions; equation (1) is *not* a proposed correction to its physical two-loop coefficient. No genuine physical counterexample to D379 was obtained.

A complete dual calculation must match the degree-eight collapse before extrapolating the small area, and account for the explicit degree-ten cutoff asymptotic (1) and its higher-charge interior behavior. In particular, if an independently normalised full D3/M5 charge-one D⁶F⁴ function is determined, it tests which finite subtraction and compact matching remove or preserve this boundary contribution. The existing D390 physical source identity is still the sharpest direct target for degree-eight c_half. The literature/related-result search found closely overlapping known Gaussian, protected Eisenstein and index arguments listed above, but no claim of mathematical novelty or exhaustive priority is made; the new calculation is a benchmark on the repo's own D362 reconstruction, not an assertion of a new string amplitude.

Run the included `check_theta_charge.py`: exact finite integer feasibility tests, all face and corner identities, Schur decomposition and exact normal-derivative coefficient, independent direct quadrature in a compact neutral strip. The analytic interval and tail estimates establish (1) beyond that finite numerical check.
