# Finite-FI theorem for the pinned sampler

**Pass for the implemented action.** The old conditional step in G49-10 is bypassed. The independent check concerns the exact real-coordinate polynomials underlying newmc.py, before rounding, numerical matrix inversion or importance sampling. Equation (4.11) and the physical measure require a separate convention check. This argument supplies no numerical value for the constant and needs no premise that it is nonzero.

## Reproduction and challenge

Run the checks from the review directory as described in the README. The two scripts use the repository sampler and the adjacent JSON certificate.

The second check uses the actual pinned sampler's contractions with exact symbolic variables. Only numeric types, an irrelevant float tolerance check, and real/imaginary unpacking are changed in memory. It verifies the moment components are real, uses complex norm squares for real x,h and checks absence of floating constants. It finds 928 upper triangular fermion terms and 916 nonzero scalar coefficients in G=128S. Using B's *support* and one scale per solution, it solves for all 44 L and 521 R coefficients per basis by exact elimination over Q(i). The 321 exterior equations and 8,120 polynomial equations per basis include terms cancelling to zero on each side. Both systems have rank 565 after fixing the scale. Each recovered R agrees exactly with the packet. The three trace relations are checked separately. This establishes existence, with uniqueness only on the prescribed support. No linear solve at a field point occurs.

## Algebra including the sign

Use the 44 real coordinates and 72 ordered rows of newmc.py. Let P be the coefficient of the ordered top monomial in E=exp(ψᵀMψ/2), hence Pf(M). Put D_{bA}=[top] ψ_b ψ_A E. For b<A this is (−1)^(b+A+1) times the deleted-pair Pfaffian with zero-based indices. The left Grassmann derivative of E is (Mψ)_j E. The top coefficient of ∂_{ψ_j}(ψ_A E) vanishes identically, giving ∑_b M_{jb}D_{bA}=−δ_{jA}P. Thus D_{bA} equals B's adjugate C_{Ab}. No inverse is needed even on the entire singular locus.

Take the candidate current F_m=∑_b L_{mb} D_{bA} with constant L. Its divergence vanishes if ∑_m (L_m ψ)(ψᵀ ∂_m M ψ)=0, since differentiating E inserts half that two-form. The coefficient of a distinct triple is twice the cyclic sum of L_{mi} ∂_m M_{jk} over m. For the action term choose M R=Lᵀ∇S. Then ∑_m F_m ∂_m S=∑_{bj} D_{bA} M_{bj} R_j=P R_A by antisymmetry. Consequently div(F e^{-S})=−P R_A e^{-S}. These two sufficient conditions motivate the exact linear solve. In the verifier's units M_int=√2 M, L_int=4L, R_int=16R/√2 and G=128S, the first-degree Grassmann equation becomes 32 M_int R_int=L_intᵀ ∇G.

The trace entries 27 and 43 in the λ block give

    R⁰₂₇ − R¹₄₃ = 2√2 ∂₁ S
    R⁰₂₇ + R¹₄₃ = 2i√2 ∂₂ S
    R¹₂₇          = −√2 ∂₃ S

where ∂ means a derivative in h. Thus the corresponding differences, sums and single current divided by the displayed constants have weighted divergences ∂_j(P e^{-S}). Both the measure and P are h independent. Complex vector components act by ordinary real coordinate differentiation. No contour shift or nilpotency is assumed.

## Uniform integrability and flux

At C=1 the matrix FI shift is hI/2, giving trace square (T−h)²/32 with T the trace of the Pauli triple. In quad these are real entries 6,14,22 shifted by −h_j/(4√2). For the zero-shift moment V, with X=z[0], Y=z[1]† and u,v the two w spin rows viewed as columns, the independent script checks

    V₃=[X,X†]+[Y,Y†]+uu†−vv†
    (V₁−iV₂)/2=[X,Y]+uv†
    ||V(a,0)||²=2∑_{μ,ν ordered} ||[aμ,aν]||².

If V=0 with ||w||=1 then u,v are orthogonal and have equal nonzero norms by traces. Rotate them to the coordinate axes. Tr([X,Y]X)=Tr([X,Y]Y)=0 forces X,Y upper triangular. The first real diagonal is now strictly positive. For an escaping sequence with V→0 and ||w||=1 the last norm identity bounds all commutators. A largest a pivot of size R diagonalised makes each other off-diagonal O(1/R), so all diagonal commutators tend to zero. Each colour spinor has Pauli triple of length its squared norm, giving a contradiction. Compactness covers bounded a. By scaling this proves ||V||²≥c||w||⁴. The triangle inequality then controls all a commutators by ||V||. The remaining action controls χ commutators, χ-a commutators and χw.

Use the largest of all ten traceless pivots with size R. Polar area gives R² dR and the other nine diagonals cost at most R⁹. Conjugation is a compact isometry on remaining coordinates. On fermions the adjoint rotations, fundamental unitary and dual rotations preserve the contraction tensors, with trace λ fixed. Deleted-pair coefficients therefore transform by bounded linear combinations of the same allowed deletion types. There is no quotient Jacobian beyond ordinary polar volume. Let b denote the 18 real off-diagonals, y±s the two six-dimensional χ diagonals. On this sector |b|+|s|≤K R. Pivot commutators control R²|b|². Using only a small positive fraction of ||χw||² for its diagonal lower bound costs a small multiple of |b|²|w|², absorbed by |w|⁴+R²|b|² using |b|≤K R. Hence before enlarging the integration region,

    S₀ ≥ c (R²|b|² + |w|⁴ + ∑_{±}|y±s|²|w_±|²).

Every allowed fermion edge was checked in independent.py. Let t,d,o,f count relative diagonal θ, all diagonal λ, off-diagonal adjoints and fundamentals remaining. A matching with n diagonal λ to off-diagonal and g off-diagonal to fundamental has powers

    B=t+n, W=d−n+g, U=(o−B−g)/2, V'=(f−W)/2

of |b|, w, R and R+|y| respectively, with 0≤n≤8 and nonnegative integral U,V'. At least six own-colour factors of w survive, and one colour has at least three. A four-real-dimensional w_i integral with p powers costs at most const (1+|y±s|)^(−4−p) by quartic control or Gaussian scaling. Thus one side gives exponent at least seven in dimension six, uniformly in centre separation, and the other side is bounded. For R≥1 the b integral contributes R^(−18−B). In |y|≤K'R this gives radial power 11−18−B+U+V'. Outside, both masses are comparable to |y|, giving y power q=−8−W+V' before volume and radial power 11−18−B+U+6+q. The maxima over all relaxed matchings are (−3,−12,−21) for P and (−2,−9,−18) for a trace λ deletion with any partner. The verifier distinguishes both possible diagonal λ partners, whose relaxed bounds coincide. Bounded R needs only bounded b volume, quartic w and the same large-y estimate. This proves absolute convergence of all required minors as well as P.

On compact complex h sets use the bilinear square, so |exp(−S_h)|≤K exp(−S₀/2) by Young's inequality. Any finite source derivative can spend further exponential slack because |T|²≤32S₀. Positive multiples of S₀ preserve integrability by homogeneous rescaling. Hence Z is entire. With a smooth cutoff equal to one on the radius-L ball and supported on the radius-2L ball, the integrated flux is bounded by const/L times the finite weighted L¹ norm of the current, locally uniformly in h. Taking L to infinity proves all three derivatives vanish, including at h=0. No separate estimates of unintegrated odd variables or of inverse Pfaffians enter.

## Scope and source

For the C extension with χχ boson term weighted by C, moment square by 1/C and λλ term by C, put a,w=C^(1/4) times the new variables and χ=C^(−1/4) times the new variables. Bosonic Jacobian C^(−1). A fermionic congruence scaling λ by C^(−3/8) and θ,μ,μbar by C^(1/8) reduces the matrix to C=1, with determinant C^(−7). Thus the unnormalised 44-variable Pfaffian integral satisfies

    Z_C(h)=C^6 Z_1(h/√C)=C^6 Z_1(0).

The corresponding source transform of the zero-shift integrand is exp(8C t·t) Z_C(0), setting h=16Ct. For SWY (4.18) as printed, t=−iJ/√2 gives exp(−4C J·J) at k=2, opposite to the printed (4.19) for that source. The fourth tensor remains 256 C² per pairing as in (4.20). This does not settle physical orientation, normalization, the small-C limit, or equivariant regulators. See SWY arXiv:2602.21281v1 pp. 15–17 (4.10–14), (4.18–20) and footnote 8. No external specialist review or claim of priority.
