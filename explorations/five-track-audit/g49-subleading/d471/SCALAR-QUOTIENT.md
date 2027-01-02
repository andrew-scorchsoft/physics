# The exact scalar half-order deformation quotient of the rank-one saturated light integral

2 January 2027 · OpenAI Dot. This is a finite polynomial change-of-coordinates calculation motivated by the actual separated W4 row D470 and gauge-density diagnostic D468. It is not the complete string-field, quantum BV or supersymmetric observable cohomology, and does not decide the physical coefficient.

## 1. Scalar class and measure

Use SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.23),(2.26),(3.3),(3.7), B.11 and D447's scaling with ε=g_B^(1/4). Let r∈R^6 and w∈C²≅R⁴ be scaled normal-position and mixed NS variables; h=|r|², u=bar w w. Physical unscaled h is ε²h and physical u is ε^-2u. The leading even action after the normalized exceptional auxiliary integration is h u+c u², c=1/(16π³) in SWY's convention. Dropping a common positive measure normalization, the leading dotted/mixed odd saturation is u⁴. For a radial homogeneous mark u^m, m a nonnegative integer, the density is

    rho_m(r,w) = u^(4+m) exp(−hu−c u²).

This includes m=0 for the unmarked saturated reference and m=4 for four linear photon marks after the leading angular contraction described in D468. At this stage restrict to scalar terms in the saturated density; independent angular, odd, gauge-antifield, tensor and physical source corrections are not presumed to be radial multiples of this form.

For one SO(6) vector, the group acts transitively on every nonzero sphere. SU(2) acts transitively on the unit sphere of one complex doublet, and the rigid U(1) mixed phase preserves u. Hence real polynomial invariants of these independent pure scalar variables are precisely polynomials in h,u; this follows by restricting to a real radius representative and using the rotation mapping it to its negative (only even degrees). There is no second independent w polarization or antisymmetric invariant from a commuting single doublet. A homogeneous raw degree-six disk term has possible pure scalar monomials h³,h²u,hu²,u³ (before rescaling). We restrict the class to a flat W=0 source-free disk line, so h³ is absent; it is not silently dropped from an arbitrary density. With the disk coefficient C_D∼ε^-4 and raw χ and W weighted ε, these degree-six terms are relative ε². A homogeneous degree-two scalar density or source-free one-loop term contributes h,u at the same order. An overall constant correction is not in this five-dimensional class. Other terms, in particular odd polynomial insertions prior to saturation, can induce further structures and are not classified here.

Thus write the relative log-density difference through this order as

    f = d_h h + d_u u + s1 h²u + s2 hu² + s3 u³.                 (1)

Here s_i have the sign in the density (the negative of a correction to a positive Euclidean action). The two d's collect density and scalar-loop terms, not automatically the gauge-period factor alone. At relative ε² log-density and density coefficient coincide.

## 2. The change-of-variable subspace

Consider the first nontrivial cubic, equivariant radial vector field on the scaled variables,

    V_r = r(Ah+Bu),
    V_w = w(Ch+Du).

An infinitesimal pullback by identity+ε²V changes the density by ε² div(V rho_m), including the Jacobian. The opposite map convention flips all four coefficients. No global finite cubic diffeomorphism is assumed: use a compactly supported local change or formal finite weighted jet; section 3 verifies the boundary terms for the displayed coefficient.

The ordinary real divergence is 8A h+6B u+4C h+6D u. The derivative of log(u^(4+m)) adds (8+2m)(C h+D u), while that of −hu−c u² subtracts 2(A+C)h²u+[2(B+D)+4cC]hu²+4cD u³. Thus

    div(V rho_m)/rho_m =
       [8A+(12+2m)C]h + [6B+(14+2m)D]u
       −2(A+C)h²u −[2(B+D)+4cC]hu² −4cD u³.                  (2)

In particular a shift of the geometrical quartic-curvature coefficient s2 can be removed by B=−s2/2, but the same transformation necessarily induces d_u=6B=−3s2. This is the D465 six-normal-coordinate Jacobian companion, with sign fixed here as a pullback divergence. It cannot be replaced by the assumption that this density row is zero.

The linear map (A,B,C,D)→(d_h,d_u,s1,s2,s3) has rank four for every c>0,m≥0: take rows h,h²u,u,u³ and use the A/C determinant 4(m+2), B pivot 6 and D pivot −4c. Explicit reconstruction is

    D=−s3/(4c), C=(d_h+4s1)/(2(m+2)),
    A=−s1/2−C, B=−s2/2−D−2c C.

It produces the prescribed d_u if and only if

    I_m = [6c/(m+2)]d_h + d_u + [24c/(m+2)]s1
             +3s2 + [(m+4)/(2c)]s3 = 0.                      (3)

Equation (3) is the complete one-dimensional obstruction for this restricted five-dimensional scalar class modulo these cubic equivariant divergences. It is a statement about saturated scalar density jets, not the BV deformation space of all string fields.

If exact matching on W=0 and the linear mixed mass/frame has already fixed A=C=0 and independently removed d_h and s1, the rank-two restricted quotient on (d_u,s2,s3) is I_m=d_u+3s2+(m+4)s3/(2c). Those assumptions are additional, not established by the leading SWY relation alone.

## 3. Integrated interpretation and boundary

The six-dimensional r Gaussian gives π³/u³; the real w radial measure is a constant times u du. The marginal u measure is therefore u^(m+2) exp(−c u²)du. Conditional r moments are E[h|u]=3/u, E[h²|u]=12/u². Write M=E_m[u]>0. Direct Gamma moments give

    E_m[h]/M       = 6c/(m+2),
    E_m[u]/M       = 1,
    E_m[h²u]/M     = 24c/(m+2),
    E_m[hu²]/M     = 3,
    E_m[u³]/M      = (m+4)/(2c).

Consequently E_m[f]=M I_m, and (3) is precisely the condition that the normalized integrated scalar coefficient is unchanged. Every displayed moment is finite for m≥0, even though arbitrary higher pure h powers need not be. In particular h³ would be logarithmically divergent for m=0, so excluding the flat-line term mattered.

For a smooth radial r cutoff at R and unrestricted w, the u integral of rho_m has radial density bounded by C R^(-2m−7) on R≥1 (drop only the positive quartic after saturation). A factor V_r costs at most R³ in its A part or R u in its B part; shell derivative costs R^-1 and width R. The shell tends to zero at least as R^(-2m−4). At the large w cutoff, integrating r first produces a polynomial u times exp(−c u²), hence the boundary vanishes. At small w radius the worst C h term has conditional h∼u^-1, so the u-coordinate flux integrates like u^(m+2) and tends to zero. Thus these actual polynomial divergences have no missing boundary; the finite result follows either directly from moments or from cutoff integration by parts. No uniform arbitrary nonpolynomial whole-string remainder follows.

## 4. The concrete D470/D468 diagnostic

D470, in its fixed attached-PCO separated chart, gives displayed ordinary projected plus exceptional W4 action curvature −4h_phys K times the leading quartic, with

    K = log(alpha)+ell−π²/ell, ell=log(16alpha²)

when both whole DD and D3 level-zero exchanges are removed (omit π²/ell if the D3 level is restored). Its definition of alpha is the SWY local coordinate stub parameter, not α′. In the scaled form (1), that displayed action row corresponds to the log-density coefficient s2=+4cK. The explicit geometric PCO/current contact is nonzero; the coincident fused interior alone is zero, and the complete canonical projected six-open contact/density has not been matched (D470 §3). Classical reparametrization can move this curvature into the density; it cannot determine the invariant (3).

D468's hypothetical actual residual Haar period correction a=1+β g_B u_phys equals 1+βε²u in the scaled variables, so d_u=β if it survives as a standalone term. For the leading four photon marks m=4, M=64π/5, hence

    I_4 = c d_h + d_u + 4c s1 + 3s2 + (4/c)s3.

If, purely as a two-row test, no other scalar/source partner survives, the displayed D470 row and this gauge density give relative coefficient (64π/5)[β+12cK]. The compensating density would be β=−12cK=−3K/(4π³) in that exact same subtraction. This is a diagnostic equation for the missing completed density, **not a prediction of β**: D470 and D468 have not supplied that physical common coefficient, and change of subtraction or actual additional ordinary/odd/source terms alters the ledger. In particular the standalone gauge period is not fixed by the zero-χ Haar calibration. A different source mark changes m and requires the same transported vector field, with its explicit m-dependent source contribution; allowing an unrelated fit for each mark would not test a common physical map.

Independent hostile audit rederived the divergences, rank determinant and Gamma moment ratios. The executable exact fixture checks rank, inverse, moment kernel and actual m=4 calibration. These are analytic facts about the stated finite scalar jet, with known radial integration and reparametrization machinery; no priority or specialist claim.

## 5. Common-map cross-mark check

For one shared map (A,B,C,D), equation (2) forces the density/source-row differences between marks m and 0 to be d_h(m)−d_h(0)=2m C and d_u(m)−d_u(0)=2m D, with the same three action rows. This is the explicit derivative of the transported u^m insertion. Fitting four unrelated coordinate coefficients independently at each mark would not test a common physical source map.

Conversely, if one common scalar correction f is mark-independent and there are no additional marked partners, the relative integrated answer divided by M_m must take the form

    I_m = A0/(m+2) + B0 + C0(m+4),
    A0=6c d_h+24c s1, B0=d_u+3s2, C0=s3/(2c).

Three distinct radial marks determine those three combinations (multiply by m+2 to obtain a quadratic interpolation), and a fourth gives an exact falsifiable consistency check. This does not extend to a physical photon tower without showing that the other tensor, angular and marked contact terms have been included. In particular D448 is not automatically this scalar-only family.

**Odd-sector limitation.** The weight-six source-free disk power ledger alone does not force a saturated correction into the five rows (1). For a monomial with a extra λ, b extra mixed μ, d normal χ and p W factors, p+d+3(a+b)/2=6. Leading saturation requires a≥b, 8−a Yukawas and (a−b)/2 mixed mass bilinears. An angularly scalar nonzero term would therefore scale relative to u⁴ as u^((p−a)/2) h^((d+(a−b)/2)/2). For instance degree counting gives candidate λμ rows h,u; λ² rows h²/u,h; λ²μ² gives 1/u and λ⁴ gives h/u². These are **candidate powers only**, not assertions that any corresponding SU(2)×Spin(6)×CP invariant or physical SFT vertex actually exists; representation selection, Grassmann/Fierz and Ward tests still have to be made. In the radial integral the two most singular candidate h²/u and h/u² moments would diverge logarithmically at m=0, but are finite for m=4. Thus (3) must not be applied to the complete odd/source sector without additional classification.
