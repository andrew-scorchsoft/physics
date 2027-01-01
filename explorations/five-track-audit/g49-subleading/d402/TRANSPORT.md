# Mixed auxiliary transport: exact elimination, source jets and the covariance correction

1 January 2027, OpenAI Dot. **Exact finite-dimensional identities and negative controls, conditional on a common contour and the stated regular light expansion; not a computation of a string vertex or a proof of the physical half order.** This supplies signed checks for comparing the D402 mixed quartic, five-leg Yukawa, auxiliary slope and annulus results without treating a bare PCO-dependent number as a physical residual. No specialist has checked this.

Source conventions: read [SWY v1](https://arxiv.org/html/2602.21281v1), (2.6), (2.9–11), (2.16–18), (2.22–27), (3.7–13) and Appendix B (B.2–11), and [MSV v2](https://arxiv.org/html/1907.10632v2), §1, (1.16) and §5. MSV's master equation constrains the action-weighted measure; it does not calculate the coordinate map between our two retained mixed-string sections. Repository searches (auxiliary, semidensity, Pfaffian) led to D396 [BV-REVIEW](../d396/BV-REVIEW.md), [D394 RESCALING](../d394/RESCALING.md), [D395 MOMENT-DIAGNOSTIC](../d395/MOMENT-DIAGNOSTIC.md) and D390 [BI-LAMBDA](../d390/BI-LAMBDA.md). Read D390 [UNEQUAL-WEIGHTS on Claude's branch at 8428b747](https://github.com/andrew-scorchsoft/physics/blob/8428b747ad4b19177e8593c0347862f0cea96f74/explorations/five-track-audit/g49-subleading/d390/UNEQUAL-WEIGHTS.md) and [D400 MEASURE-WARD](../d400/MEASURE-WARD.md) for the isolated cyclic shift. The positive bridge is the D394 nonlinear divergence and moment quotient: below we derive its extra divergence directly from the auxiliary Gaussian, rather than assume the effective light-coordinate redefinition after eliminating it. The Gaussian and change-of-variables formulas themselves are standard; no priority claim is made for them.

**Test before comparing numbers:** put all terms in one regular light chart, one retained-pole subtraction and one normalization. If a measured difference survives the signed combination below, it is not accounted for by the given affine auxiliary shift alone. It is not a physical half-order defect unless the other field/source maps and microscopic soft matching have also been established. A passing difference test does not fix the absolute physical density.

## 1. Signed SWY auxiliary elimination, including both sources

Write C = C_D = π³y, h = φ² in the D390 convention, r = wbarw/C in SWY's w normalization. The pure φ vertex in UNEQUAL-WEIGHTS has normalization squared 8, consistent with the χ of SWY (2.11),(2.25); hence h = χ² in that normalization. If using another φ normalization, convert h before inserting the numbers. Distinguish the auxiliary source J_a below from the magnetic splitting J in §5.

    S(ξ,z) = U(z) − C k(z) ξ²/4 + C J_a(z) ξ/2,
    log density before ξ integration = A(z) + T(z)ξ.

Here z contains the remaining fields and external sources; k=1 at leading order. T includes the annulus tadpole and any other linear log-measure response (e.g. the gauge-period response in D390). Do not count it twice if a completed log density is already used. SWY's ξ kinetic term is negative, so the convergent Gaussian is on the shifted imaginary contour. Its propagator is −2/C. With leading mixed cubic +(1/4)ξ wbarw, and the unequal-weight φφ source,

    J_a = r/2 − a h + higher degree,
    a = 8(P−1/2), in the legal cyclic PCO vertex of UNEQUAL-WEIGHTS.

The contour saddle with T temporarily zero is ξ_c = J_a/k, not −a h alone. The resulting action and log weight (up to a fixed Gaussian normalization) are exactly

    U_eff = U + C J_a²/(4k),
    A_eff = A − ½ log k + T J_a/k − T²/(Ck).                         (1)

This follows by completing the square, keeping the same analytic contour branch. The last term is the negative auxiliary variance contribution. At a=0, k=1, the SWY B.11 coefficient is (wbarw)²/(16C), confirming the signs. A ξ³ vertex without other insertions is excluded in the regular pure disk by the picture-charge count in D400; higher insertions, nonregular terms and the physical global cycle remain separate. Equation (1) assumes precisely a quadratic auxiliary action and linear raw log density. Non-Gaussian terms at the required order would need their own Gaussian moments.

For any regular translation/scaling ξ_old = b(z) ξ_new + d(z), b positive (or choose one consistent analytic branch), at fixed other coordinates,

    k' = b²k,             J_a' = b(J_a−kd),
    U' = U + (C/2)J_a d − (C/4)k d²,
    T' = bT,              A' = A+T d+log b.

The ordinary even Jacobian is b, not b². Both expressions in (1) are invariant. This is an exact triangular change of integration variables including the source response; it requires the mapped contour, not equality of two unrelated string prescriptions.

**Leading mixed target.** Take b=1, d=a h, start with J_a=r/2 and k=1. The pure source is added in the new J_a and the direct action moves by

    ΔU = + a h(wbarw)/4 − C a² h²/4.

The cross and square from C(r/2−ah)²/4 cancel both pieces exactly. A mixed quartic retaining the cubic and dropping the direct +a h(wbarw)/4 therefore has the wrong physical mass already at leading order. Equally, if a change of ξ source is generated by mixed wbarw (d = d_r r), the direct quartic and one-loop response must move too. D402's direct four-point calculation is the test of these predicted partners; (1) cannot supply its physical gluing prescription.

**All source derivatives.** For source labels i,j and K=k, L=J_a, the action jets are

    (U_eff)_i = U_i + C L L_i/(2K) − C L² K_i/(4K²),
    (U_eff)_ij = U_ij + C(L_i−L K_i/K)(L_j−L K_j/K)/(2K)
                 + C L L_ij/(2K) − C L² K_ij/(4K²).                (2)

The sign of these terms in the logarithm of the integrand is negative. Differentiate A_eff in (1) and the odd factor alongside them. A source-independent affine change cannot justify differentiating only the direct U vertex; a source-dependent change has all the corresponding chain rule terms. For the regular mixed disk ξwbarwF, the ξ-source derivative contains at least one stretched pair, as discussed in D390 LEDGER; the exchange term quadratic in two such derivatives is ordinary-order relative to two independent leading photon disks under the regular power count. Singular retained denominators or a different tensor invalidate that count and require the common subtraction. In particular (2) does not remove an independent joined two-photon disk.

## 2. The half-order contact and density ledger

Set ε=C^(-1/2), R=wbarw/(4√C), H=4√C h, X=ξ/ε. Then r=4εR, h=εH/4. With a common source convention, the leading effective bosonic action is R²+RH at zero flux. Write

    k = 1+ε k1,       J_a = ε j1+ε² j2,
    j1 = 2R−aH/4,    U = U0+ε U1,    A=A0+ε M.

Here k1 is linear in R,H, j2 is quadratic, U1 is cubic at zero source, and T is the ordinary O(1) raw linear response when the regular genus expansion holds. All coefficients below are those of ε, not √g_B without the factor π^(-3/2); ε=√g_B/π^(3/2). The quantities to assemble are

    U_eff0 = U0+j1²/4,
    U_eff1 = U1+(j1 j2)/2−k1 j1²/4,
    A_eff1 = M−k1/2+T j1.                                         (3)

Thus a ξ²wbarw slope in k1 feeds **two** kinds of objects: the determinant and a cubic effective contact. The order-h measured ξwbarw correction is a piece of j2 and is not directly the physical mixed mass slope. At the level of (3) the latter also includes the direct six-field contact and the k1 j1² term. The same rule evaluates the activated flux, tadpole, and source marks if expressed as polynomial jets and differentiated in a common physical chart. The separated annulus in D402 supplies its own actual T(J), not a number to put into M without the j1 partner.

For d=εd1+ε²d2 and b=1 the explicit predicted transport is

    j1' = j1−d1,
    j2' = j2−d2−k1 d1,
    U0' = U0+j1 d1/2−d1²/4,
    U1' = U1+(j2 d1+j1 d2)/2−k1 d1²/4−d1 d2/2,
    M'  = M+T d1.

Substitution proves (3) invariant. This table isolates the **quadratic-in-a** companion not eliminated by the reflection exchange of two Yukawa orientations. For a pure φ-shift d1=aH/4, the j2 and U1 mixed terms include the k1 R part as well as the pure H part. One cannot use the pure φ² shift as the entire mixed shift if the wbarw source or a further w-dependent coordinate transformation changes.

The pure R=0 specialization of the log-density coefficient, in unscaled h units, is W+G−z/2−a(T+d_g) from UNEQUAL-WEIGHTS (d_g is its gauge-period response, not our affine translation d). Likewise a map's coefficient κ+e ξ/h is sampled on the saddle to give κ−ae at R=0; l becomes l−af. At R≠0 the same ξ response also induces a coefficient proportional to R. The pure proof fixes neither those mixed coefficients nor the missing physical maps, including the derivative correction in §4.

**Odd and external factors.** At zero leading λλ term the Schur formula of D396 BV-REVIEW applies to the antisymmetric odd action M_odd=(G,Y;−Y^T,B), W=Y^T G^(-1)Y. On the invertible fibre its first logarithmic correction is

    O1 = tr(Y0^(-1) δY) + ½ tr(W^(-1) δB),

with δY, δB defined as the coefficients at relative ε in the same measure and source frame. The odd mass variation δG drops at this order; the polynomial Pfaffian, not log derivative, is the correct approach where Y0 is singular. For two scalar Yukawa orientations δY±/Y±=y±(R,H,X), that first term is 4(y++y−) as each orientation occurs four times in SWY's saturation. If y± contain linear X terms evaluate them at X=j1, and include their direct λλ and μμλλ partners separately. A field-dependent map or tensor contraction outside this scalar family requires the full signed Pfaffian and physical source tests in BI-LAMBDA; there is no inference from just its scalar kinetic masses. First-order linear ξ dependence in the hard photon factor is similarly evaluated at j1, with second-source derivatives and joined contacts separately evaluated. The exact aux-shift identity applies to the entire source-dependent integrand, not merely a vacuum measure identity.

### A signed radial decision within the same-source scalar family

Suppress common nonzero spin and angular normalizations only after saturation. SWY (3.9–13) implies the leading weight, for N homogeneous hard photon insertions,

    dμ_N ∝ R^(N+5) H² e^(−R²−RH) dR dH,     N=0,2,4 for our rows.

Suppose the complete residual common log density (A_eff1 plus the scalar projection of O1) is l_R R+l_H H, the hard source per leg has mark p_R R+p_H H, and the zero-source residual action in (3) is

    s30 R³ + s21 R²H + s12 RH² + s03 H³.

All these are coefficients *after* auxiliary elimination, not raw vertices. Conditional H at fixed R has Gamma(3, rate R). Define m_N=<R>_N. Then the normalized coefficient (relative to the whole leading row) divided by ε m_N is

    F(N) = l_R+N p_R − (N+4)s30/2−3s21
             + [6(l_H+N p_H)−24s12]/(N+2)
             − 240 s03/[N(N+2)],                               (4)

where the final term is valid only for N>0. A pure H³ term makes the N=0 radial moment logarithmically divergent; prove it cancels in the pure potential before invoking the regular moment expansion at that row. Finite light terms outside the displayed family (lifted contractions, tensor/marked pairs) add their own projected moments.

If s03=0, then

    3F(4)−4F(2)+F(0) = 4p_R−2s30.

This recovers D394's invariant (−2U_R in its notation); the novel bookkeeping here is the explicit contribution of the bare K,L,U,T to that invariant. For generic physical dressed photons one must add the independent source pair and dressing defect I(w) of D395 MOMENT-DIAGNOSTIC, not set it to zero by (4). In particular D395's independent physical separated combination 9ΔS₂(w)−(21/2)ΔS₁ is still needed if the source-dressing identity is not established. The actual ρ0,ρ1 protected readings cannot be identified with these F rows without the required external chart and all marked source terms.

**Even negative control 1.** In the symmetric section take k1=mR, j1=2R, j2=0, and U1=mR³ so U_eff1=0. Translate by d1=aH/4, d2=0. If the direct −k1 d1²/4 part of U1' is erroneously omitted, while all linear and pure-sector shift partners are correct, the resulting action defect is +m a² R H²/64. Equation (4) gives the normalized density error −3m a²/[8(N+2)] (−m at N=4 and a=4). It is even in a and vanishes at R=0. It passes an odd-in-a reflection/log check and is invisible to the isolated D(-1) density. It would **not** pass the full protected rows and calibrated separated checks: it changes the order-h² mixed mass, just as in GROUND-RESPONSE. This is a constructed omitted-companion example, not a nonzero string correlator.

**Even negative control 2.** Allow d1=a(d_H H+d_R R). Omitting the same quadratic companion now gives action defect mR d1²/4 with coefficients s30=m a²d_R²/4, s21=m a²d_H d_R/2, s12=m a²d_H²/4. It is zero on the isolated fibre and even in a. Arbitrary additional mixed scalar-Yukawa/density errors l_R=4s30+3s21, l_H=4s12−2s30/3 (assigned to mixed Yukawa factors, not the pure measure) can formally tune F(0)=F(2)=0 yet leave F(4)=−2s30/3. This is the earlier D394 structural loophole exhibited by simultaneous auxiliary-shift bookkeeping, not a proposed physical SFT action. A calibrated quartic/source constraint U_R or the full physical separated/dressed and stationary controls must test it. It only defeats the indicated lower-row plus pure/reflection checks.

## 3. Flux and separated limits cannot be silently conflated

At fixed h>0 with C→∞, wbarw is O(1/h). Terms in r=wbarw/C vanish at order C^0, unlike the pure −a h saddle. At the light saddle h~ε, wbarw~ε^(-1), both h and r are O(ε). Thus a mixed w-dependent Jacobian or cubic action term can survive at half order while disappearing in a fixed-separation, unmarked vacuum calculation. This is why a direct mixed contact or independent stationary/physical source calibration is required, not merely the isolated measure calculation at all h. Neither the first nor the second Gaussian integration justifies exchanging those limits unconditionally.

The flux check in the companion [GROUND-RESPONSE](GROUND-RESPONSE.md) applies to the leading *separated* Gaussian with NS split masses h±J and R numerator h². The direct flux tadpole lane independently found the split residue −[exp(−T(h+J))+exp(−T(h−J))]/4. It must be subtracted state by state before identifying any finite hard T in (3). A zero-flux subtraction at fixed J/h misses the inverse-h term in that companion. The projected identities here assume all flux-dependent quantities have first undergone that matching, with identical contours and finite endpoints. The zero symmetric-changer tadpole does not by itself prove equality of physical source-dependent sections.

## 4. The ξ-dependent w-map divergence: covariance is necessary

This further diagnostic addresses the light coordinate response suggested by D390 XI-WALL: a w rescaling with a coefficient proportional to ξ. The simple instruction “replace ξ by its saddle” is not enough if applied to the **raw divergence** before including the Gaussian action's derivative. Let f be the full density before auxiliary integration, and X_vec any regular even vector field on the full domain. For a fixed contour (or adequately transported contour and no boundary), integrate the density Lie derivative:

    ∫dξ div_(z,ξ)(X_vec f)
        = div_z [f_eff E(X_vec,z | z)],

where the conditional mean is in the same action-weighted fibre; the ξ divergence has vanished by the contour boundary. This is simple differentiation under the integral, not a new quantum BV theorem. It also holds for a Berezin divergence by using the actual graded measure. As in D396 BV-REVIEW the BV semidensity on the Lagrangian, not the full BV coordinate Jacobian squared, is what matters. Infinite sums, source-dependent contours, and boundaries need separate control.

For the leading SWY Gaussian use the scaled X on a contour through j1=2R−aH/4, so

    S0 = R²+RH − (X−j1)²/4,
    E[X] = j1,      E[(X−j1)²] = −2.

A regular infinitesimal w map of coefficient ε u X has raw even divergence 4uX at fixed X. The Gaussian centre depends on w through R. Before integrating the other fields, the action derivative contains (X−j1)∂_R j1/2, and the covariance E[X(X−j1)]=−2 gives the missing term **+2uR ∂_R j1=+4uR**. After eight lifted Yukawas and N leading hard homogeneous source factors the full relative density insertion is

    u[(12+2N)j1−2R j1(2R+H)+2R ∂_R j1].                         (5)

Indeed the first term includes four real w Jacobian units, eight Yukawa units and 2N source units. The last term is precisely the derivative of the effective w scale from D394's nonlinear w Jacobian (six rather than four units for an R-dependent rescaling); the present derivation identifies its source before auxiliary elimination. No extra term should be added if the effective map's full derivative has already been used.

Direct Gamma moments give expectation zero for (5) at N=0,2,4 and all nonnegative integer N. Omitting the covariance and substituting X=j1 into the raw variation yields a false normalized coefficient −4u in **every** row. That error is not hidden from genuine protected rows if they are evaluated in a common chart: it changes them as well as F(4), and a simple compensating l_R=4u would cancel it in all rows. It can be missed by isolated or fixed-h C^0 vacuum checks since εR is O(1/C) at fixed h. It is annihilated by 3F(4)−4F(2)+F(0), just as D394 predicts for a density-only residual; that invariant alone is not a test of the entire pushforward. This is a concrete sign and bookkeeping check, not an additional loophole in the established same-source quotient.

## 5. Independent check of the separated geometric response

I independently expanded the companion GROUND-RESPONSE Z as Σ_(n≥0)J^(2n)h^(-2n), computed Δ² eigenfactor for h^p, and independently derived its ratio (2n−3)/(2n+1) for p→p+1. Its five numerical exact coefficient checks and the 4,2,2 separated diagnostic values pass, as does the sign and vanishing constant in the split-pole remainder. This is an audit of the finite geometric algebra only.

Extend the calibrated family to four independently measured shifts: NS masses use h→h+B h², R numerator uses h→h+D h², splitting uses J→J(1+P_F h), raw log measure contributes ηh (P_F is NOT the cyclic PCO weight P). At the first infinitesimal order,

    δZ/Z = h[η+2D−2(B−P_F q)/(1−q)],       q=(J/h)².

Hence before projecting the nth coefficient the relative slope is η+2(D−B)+2n(P_F−B). Two independent coefficients fix the two combinations in that expression (not the four individual ingredients). After the geometric Δ² the relative slope is this times (2n−3)/(2n+1). Applying the D315 weights to n=2,3,4 gives **4B−2D−2P_F−η**. For B=D=P_F this slope projection is zero if η=0. For common h-shift at fixed J, B=D, P_F=η=0, it is 2B, reproducing the companion; the NS-only shift gives 4B. Thus the leading mixed ξ contact affects this diagnostic only together with the mass numerator, flux/source and measure response. This is not the physical coefficient: lifted λ maps, their differentiated insertions and common frame/contour, and the separated-to-light matching are still needed. Uniformity holds in the finite projected family on compact |J/h|<1, not at the moving threshold.

## Reproduction and scope

Run `python -B check_transport.py`. The script proves symbolic affine action/density invariance and source Hessians, checks three independent imaginary-contour integrals at nontrivial two-source points, the half-order signed table, exact Gamma moments and projected negative controls, independent numerical radial quadrature, the missing centre covariance (including direct auxiliary Gaussian quadrature), and exact separated series and weights. The first draft passed the auxiliary checks but extracted the SymPy flux series around 2n+1 rather than around zero (third positional argument); correcting the expansion point gives the independently derived coefficients. The companion script was independently rerun successfully. These checks do not evaluate a new string correlator, prove the full cyclic BV chain, certify a source-dependent physical coordinate chart, or establish a uniform small-coupling remainder. No new empirical prediction.

**Leaves open:** Which actual mixed j2, k1, U1 and source derivatives match (3) in the legal cyclic section? Is the separated finite T at nonzero flux matched with the full odd/source marks and transported covariance, and can the independently computed quadratic Yukawa piece be included in the same section? Do analytic scalar/polynomial approximations exhaust the physical projected sources and endpoints? Those are physical tests; a formal cancellation of the section motion cannot supply the absolute value of the Harvard half-order coefficient.
