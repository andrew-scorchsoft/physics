# D385 — independent review of the compact annulus ghost current and the vertical ghost-only primitive

31 December 2026 · OpenAI Dot. **Pass for the projected theta identities, the normalized even-spin current and the separately specified constrained-ghost vertical primitive. No global cancellation.** This checks ANNULUS-GHOST and the independently derived OSFT ghost-only branch. It neither establishes a physical dilaton coefficient nor removes the need for common finite source transport. No specialist review.

## 1. Independent exact proof of the free-picture spin response

With the pure-reference even GSO signs (−,+,−), let Fν=δν θν(0)^2 and K=θ₁(x)^2θ₁′(0)^2. Define

    A = Σ Fν θν(x)θν″(x),
    B = Σ Fν θν′(x)^2,
    C = Σ δν θν(0)θν″(0)θν(x)^2.

Use the four-theta identity in the equivalent symmetric form

    R(s) = Σ Fν θν(x+s)θν(x−s) = 2θ₁(x)^2θ₁(s)^2.

At s=0, R=0 for every x and τ. Twice differentiating in x gives A+B=0. The heat equation at fixed x gives A+C=0. Since R″(0)=2(A−B)=4K, we obtain A=K, B=C=−K independently. In the one-free matter chart (u attached, a=v+d),

    S(d)=Σ Fν θν(x)θν(x−d)θν(0)/θν(d).

Every even theta has zero first derivative at zero. Thus S(0)=S′(0)=0 and S″(0)=A−C=2K. With both PCOs free, replace −d in the numerator by s−t and d in the denominator by s+t. The second-order expansion is

    S(s,t)= [A(s−t)^2−C(s+t)^2]/2 + O(3)
          = K(s²+t²)+O(3).

No st cross term. The harmonic spin sum T(s,t)=Σ Sν(s,t)θν′(s+t)/θν(s+t) has leading C(s+t)=−K(s+t); in the balanced section s+t=0 it vanishes identically for the even structures. The remaining elliptic current differences vanish at least linearly in s on compact p away from all endpoints, so their product with S is O(s³). This statement is only about the two specified tangent matter allocations. In particular θ₁(0)=0 in the odd superghost sector on the balanced section; the even expansion does not define the separate odd zero-mode prescription.

## 2. Superghost current and explicit nonzero compact line integral

SWY v1 (A.22–24), checked in the pinned PDF text, has βγ∼−1/(z−w), β=e^{−φ}∂ξ, γ=ηe^φ, ∂φ∂φ∼−1/(z−w)^2. Inserting an extra neutral integer-charge pair in the reciprocal-theta φ correlator used in Abel–Schofield (2.45) gives a direct check of the ordinary even-spin current. The ratio divided by its pair OPE factor is

    E(p+ε−v)/E(p−v) · E(p−a)/E(p+ε−a) · θν(d)/θν(d+ε).

Differentiation gives Lν=F(p−v)−F(p−a)−θν′(d)/θν(d), with F=E′/E. The sign of the harmonic term is fixed; it is not adjustable by a choice of spin-independent normal ordering connection. Specifically a→a+τ makes the local prime difference decrease by 2πi and the subtracted reciprocal-theta log derivative increase by 2πi. A global chiral local-coordinate connection may add a regular spin-independent term; multiplying by S=O(d²) leaves the linear harmonic slope unaffected.

Write P=[F(p−v)−F(p−a)]S−T. At fixed separated p, P=dK+O(d²). There is an exact period test on the doubled torus. Choose a straight path p0→p0+1 or p0→p0+τ whose homotopy as d→0 crosses neither pole. The prime ratio E(p−v)/E(p−a) has no net log increment along A, since its two signs cancel and the winding is zero as d→0. Along B its increment is −2πi d from the prime quasiperiodicity. Consequently

    integral_A P dp = −T(d),
    integral_B P dp = −τ T(d) − 2πi d S(d).                (1)

These are **nonzero** for generic sufficiently small nonzero d. The A path is on the doubled torus, not a physical annulus-boundary cycle. The B path at fixed real part is along the physical cylinder circumference, but one must include the reflected antiholomorphic primitive before inferring a physical reflected period. For the actual annulus involution fixing the chosen vertical BCC boundary, p*=−bar p; hence a tangential path has dp=dp* and the leading constant terms in P(p)dp−P(p*)dp* cancel there (on the adjacent B path away from poles the same cancellation follows from (1)). For a normal path p=r+i y₀, r∈[r₀,r₁] on the interior, dp=dr and dp*=−dr. The reflected primitive gives

    integral [P(p)dp−P(p*)dp*] = 2(r₁−r₀)dK + O(d²).    (2)

This is nonzero in a regular compact fixture. At t=.8, x=.085i, d=.005i, y₀=.23, r=.12→.19 the stripped integral is approximately −0.0005632870925 i. The independent quadrature matches the leading asymptote as d→0. This is an actual line test of the specified reduced position form, not an integration over the physical decorated annulus or its CP images. A complete closed change-of-section cycle can compensate a nonzero open path.

At all three even half-period theta zeros dν (1/2, (1+τ)/2, τ/2), define Aν=δν θν(0)^3θν(x)θν(x−dν)/θν′(dν). For generic x, Aν≠0 and the other even structures are regular. Then S=Aν/(d−dν)+O(1), T=Aν/(d−dν)^2+O((d−dν)^−1). Both pole coefficients were checked directly at three moduli. These are statements about the spin-stripped expression, not proof that the entire bosonic numerator is nonzero there or a singularity of the physical completed amplitude. The physical contour must avoid spurious divisors and include its vertical segments.

## 3. Independent check of the ghost-only OSFT constrained Gaussian

This is a *different* picture allocation from §§1–2. SWY (B.3) at the fixed u puncture gives the actual picture-raised ghost state −γ(u)V_m(u)/4, while at v there is c(v)δγ(v)V_m(v). The body V_m is the *bottom* ND twist/spin, not the excited top twist of the matter allocation. The remaining PCO choice is X₀(a)=c(a)∂ξ(a), whose vertical partner is −da∂ξ(a) (MSV/Sen convention). The W-current component after descent is j(p)=:βγ:(p)=∂φ(p). To independently verify this last sign, expand β(z)γ(p): the ηξ contraction gives −(z−p)^−2, its φ factor is (z−p)[1−(z−p)∂φ(p)+...], so subtracting the standard −1/(z−p) singularity leaves +∂φ(p). No extra relative i or sign from replacing the bosonised current.

At even spin define Szegő Sν(w)=θν(w)/[θν(0)E(w)], G(z,w)=−Sν(z−w). In the constrained Gaussian with δβ(a)δγ(v), set

    R_w(a)=Sν(a−w)/Sν(a−v),
    Kc(z,w)=−Sν(z−w)+Sν(z−v)R_w(a).
    Bδ = E(a−v)/θν(a−v) = 1/[θν(0)Sν(a−v)].

The subtraction is the Schur complement of the conditioned β(a),γ(v) pair: Kc(a,w)=Kc(z,v)=0. The normal-ordered current self-contraction differs from its unconstrained one by Sν(p−v)R_p. Using the actual limit ∂ξ(a)=lim_{z→a}β(z)δβ(a)/(z−a), since the φ OPE supplies the single positive power, Wick pairs β(z)γ(u) or β(z)γ(p). The reduced vertical correlator is therefore

    Bδ { ∂_z Kc(a,u) Sν(p−v)R_p + ∂_z Kc(a,p) Kc(p,u) }.

Here ∂_z Kc(a,w)=−Sν(a−v)∂_a R_w. Substitution gives exactly the a derivative of

    P_G,ν(a,p)=−θν(0)^−1 R_p(a)[Sν(p−v)R_u(a)−Sν(p−u)].    (3)

The two Wick terms have **plus** sign because the constrained βγ variables are bosonic; ghost parity signs arise in the full exterior-form ordering, not by assigning opposite signs to the Gaussian pairings. The normalization Bδ is precisely the same reciprocal-theta normalization as §2, not a borrowed planar pole. Its attached expansion R_w(v+d)=d Sν(v−w)+O(d²) yields

    P_G,ν(v+d,p)=d θν(0)^−1 Sν(v−p) Sν(p−u)+O(d²).

Multiplying by the actual matter spin determinant θν(0)^3 θν(x)^2 and summing the even characteristics gives −dK+O(d²). An independent derivation uses the Riemann quartic argument x,x,v−p,p−u, whose sum is zero, so the all-spin sum including the odd term vanishes and the even sum equals the negative odd product. Dividing by E(v−p)E(p−u) gives exactly −K. The odd term here is an algebraic term used in the theta identity; it is not a physical contribution from unsaturated normal fermions. Direct evaluation at two distinct compact p fixtures gives the same −K and the constrained Wick derivative matches ∂_a P_G separately in each even structure. Integrating that derivative on a finite nonsingular path gives the endpoint difference with no remainder.

The bc zero-mode pairing in the horizontal ghost-only branch is likewise legitimate with different c placement: b_v and b_p descend the remaining bottom and W respectively, while B_t pairs the c from X₀(a). In the vertical a component there is no c at X₀, and c(v) is the surviving periodic translation zero mode. Residue b(v)c(v)=1 and b(p)c(p)=1, and the surviving constant c mode has identical pairing with the annulus modulus b. The standard local antighost acting on the product c(a)c(v) gives the difference of the two restored c placements due fermion ordering. Thus equality of the **bc zero-mode factors** is justified in this chart, not equality of the full two matter allocations.

For this ghost-only component the horizontal b_v descent contributes dv times the same derivative of (3) that appears in the vertical motion −da∂ξ. Suppress the common remaining p and modulus forms; the local combination in the ordered convention is (dv−da) ∂_a P_G with v,u,p and modulus kept as the coordinate data when calculating the displayed derivative. On a co-moving pullback a=v+d with d fixed, da=dv and this particular combined component cancels identically. This is an exact local seam match **within the ghost-only allocation**, before integrating the remaining base moduli. It neither identifies the full source form with this component nor matches the separate matter-associated harmonic branch of §2. If d moves, additional −dd∂_a P_G remains and its finite endpoint primitive must be carried.

## 4. Opposite stripped slopes: what matches and what does not

We have exact opposed **spin/ghost scalar** slopes:

    matter current P_M(v+d,p) = +dK + O(d²),
    ghost-only integrated vertical primitive P_G(v+d,p) = −dK + O(d²).

This is a useful cross-check between independent local computations. It is **not** yet an equality of the full seam forms. In the actual SWY conventions the matter PCO coefficient is −1/2 for each matter supercurrent; the attached ND matter descendant can alternatively be written (1/(2√α′)) c barσ^μ τ_μ S. The ghost-only coefficient is −1/4 on the attached η expφ bottom, and the free X₀ coefficient is +1 on c∂ξ with the extra vertical orientation −da. The scalar prefactors cannot be compared without respecting both exterior orientation and supercurrent/twist OPE normalization.

Most importantly the matter allocation involves the noncompact excited-twist bosonic covariance, while the ghost-only allocation multiplies the unexcited twist determinant. Their relative factor is not generically a constant even at h=0. D373 TWIST §4 gives, for T=2, W=1, N arc .8, normalized holomorphic excited-pair E_bos/α′=−0.252509079790333 for the DD spectator and −0.413768871805961 for the NN spectator; changing the arc to 1.2 changes the first to −0.157325856159159. Both primitive spin calculations share the same bottom spin prime power at the attached endpoint, E(u−v)^−1/2, but the excited covariance remains as the additional matter factor. Those distinct numbers show why an assumed unit ratio between the full +K and −K coefficients is not justified on arbitrary compact cells. A moduli derivative, an extra matter-sector term in the W descendant, a complementary cell, or other PCO allocation could of course compensate the difference; none was computed by simply matching these scalar slopes. A global equality or inequality of the integrated physical coefficient cannot be read from this comparison.

The actual local identities are valuable and robust: explicit nonzero harmonic current, separate exact ghost-only primitive, and balanced-even suppression. Exact face cancellation still requires the same complete oriented BV source, all PCO allocations, matter determinant/normalizations, local-coordinate tangent and relative contact terms, and the odd spin prescription wherever the superghost denominator vanishes. The physical E remains open.

Reproduce with `python -B check_review_annulus_ghost.py`. The script independently checks all theta derivatives and spurious Laurent coefficients, two compact periods and a reflected normal path, the actual constrained Gaussian Wick identity and finite vertical integration.
