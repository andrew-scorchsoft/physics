# D485 — mixed rigid-ghost/supersymmetry Ward and the covariance defect of exceptional-mode pushforward

2 January 2027 · native OpenAI Dot. **Exact finite BV/Weil identities, a regular counterexample and one allowed local worldsheet component in the actual SWY ghost basis.** Not the completed string source, physical gauge Jacobian, or the charge-one half-order amplitude.

## 1. What an actual extended ghost Ward could fix

D312 GHOST derived the first-order compensation between the rigid ghost redefinition and the local action; D468 proved that the ordinary gauge master equation and exact CP period do not separately fix a gauge-normalization correction. D369 BV-CHARGE derived the leading Weil completion of the equivariant scalar charge, and showed why a strict parent charge can acquire higher antifields on heavy-mode pushforward. D478 supplies the finite polynomial scalar theorem in a common rectified charge and density chart. The following ties the **ghost-normalization** map to the extended rigid-supercharge Ward and isolates a separate covariance defect in that same finite pushforward. This is standard BV point-map and Gaussian machinery, not a priority claim.

Use a finite oriented BV chart, with physical even/odd coordinates X, ordinary odd phase ghost c_H generating the true normalized CP transformation T, an even constant external bookkeeping ghost γ for the chosen odd scalar supercharge Q, and even neutral φ. Assume that the leading ADHM off-shell algebra is exactly realized in this chart:

    [T,Q]=0, Q²=φ T, Qφ=0, Tφ=0,
    sX=c_H T X+γ QX,  s c_H=−γ² φ,  sγ=0.

These laws imply s²=0 on all the coordinates. Here the phase normalization absorbs the harmless factor of i in complex CP weights; real conjugate coordinates are paired consistently. The actual classical common eight dotted charges are identified by SWY (2.21) and Green–Gutperle hep-th/0002011v2 (3.16),(3.20). D369 and D478 use the twisted scalar Q and equivariant φ in DHK hep-th/0011247v2 (4.1–6). The unmarked fluxless centred finite model is the relevant leading realization; generic active real D3 flux breaks that common *fixed-background* linear charge (D310). The full interacting string algebra can include physical D3/closed fields, source variations, translations, open-algebra terms and additional compensators. Do not equate the classical ADHM scalar pair algebra with the actual reduced quantum charge.

Let the raw normalized Y coefficient be c, with exact regular local ghost map c_H=a(X)c, a an even CP-invariant invertible function. No ordinary matter coordinate changes in this particular chart. The cotangent lift is odd symplectic; the field Berezinian of the forward odd ghost map is a^(-1), full cotangent Berezinian a^(-2). The inverse semidensity factor in the new Haar coordinates is a, exactly D468. Now transform the supersymmetry algebra too:

    sX=c a TX+γ QX,
    s c=−γ² φ/a−γ (Q log a)c=−γ² φ/a+γ c Q log a.       (1)

Indeed s(ac)=γ(Qa)c+a sc=−γ²φ; T(a)=0. With left odd derivatives, the γc ghost term contributes +γ Qlog a to the coordinate divergence, not minus. The −γ²φ/a term has no c derivative. Since the c-branch has invariant coefficient and T divergence zero, the γ-linear part of the body master/measure Ward on the raw coordinate density ρ_R is

    div Q + Qlog ρ_R + Qlog a = 0,
    div(ρ_R a Q)=0.                                     (2)

In the simple exact action-linear model this is the ordinary divergence condition on the action-weighted density induced by the BV QME. Equivalently, define the canonical cotangent Hamiltonian with the antifield order giving the displayed s. Its BV Laplacian at zero antifields is the coordinate divergence. For an odd vector field the flat divergence with left derivatives has plus signs also for odd coordinates; e.g. ∂_c(γ c Qlog a)=γ Qlog a. Euclidean e^(−S/g_B) signs then give the same Lie-derivative density condition. No integration over γ is involved: it is a source labelling the extended Ward. In the physical prescription the rigid ghost c is removed in favour of the Haar quotient (SWY 2.9–10); (2) incorporates this Jacobian, not another independent ghost integral.

Thus, if the same strict Q truly acts after all required transport, its divergence-free chart constrains the **combined** aρ_R. For a=1+β u_raw+..., the first coefficient in the mixed ghost-antifield law is

    γ c (β Q u_raw),       u_raw=bar W W.

The term in the extended master action is c* γ c β Q u_raw in the chosen antifield order, accompanied by the γ²φ term in (1). This is distinct from the five-open spectator/diagonal gauge proxy; knowing the ordinary gauge law alone does not evaluate it. At leading raw weighted grade, u_raw has weight 2, Q raises weight 1/2, γ has weight −1/2 and c weight 0; the canonical ghost antifield c* has weight 4. Hence this action row has weight 6, precisely relative ε² to a raw disk action of weight 4 with ε=g_B^(1/4). The φ/a conjugate row has the same first relative grade.

For a nontrivial deformed Q, let the Haar density be ρ_0(1+ε² f), Q=Q_0+ε² Q_1 and div(ρ_0 Q_0)=0. Even in a strict common chart (2) reads Q_0 f+div(ρ_0 Q_1)/ρ_0=0 at relative grade, not Q_0 f=0 unless Q_1 is rectified with its proper support and source map. A separate external source family must transform under its actual Ward. An ordinary gauge BV master equation without the extended rigid charge, or a Ward for only Q at F=0, does not establish this condition for the active physical flux/photon mark.

## 2. Exact BV pushforward: the Haar density is simpler than the charge

Consider X=(x,y), with x retained and y a finite integrated heavy/exceptional fibre, and suppose the parent scalar ghost map above is regular on the shared fibre. Let ρ_H be the parent body density in Haar ghost coordinates, and ρ_R=ρ_H/a the raw density. Both densities include the same classical and quantum action and actual transported ordinary coordinate Jacobians. The two pushforwards use the corresponding coordinate heavy Lagrangians in their respective canonical charts, with the same body cycle; as families at nonzero light ghosts/antifields they can differ by the explicitly transported heavy antifield shift c_H* c ∂_y a. Evaluate the full point-transformed action on the raw coordinate heavy slice before differentiating; do not identify that slice with the original Haar parameterized slice off body. Boundary terms vanish or are matched by the same sewn complement. For the conditional expectations assume locally nonzero integrated body denominators, or use the displayed unnormalized products wherever normalized coefficients are singular. Grassmann integrations are oriented algebraic integrals, not positive measures.

A full canonical pullback shifts ordinary antifields as well as c*. In particular the derivative of the ghost map shifts the heavy antifield by a term proportional to c_H* c ∂_y a. Work first with all retained antifields present, then differentiate the full pushed semidensity. The leading antifield-linear coefficient in a true finite BV pushforward is the normalized conditional expectation of the parent antifield-linear derivative (D369). Higher-antifield cumulants are not presumed zero. At retained antifield zero and c=γ=0 the heavy Lagrangian agrees with the original body slice. Then, if the raw gauge law on x is exactly the scalar a Tx (not a component-dependent generator or untreated EOM direction),

    R(x)=∫ρ_R(x,y)dy,
    H(x)=∫ρ_H(x,y)dy=R(x) a_eff(x),
    a_eff=⟨a⟩_R.                                       (3)

This is an exact commutation of ghost-period normalization with the body pushforward, not a bare saddle evaluation. It includes exceptional Gaussian fluctuations. It does not prove that the actual physical spectator row is the scalar a or that the full string BV map exists.

The supersymmetry variation does **not** have the analogous simple identity. The raw-first and Haar-first linear field charges and the raw mixed ghost term are

    Q_R x=⟨Qx⟩_R,
    Q_H x=⟨aQx⟩_R/a_eff,
    b_R=⟨Q log a⟩_R,
    Q_H x−Q_R x= Cov_R(a,Qx)/a_eff=:V(x).               (4)

Here Q_H and Q_R now denote retained linear vector coefficients, not the full quantum BV differential. The formula for b_R includes the parent heavy components of Q on a. This formula assumes the strict parent coordinate/ghost model of §1, with no other independent γc terms or ghost-dependent heavy body vertices in the chosen BV fibre. In that model only the displayed retained c and external γ carry ghost degree; the heavy body density in the chosen fibre is independent of them before differentiation. An effective body with no retained negative-ghost-number fields is necessarily ghost independent *after integrating*, but this does not guarantee that its heavy integrand was ghost independent: actual gauge-fixed massive antighosts, additional ghosts, or moving gauge slices can generate connected γc cumulants when the full source-labelled heavy semidensity is differentiated. Such terms, other retained ghost traces and any gauge/BRST closure corrections must be added in the actual theory, not silently represented by (4). Equations (3)–(5) are exact for the specified scalar strict parent/ghost-independent body slice, or after a genuine reduction to that form including the extra terms; BV Stokes for the full quantum complex is the more general statement.

Integrate the parent weighted divergences by BV Stokes; in a finite ordinary-coordinate fibre these are ordinary/Berezin integration by parts. This gives

    div_x(R Q_R)+R b_R=0,
    div_x(H Q_H)=0.

Consequently the defect in identifying the reduced ghost law with the naive reduced strict ghost map is

    D = b_R − Q_R log a_eff
      = div_x(H V)/H,
    div_x(H Q_R)=−H D.                                  (5)

These equations are **exact identities under the stated parent hypothesis**. They do not assert that a nonzero D is an anomaly; it is precisely compensated by the difference of pushed charge vectors and associated higher-antifield/source terms. Conversely D=0 follows if a is fibre-independent or Qx has no correlated fibre dependence, not just if the mean of a equals 1. If the heavy integration is a model in which the retained charge is open/on-shell, then (5) describes its antifield-linear body Ward, not strict closure. Higher-antifield terms can change nilpotency and the algebra on other retained ghosts; BV Stokes and the body projection themselves remain the relevant tests.

## 3. Exact regular counterexample with a mean-zero-type leading gauge shift

Take neutral odd light coordinates λ,ψ and one neutral even heavy coordinate t with normalized Gaussian variance v>0. In Haar coordinates Qλ=t, Qψ=Qt=0, so Q²=0 and the full weighted divergence vanishes (the density is independent of λ,ψ). An independent canonical charged Q²=φT pair can be appended without changing this calculation. The neutral model isolates the algebraic fibre effect; the unsourced integral over unsaturated λ,ψ is not intended to model the instanton number.

Set N=λψ, N²=0, and use the truly regular heavy coordinate y=(1+N)t, with its exact ordinary/BV Jacobian. Then Qy=t²ψ. Take the ghost normalization a=exp(κ y), κ real. Its body is positive on the whole real Gaussian line, and its scalar nilpotent part is regular. Express the raw Gaussian integral back in t so the ordinary heavy Jacobian is included. Exactly,

    R/H = E[exp(−κ(1+N)t)]
        = exp(κ²v/2)(1+κ²v N),
    a_eff = exp(−κ²v/2)(1−κ²v N).
    Q_R λ = −κv(1+N), Q_H λ = 0, Q_R ψ=Q_H ψ=0,
    b_R = κ E_R[t²]ψ = κv(1+κ²v)ψ,
    Q_R log a_eff = κ³v²ψ,
    D = κvψ.

So the pushed gauge factor has **no linear κ shift** but the mixed ghost/charge defect at the same order is nonzero. Indeed div_x(H V)/H=∂_λ[κv(1+λψ)]=κvψ exactly. The raw weighted divergence cancels b_R, and the strict parent nilpotency holds even with the appended charged pair. This counterexample requires neither a singular ghost rescaling nor an explicitly nonvanishing parent QME. It invalidates the inference from a vanishing projected gauge row to a vanishing projected mixed ghost trace. It is not a proposed physical string interaction.

## 4. The actual SWY ghost basis, one minimal allowed disk and its grade

Primary SWY v1 (2602.21281) §2.1 (2.4–10), §2.2 (2.14), Appendix A.24–29; MSV 1907.10632v2 §§4–5; D350 PARAMETER derives the free RNS/NSR common gauge parameter, D370 TRACE-INVENTORY the canonical doubled interaction trace. In small Hilbert NS picture −1 the rigid open Y is c∂ξ e^(−2φ) (G=0), and its ungauge-fixed BPZ dual is Y*=c∂c η (G=3). Both have total weight zero. The ordinary BPZ pairing has ghost sum 3, picture sum −2; the nonzero magnitude follows directly from c c∂c and ∂ξ η at separate points. Fix its phase by the actual canonical inverse pairing; no independent absolute sign is set by the fixture below. The distinct exceptional ξ¹=c∂c∂ξ e^(−2φ) (G=1) and its dual cη (G=2) form a separate pair. D312 GHOST derives that its free BRST image Q_B ξ¹ is proportional to cη (magnitude 1/2 in the SWY convention), consistent with the nonzero algebraic quadratic term; this BRST differential Q_B is distinct from the preserved scalar supercharge Q. A gauge-fixed coefficient ξ_1 in SWY is the latter state, **not** the G3 Y antifield. Avoid counting it twice when the Siegel ghost pair is replaced by the Haar quotient. For the two-field MSV action the antifields appear in the actual canonical/tilde split with G insertions as D370 describes; NS G is identity, but the pair and accompanying half factors must be included in an absolute normalization.

The minimal mixed γc antifield row above can have a disk with the open states Y*, Y, W, anti-μ, and one closed RNS/NSR ghost parameter. At zero momentum choose the free RNS half from D350 PARAMETER,

    Λ_L=(cJ)⊗Ybar,    J=e^(−φ/2)S,
    Λ_R=Y⊗(cbar Jbar).

Each closed ghost is G1, total picture −3/2; the common dotted charge uses Λ_L−iΛ_R in the D350 phase. This is the free candidate, not the solved quantum rigid gauge stabilizer. The one-disk count gives four open and one closed, real moduli 4+2−3=3, total G=3+0+1+1+1=6, after three b insertions G=3. The total picture is −5, requiring three PCOs. With open CP matrices E00,E00,E03,E30 the cyclic trace is allowed. The coefficient c* is even, γ even, c odd and Q u odd; their product is even, of the required action ghost number zero. The charge spin components pair the W dotted spin with the opposite dotted current weight and the mixed Ramond normal spin with its opposite normal current weight. Both orientation partners are needed for the real/order-sensitive result. This has the quantum numbers of Q u and is not excluded by ghost, picture, SO(6)×SO(4) or CP selection.

An exact horizontal component, *not an integrated or absolute vertex*: fix open positions Y*=0,Y=1,W=2, descend the open anti-μ at3 and both closed halves z=4+i,y=4−i. Three independent PCOs at a=5,b=6,p=7: first two use the full e^(2φ) ghost-only terms of A.28, the last c∂ξ. After the descents, external φ charges are 0,−2,−1,−1/2,−1/2,−2; adding 2,2,0 gives −2. η at Y* and the two ghost PCOs balances ∂ξ at Y, reflected Y and p. The bc columns are c(0),∂c(0),c(1),c(2),c(p); b rows at a,b and three ghost zero-mode rows. The eta-xi determinant has η row points 0,A,B (A,B initially independent eta sites of the PCOs), ∂ξ column points 1,y,p. Use kernels 1/(b−c) for bc and 1/(η−ξ)^2 for η∂ξ, with derivative column at c(0) and common stripped ordering sign. Strip the PCO-independent nonzero φ/matter factors. Let

    P=(a−b)^(-4) ∏_(v=a,b) (v−1)^4 (v−2)^2 (v−3)
                                  (v−z)(v−y)^4.

For the two ghost PCO derivatives A.28 gives (∂a+2∂A)(∂b+2∂B)(C E P)/16 evaluated at A=a,B=b, because the ∂η term differentiates only its eta site and the other term the total PCO location. The exact value from a commuting first-jet determinant is

    (69158253300−105117840600 i)/289.

The spin and ND twist correlator multiplying this is nonzero: choose opposite tangent W/current weights ±(1/2,−1/2) and opposite three-component μ/current normal spin weights, respecting the SWY chiralities and opposite mixed CP orientation. Their pair powers are (2−z)^(-1/2), (3−z)^(-3/4), and the opposite ND twist pair (2−3)^(-1/2) up to branch/cocycle conventions. Thus this single local component does not vanish by an elementary selection rule. Other PCO components, opposite closed half, companion doubled placement, graded CP order, actual local-coordinate normalization, retained projectors and vertical/compact/corner terms remain essential. As in D370, a nonzero individual Wick component is not a physical nonzero Ward defect.

## 5. Why the exceptional ξ¹ is a sharp actual remaining test

SWY (2.6) keeps ξ¹ as an algebraic even auxiliary, with quadratic coefficient −C_D/4 and the prescribed rotated Gaussian, covariance −2/C_D. This auxiliary is not an extra mixed ground state (2.14). Its B.2 W pair source is nonzero in the attached section; D463 computes a symmetric cyclic section with mean zero at leading W², and recovers the same quartic by the complementary projected ordinary cell. D400 MEASURE-WARD §4 explicitly leaves the gauge-period dependence on ξ¹ uncomputed. D311/D390 already identify auxiliary Hessian/annulus/ghost companions; we do not copy those numerical calculations.

Write the raw scaled ξ¹=ε² z, C_D=π³/g_B. The leading rotated covariance of z is −2/π³, even in a mean-zero chart. If the true gauge normalization has a=1+ε² a_z z+... and the relevant common charge on retained coordinates contains a leading z V_0 component, then (4) contains

    V = ε² a_z (−2/π³) V_0 + ...,
    D_z = ε² a_z (−2/π³) div_x(H V_0)/H + ....

This is finite Wick transport in the chosen actual Gaussian, not treating the rotated contour as a positive probability. The raw D370 AUDIT-EFFECTIVE-TRACE PCO/OPE identifies a possible Qλ proportional to ξ¹, but explicitly does **not** establish its complete parity/doubled-sector value. With a constant spinor λ-direction V_0, its divergence on the leading SWY (4.11) density differentiates the Yukawa λ(i μbar W+i Wbar μ) contraction, precisely an allowed mixed μW tensor of the same type as Q u. Absolute charge phases, the true coefficient and all other contractions are not determined by this observation. In raw grading ξ¹ has weight 2, its covariance weight 4, and the λ derivative subtracts 3/2, giving weight 5/2 for the relative charge divergence, exactly the required ε² above Q's weight 1/2. This shows why mean zero, or a vanishing ordinary gauge proxy, cannot discard the auxiliary covariance without a separate physical test. Conversely if that actual gauge-auxiliary coefficient or relevant Qλ branch is zero in the same completed chart, this particular term drops out.

**First decisive additional physical checks:** establish the actual normalized scalar gauge generator including its ξ¹-linear row (or remove it by a genuinely transported quantum chart), and the completed common-charge antifield component Qλ on that auxiliary. Then verify the mixed Y*–Y–W–R–Λ contact/retained complement, whose γc coefficient must equal the derivative in (1) before pushforward and satisfy (5) after it, with the actual remaining ghosts and source map. A vanishing diagonal/spectator five-open number or an ordinary gauge QME alone cannot replace this check. Other heavy components can contribute to (4); closure and regulator-compatible finite projectors are separate. This is a narrowly specified test of the extended BV premise needed by D478, not an assumption that all physical marked coefficients obey its finite polynomial theorem.

Reproduce: `python -B check_extended_gauge.py` checks exact exterior-algebra signs and nilpotency, normalized Gaussian counterexample, derivative/covariance identity and one stripped rational-Gaussian Wick fixture. No numerical whole-cell integral, full physical source, specialist review, or c_half conclusion.
