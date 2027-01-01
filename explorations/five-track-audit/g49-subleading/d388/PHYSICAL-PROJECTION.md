# D388 — independent physical projection: the common-DD component and the constant BCC source Hessian

1 January 2027. **Exact selected-component finite-part calculation, exact constant-background quadratic matching ledger, and one explicit neutral massive-state sewing channel. No physical proof of E=0.** The full ordered propagating two-wave disk, other source topologies and common physical BRST/finite subtraction are not supplied by this note. All checks are AI checks.

Sources: [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.14–16),(A.22–31),(A.36–40),(B.1–4); [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1) (2.33–47),(2.50–65),(6.4–10). See [D386 SOURCE-CENSUS](../d386/SOURCE-CENSUS.md) §§2–6, [AUXILIARY-SOURCE-MATCH](../d386/AUXILIARY-SOURCE-MATCH.md), [D385 DISK-EXCEPTIONAL](../d385/DISK-EXCEPTIONAL.md), [D383 DILATON-BACKGROUND](../d383/DILATON-BACKGROUND.md), and [D379 COMPARISON](../d379/COMPARISON.md). This note independently follows one of the D386 direct two-scalar components and asks what a complete constant response must equal. It does not replace the NSNS, RR, mixed, vertical or uniformity investigations.

## 1. Exact selected DD cross form

At coincidence use mixed NS ground W, Wbar at 0 and infinity, with D3 boundary on the positive real line. Fix the residual positive dilation by z=e^(iθ), v=zbar. The other scalar has w in the UHP and partner wbar. Both real bulk dilaton screen tensors have the common six-DD block δ/√8 in the mutually transverse tangent-null momentum slice of D386. Take the ordered soft limit on a regular compact cell. In the allocation with each NSNS vertex fully matter raised, each common DD current is i∂X with the SWY PCO multiplier −1/√(2α′), with minus right reflection. The product of right reflections for two scalar insertions is positive; the free Wick contraction of currents is α′/(2(z−w)^2). The two independent closed polarization traces give 36 for the within-scalar pairing and the two cross contractions give 6 each. Thus the stripped matter integrand is

    1/128 [36/((z−v)^2(w−wbar)^2) + 6 K(z,w)],
    K(z,w)=|w−z|^(−4)+|w−v|^(−4).

The exponent 128 includes all four common matter PCO factors, both √8 polarization normalizations and both α′/2 propagator normalizations. All three terms share a positive relative sign. For the opposite-chiral pair U,V the DD real-source coefficient is (+1/2) because the two real dilaton coefficients are −i/√2 and +i/√2. W pair normalization C_D^−1 removes the disk C_D; one surviving R=Wbar W gives the ε⁻¹ grade (ε=√g_B). The two labelled canonical closed insertions each carry their SWY g_s. There is no second independent disk divisor.

The ghost form in a fixed external word can also be checked. Start with c(0)c(z)c(v)c(w)c(wbar)c(L), and the two local b contractions descending c(w),c(wbar), in that order. Both signs are odd, with product positive. On the residual four-c word contract the angular b with z′=iz and v′=−iv. Using SWY (A.31), the two contributions after dividing by L² are each +izv, giving +2izv=+2i. The two remaining e^-φ and the ND twist-spin pair have net L^−2. Thus with dw∧dwbar=−2i d(Re w)∧d(Im w) the fixed chart coefficient is +4 in this word and orientation, before the common disk sign and external scalar-state conventions. Comparison with D385's one-scalar h coefficient fixes the corresponding positive real one-closed normalization: the stripped h matter term is −h/(2√8); its angular integral multiplied by 4κ/π gives −κh/√2 as in D385. Indeed g_s=2κ/π at fixed M by the SWY/Agmon normalizations, and 2g_s=4κ/π. This is a useful check of the current normalization and relative signs. The two-closed form's overall global sewing/phases must still be matched to the actual graded SFT cycle; the present finite zero does not depend on an overall common factor.

## 2. The selected cross sum is an exact Neumann image derivative

Although K is strictly positive at every separated generic point,

    K = (1/4) Δ_w [ |w−z|^−2 + |w−v|^−2 ].

The potential on the right has zero normal derivative at the real boundary: its two images exactly cancel. This is an exact free common-DD compact identity, not a Ward assumption. At fixed first puncture t=Im z>0, exclude a circular collision disk |w−z|<e<t. Reflect the image term into the lower half-plane. The full-plane direct integral outside that disk is π/e². The reflected exclusion removes a nonsingular disk centred a distance 2t from z:

    ∫_{|w−v|<e} |w−z|⁻⁴ d²w = π e²/(4t²−e²)^2.

The last identity follows by the elementary circular integral 2π(a²+r²)/(a²−r²)^3 with a=2t, followed by r dr. Consequently the actual common puncture-domain result is

    I_DD(t,e)=π/e²−π e²/(4t²−e²)^2.

Its finite part after subtracting the leading local closed collision power is exactly **zero**. The result includes the nonsingular image over the same hole, not a different puncture domain for each Wick term.

Further, in a holomorphic collision collar w−z=f(ζ)=aζ+bζ²+cζ³+..., a≠0, inversion T=1/(w−z) maps the direct measure |w−z|⁻⁴ d²w to d²T. The boundary T(e e^(iφ)) has Laurent series A/ζ+B+Σ_(n≥1) C_n ζ^n. Its enclosed oriented area is

    π |A|²/e² − π Σ_(n≥1) n |C_n|² e^(2n).

Cross terms vanish by orthogonality on the circle; the constant translation B does not affect area. In particular no finite term is generated by any holomorphic local jet. The reflected excluded image disk is still O(e²) at fixed t. Such a collar exists in an actual closed-degeneration fixture: choose the lower disk's closed node map f and sphere coordinate with node infinity, labelled closed external punctures 0 and 1, using linear inverse coordinate at infinity. The two punctures on the sewn disk are f(0)=z and f(q), with q the complex plumbing parameter. Holding z fixed therefore needs no q-dependent real dilation. This statement applies to this fixture, not arbitrary decorated choices involving nonholomorphic dependence on the base moduli.

### Contrast: radial band versus a local closed collar

A radial projection around |w|=1 removes a band over all angles rather than the actual local puncture. After reflection the angular integral in the plane is

    ∫₀^(2π) dφ/(1+ρ²−2ρ cosφ)^2 = 2π(1+ρ²)/|1−ρ²|³.

For |ρ−1|>e, integrate ρ dρ to obtain

    I_rad = π[t_−/(1−t_−)^2 + t_+/(t_+−1)^2],
    t_±=(1±e)^2,
    I_rad = π/(2e²)−π/8+O(e²).

For |logρ|>e, I_log = π/(2 sinh² e)=π/(2e²)−π/6+O(e²). Both differ from the circular zero, and even from each other, by a finite shift −π/24. These differences involve the artificial band shape, not a physical independent local counterterm. This is an independent check of the separate D388 NSNS investigator's DD slab result (after integrating the first θ, its log-band finite part is −π²/6). A nonholomorphic circular radial remap w−z=aζ(1+b|ζ|²) likewise shifts the direct area finite part by −2π Re b/|a|² if one keeps only the leading subtraction. A physical local-coordinate change must carry its matching collar/finite contact, not just substitute an alternative cutoff.

## 3. Correlated open and closed cutoffs, and the self product

Keep a common real boundary strip Im w>d as well as the collision hole. If d+e<t, reflection removes the whole real strip −d<Im w<d, whose integrated cross contribution is

    π/4 [(t−d)^−2−(t+d)^−2].

The exact full-plane result is therefore

    I_DD(t,e,d)=π/e²−πe²/(4t²−e²)^2
                        −π/4[(t−d)^−2−(t+d)^−2].            (1)

At fixed θ this again has zero nested finite part. More strongly, choose homogeneous correlated cuts e=αt, d=βt with α+β<1, α,β>0. The exact remainder after subtracting π/e² is

    −π/t² [ α²/(4−α²)^2 + β/(1−β²)^2 ].

Since t=sinθ and the angular form has constant magnitude, the remaining symmetric open endpoint integral is proportional to ∫_η^(π−η)csc² θ dθ=2cotη. Its finite part after subtracting 2/η is identically zero for **each** fixed homogeneous ratio. This explicitly tests one actual common-domain intersection class. If the ratios vary smoothly with θ, with bounded derivatives and even endpoint jets, the same finite part tends to zero as max α,max β→0 subject to uniform C² bounds on their normalized profiles. For example separate any coefficient B(θ) above by a linear interpolation in cosθ between its endpoint values. The interpolation divided by sin²θ has zero FP; the difference is O(sin²θ) with a bound controlled by its C² norm. The latter norm is O(α²+β) for fixed profiles. Singular or unrestricted nonhomogeneous geometry does not obey that bound without more input.

The disconnected Wick product 1/[(z−v)^2(w−wbar)^2] is 1/(16t²(Im w)^2). Its loss from precisely the same closed collision disk, not from an independent integration domain, is

    (1/16t²) ∫_(|w−z|<e) d²w/(Im w)^2
        = π/(8t²)[t/√(t²−e²)−1].

For constant e/t the angular finite part remains zero after subtracting the symmetric open powers. There is another boundary at w→∞ (the mixed open puncture). It is important not to assert that the integral of this entire Wick product is zero without a specified collar. For example an outer semicircle |w|<L gives

    ∫_(Im w>d, |w|<L) d²w/(Im w)^2
      = 2√(L²−d²)/d + 2 arcsin(d/L) − π.

After subtracting 2L/d this has FP −π; an infinite-height vertical strip of width 2L instead has zero, and a square x∈[−L,L], y∈[d,L] has −2. These factors are independent of first θ and multiply t⁻², so their symmetric angular FP is zero in this separable example. They are not equal physical outer collars. A genuinely varying W-stub and simultaneous boundary collisions require the actual sewing. The same warning applies to the termwise pure-DD reference with neither W insertion: its residual CKV volume is different from this mixed disk, so pointwise cancellation of entire disconnected Wick products cannot simply be postulated.

The cross result (1) is insensitive to the w→0 and ∞ tails at fixed θ: K is bounded near 0 and O(|w|⁻⁴) at infinity. This does not justify removing every tail of the self, ND, potentially momentum-suppressed or ghost terms before the physical limits. In particular a momentum-suppressed coefficient multiplying a marginal pole may leave a finite term; a strict zero-momentum integrand does not evaluate that finite quotient. The DD result is an exact compact + specified collar check, not an evaluation of the full on-shell two-soft disk.

## 4. Constant-background physical mixed kinetic Hessian

There is a sharp, independent exact target for the *constant* background, not an assumption about propagating waves. SWY's mixed NS ground V_W=Δ S has h_m=1/2, with the four ND twists contributing 1/4 and the four-dimensional spin field contributing 1/4. Uniform constant metric rescaling maps the free X,ψ oscillator normalization to the new metric and preserves the same mixed boundary condition (Dirichlet or Neumann on each arc), hence the same fractional oscillator and spin weights. Canonical external W has C_D^−1/2, so the two factors cancel the disk divisor in its quadratic action. At coincidence there is no added stretched mass. Thus its tree kinetic eigenvalue is exactly the massless zero at every nearby smooth constant y,x; at fixed physical separation the exact quadratic is

    S_W=h R,  h=h_E y^−1/2,  R=Wbar W,    M²=√y/α′ fixed.

Here h_E includes the constant numerical normalization and the fixed Einstein separation squared; this is the precise D385/D383 chart. The constant RR shift leaves the kinetic eigenvalue unchanged: the independent auxiliary potential changes the pure topological tadpole rather than the interacting mixed kinetic matrix. This is not the propagating RR wave identity.

Use U=y(∂x+i∂y), V=y(∂x−i∂y). The exact mixed covariant Hessian in fixed canonical W coordinates is

    (U−i)V S_W = (V+i)U S_W = Δ S_W = 3 h R/4,
    Δ exp(−S_W) = exp(−hR)[(hR)^2/4−3hR/4].

The h R term (not a pure R term) agrees with D385's actual one-real-dilaton slope after two differentiations of the background dependence, including the tangent connection. Explicitly D=y∂y gives D exp(−hR)=+hR exp(−hR)/2, while D²−D contains the −3hR/4. For the entire charged factor Q=e^(2πiτ),

    Δ [Q exp(−hR)] / [Q exp(−hR)]
       = (hR)^2/4−3hR/4−2π y hR.

The last term is an amplified *disconnected* vacuum-source × mixed kinetic variation, and is not a new direct connected W² Hessian. It must be kept together with the other normalized marks and gauge/measure changes. In fixed string coordinates h is held fixed and the kinetic derivative is zero; the Einstein comparison introduces the displayed metric transformation. Both formulations are related by exact coordinate transport.

**Consequently the fully matched constant-background regular direct U,V W² source at h=0 has no mass-generating R coefficient.** This follows from the free spectrum and canonical kinetic action in each constant vacuum, not from assuming the entire string amplitude is harmonic. But a worldsheet cell (even physical external waves at finite momentum) need not implement that constant response by itself. The equality fixes the contact *sum* required in the correct chart, with retained modes kept rather than inverted.

## 5. Explicit Hessian sewing ledger, including a second neutral state

Use coordinate source variables u,v at the base in which ∂u,∂v are respectively the physical U,V tangent vectors there, held constant for the mixed derivative. The physical mixed tangent connection is then already accounted for by ∂u∂v, rather than adding another −iV by hand. Distinguish retained W from invertible massive mixed states H, and neutral removable states Z. On a genuine constant-background solution put Z=Z_*(u,v) with S_Z=0. In a canonical chart at the base W=H=Z=0, W and H are kinetic eigenvectors, so K_WH=0. The exact effective quadratic matrix after eliminating H is

    K_eff = K_WW − K_WH P_H K_HW,       P_H=K_HH^−1.

Differentiating twice at the base, with \mathcal D the derivative along the common neutral solution, gives

    (K_eff)_uv = \mathcal D_uv K_WW
        − (\mathcal D_u K_WH) P_H (\mathcal D_v K_HW)
        − (\mathcal D_v K_WH) P_H (\mathcal D_u K_HW).        (2)

The two minus signs follow by solving H=−P_H K_HW W in the action; they are exchange signs in the effective *action*. In exp(−S) every action term acquires the corresponding overall minus. No P_H derivative at order uv remains because each undifferentiated K_WH vanishes at the base. Equation (2) works for real matrix fields or for a complex W,Wbar pair with the common paired BPZ inverse and source labels. At h=0 the left hand is zero for the exact constant family in §4. Thus the direct action Hessian equals the two cubic exchange terms with a **plus** on the right. This is a precise physical necessary equality for the common constant regular sector; using K_eff=0 to set K_WW,uv=0 in one off-shell section would be incorrect. A simple exact check is K=T^T diag(0,K_H) T, where T has W-to-H columns u r_u+v r_v. K_WW,uv is nonzero and exactly canceled by the two exchanges.

The neutral background shifts in the direct term are essential:

    \mathcal D_uv K_WW = K_WW,uv + K_WW,Zu Z_v + K_WW,Zv Z_u
                        + K_WW,ZZ[Z_u,Z_v] + K_WW,Z Z_uv,
    Z_a = −P_Z S_Z,a,
    Z_uv = −P_Z [S_Z,uv + S_ZZ,u Z_v + S_ZZ,v Z_u + S_ZZZ[Z_u,Z_v]].

These are ordinary implicit-function derivatives for the invertible neutral complement with P_Z=S_ZZ^−1. In particular Z_uv uses the pure (Z;U,V) vertex and inverse-source variations, while K_WW,Zu/Zv use the mixed (W,Wbar,Z;U/V) vertices. K_WW,ZZ and S_ZZZ can also contribute at this order; their source-dependent state/frame pieces are not captured by just an independent U,V Gaussian exchange. No retained translation or zero-level stretched state can enter P_Z or P_H. Their collective-coordinate transport remains separate. The exact constant equation is therefore stronger than merely comparing the two-source disk to the W kinetic derivative: it specifies the sign and all lower source labels in the required action identity.

For the familiar neutral auxiliary ξ in SWY normalization, integrate its Gaussian exactly: exponent B=−J²/C_S, with J=J_0(u,v)+R d(u,v)+..., J_0(0)=0 and d(0)=−1/4. The coefficient linear in R in the mixed wave derivative is

    B_R,uv = −2R [ (d/C_S) J_0,uv
                 +(d/C_S)_u J_0,v +(d/C_S)_v J_0,u ].          (3)

The second and third terms include inverse/coordinate normalization changes. Under ξ′=λ ξ, J′=J/λ, C′=C/λ²; the product dJ_0/C is exactly invariant even for source-dependent λ, but its separated derivative pieces are not. The Agmon pure one-sided ξ real-dilaton covector and inverse, mapped by the algebraic change ξ_S=4iκ_A in D386, give J_0,V=+g_s C_S/2 and J_0,U=−g_s C_S/2 before dividing each scalar wave by κ to obtain unit U,V derivatives. In that algebraic normalization the single-source cross terms are +g_s R/(4κ) and −g_s R/(4κ), equal and opposite. They must be accompanied by the matching complementary one-sided vertical/primitive change (D346). These are **not** evidence for a nonzero physical independent W² source. The two-source J_0,uv and derivative of d are new data: one cannot obtain them from the pure Agmon VV or UV Gaussian exchange alone. Equation (3) is invariant only with all its parts and the compatible field-phase map.

### Actual additional neutral massive state, not an assumed new physical correction

There is also a nonzero relevant candidate in the ordinary neutral NS massive tower, even at h=0, beyond ξ. In the pure D(−1) neutral open sector select the matter state

    O_N = c e^−φ (Σ_(a∈ND4) J^a ψ^a)/√(2α′),    J=i∂X.

Here ND4 denotes the four directions which become mixed on the companion disk, not mixed conditions on the pure D(−1) disk itself. Its matter dimension is 3/2; its total L₀ at zero momentum is 1. The positive matter pairing Σ_a〈J^a J^a〉〈ψ^a ψ^a〉=2α′/(z−w)^3 gives the indicated unit normalization. This is an OFF-SHELL Siegel NS state, not a new physical massless state. It is related to the ND supercurrent by O_N,m=G_N/2, using SWY G_N=√(2/α′)Σ Jψ.

Its pure NSNS real-dilaton/one-O_N disk has a nonzero compact matter contribution with O_N at 0 and closed halves i,−i. With PCO on the first closed half, use `〈J(0) J(i)〉=−α′/2`, `〈ψ(0) ψ(−i)〉=−i`, right DD reflection −, and PCO factor −1/√(2α′). The angular-free bc factor is 2i and φ factor −i. In that fixed word the raw stripped source is +i tr_N(e)/2, after the 1/√(2α′) open matter normalization, before common disk and scalar-state phases and the local open-stub scale. Reversing the PCO to the other closed half reverses both the ψ and φ signs and leaves this same value. The ghost X term does not have total φ=−2 and cannot cancel this component. On the mutual physical dilaton screen tr_N(e) is the rank-two tangent screen trace /√8, nonzero. The overall raw i is an orientation/convention factor, not a standalone physical amplitude sign.

For the actual mixed W,Wbar/O_N cubic, put the ND boundary-changing pair at 0,∞ and O_N at p on the neutral D(−1) segment. Use the matter PCO on W, as in SWY B.1–3. The ghost branch has total φ≠−2 and vanishes in this three-open pairing. Since V_W is the ND NS superprimary with h_N=1/2, the N=1 mode algebra gives, in radial order,

    〈W∞| G_N(p) G_{−1/2} |W0〉 / 〈W∞|W0〉 = 2h_N/p².

Multiplying O_N,m=G_N/2 and the PCO matter −G_{−1/2}/2 yields −h_N/(2p²)=−1/(4p²) in that radial matter order. The reversed odd matter order changes its sign; the external ghost/cocycle and CP word must be paired consistently. The ordinary bc/φ three-open factor is nonzero (in the corresponding word, magnitude |p| after the W∞ normalization). The accompanying open local-coordinate scale is nonzero for the massive weight-one insertion. Thus there are nonzero actual compact pure and mixed vertices for a **neutral massive** exchange, and the local relative sign cannot simply be inferred from the exceptional ξ-only calculation. It is not a new independent physical coefficient: complete BPZ partners, action phases, ordinary open exchange and complement may and generally must cancel such coordinate-dependent contributions.

The canonical grade is clear, independently of those phases. The pure one-wave/O_N source carries g_s C_S^(1/2) (one canonical open factor and a disk). The mixed cubic carries C_S^(−1/2) R (three canonical open factors and one disk). The canonical massive inverse has L₀=1. Their product is O(g_s R), i.e. potentially ε⁻¹ for a direct regular mixed W² source. The leading fixed-M y-weight of that product is zero: the +1/2 and −1/2 weights cancel, g_s fixed. In a transported free oscillator frame the pure source tr_N(e), the cubic normalized matter coefficient and massive eigenvalue are independent of y at h=0; their explicit background-scale derivatives cancel. This is a concrete source calibration, not equality of second propagating-wave vertices. A one-wave complete subtraction already includes the massive tower; the new two-wave problem needs its differentiated contact/source and complementary cell, not an extra copy of this exchange. In particular the pure (O_N;U,V), mixed (W,Wbar,O_N;U/V), kinetic and other massive states are not determined by the known ξ¹ pair.

## 6. Relation to E and decision

D386 established E=4πi δ_U+C_join in D379's normalization, and the direct W² two-soft disk is one possible ε⁻¹ piece of C_join. Sections 1–3 remove a genuine free common-DD cross finite contribution in explicit nested/holomorphic and correlated homogeneous cutoff classes, with a new exact counterdiagnostic for radial averaging. The self term is checked in the same collision domain, with the remaining outer-frame caveat made explicit. Sections 4–5 supply the exact constant-background action target and the full derivative ledger required to realize it in an actual common cycle. The explicit extra O_N channel shows why just checking the κ¹ pair and the ordinary horizontal ghost component cannot establish the two-source Hessian.

The central gap remains equality of the *ordered propagating* U,V waves, with their field-strength/auxiliary, finite pole quotients, full moving-cut transport, all pair degenerations and remaining quantum W²/W⁶ channels, to the common constant source. The fact that the free constant BCC ground remains massless is not an independent proof of that equality. The selected DD cross finite zero is consistent with it, and the untransported radial finite is inconsistent with naive termwise subtraction; neither determines the full physical E or c_half.

Reproducer: [check_physical_projection.py](check_physical_projection.py) (exact plus numerical cross/cut checks, fixed-M Hessian, Schur complement and auxiliary derivative).

## Appendix: trace / traceless massive projection and independent BRST ghost check

This tightens the actual candidate in §5; the full finite sewn amplitude is still not inferred. Let O_D=G_D/√6 on the six-DD block, and O_N=G_N/2 on the four ND directions (both include c e^-φ). Their matter BPZ pairings are orthonormal: the supercurrent central coefficients are 2c_D/3=6 and 2c_N/3=4. The trace descendant T and independent traceless superprimary P are

    T=(2 O_N+√6 O_D)/√10,
    P=(√6 O_N−2 O_D)/√10.

Their matter components have weight 3/2. On the matter vacuum, G_{1/2} G_{−3/2}|0〉=2L_{−1}|0〉=0, and G_{3/2} on the normalized block states gives respectively 2 and √6. Thus positive G modes kill P, as do the positive L modes, but G_{3/2} T is nonzero. This is a concrete distinction from the total trace/ghost-descendant sector. At zero momentum both have L₀=1, so are not physical BRST cohomology; importantly **P is not BRST exact** in the ordinary state complex at that momentum, because its ordinary offshell superprimary BRST defect is Q(c e^-φ P_m)=−c∂c e^-φ P_m with nonzero coefficient. Trivial cohomology at nonzero L₀ from {Q,b₀}=L₀ means that *closed* states there are exact, not that every state is closed. The Siegel propagator includes this matter state and its BPZ dual. The trace descendant need not have only this simple defect and the full L₀=1 ghost sum remains necessary.

In the same raw pure one-real-dilaton word of §5,

    A_N=i tr_N(e)/2,   A_D=i tr_D(e)/√6,
    tr_N(e)=2/√8,     tr_D(e)=6/√8.

The mixed radial cubic with PCO on W has B_N=−1/(4p²), B_D=0, since W has no DD matter excitation at h=0. The real Möbius map f(s)=s/(1−s) of SWY's cubic sends the W punctures 0,1 to 0,∞ and the neutral puncture ∞ to p=−1. With the oriented infinity coordinate −1/s, the local neutral derivative is positive. This is a standard D(−1) segment fixture; the pure neutral coordinate at zero with positive scale sews by the usual opposite-oriented open plumbing wu=−q. Both T and P have the same offshell weight and therefore exactly the same local-coordinate and ghost propagator multipliers in this fixture. Use the unit matter projectors paired with the common NS b₀/L₀ strip, and translate the radial word and all its ghost signs together. The relative products are

    A_T B_T = (8/5) A_N B_N,
    A_P B_P = −(3/5) A_N B_N,
    A_T B_T+A_P B_P=A_N B_N.

For example the raw stripped A_N B_N=−i/(4√8 p²), in the specific radial matter/pure source conventions used above. It is not a convention-independent sign of a separately sewn action term. The relative −3/5, however, is independent of that shared phase and nonzero. Thus the gapped **traceless** primary projection itself is nonzero, separately from the trace and pure ghost states; it cannot be declared zero by using a trace-quartet argument. The action's complete propagator plus complementary vertex may cancel it, and its full finite scalar two-wave derivative is not computed. In the linear fixture the regular proper-time strip of this canonical state is (1−e^−L)/1 or e^−L/1; the two parts sum to one, and either piece alone depends on stub L. This is a specific, reproducible finite component of the offshell matched-source ledger, not a new physical counterterm. The algebraic subtraction of an artificial extra "independent massive" term would double-count the ordinary worldsheet cell.

An independent check of the separate D388 OSFT investigator's highest-φ two-PCO curvature is also included in the reproducer. With W=c∂φ at p, SWY's j₂=−b e²φ η∂η/4 gives three normal-ordered terms from its OPE with W:

    −(1/4):e²φ η∂η∂φ: − (1/2) ∂(e²φ η∂η)
       −(1/2):b c e²φ η∂η:.

The double contraction uses e²φ(z)∂φ(p)=+2 e²φ(z)/(z−p); η∂η is even when commuting past c. The b_p descender crosses the retained b to remove c in the last term, with sign +1/2. Wick ordering gives

    D=〈η(p)∂η(p)∂ξ(a)∂ξ(b)〉
      =−2(a−b)/[(p−a)^3(p−b)^3].

For degree≤4 F and H(z)=F(z)[J−2/(p−z)], the antisymmetric double derivative of P_p(b,a)=−[H′(b)/(b−a)−2H(b)/(b−a)^2]/4 is exactly −F(p)(a−b)/[(p−a)^3(p−b)^3]. For H with principal parts h₁/(p−z)+h₂/(p−z)^2 and opposite P_t sign, it is (h₁ D−h₂ D′)/4. The actual ghost principal parts of C4=C3/(z−p)+Creg are h₂=2A(p)C3 and h₁=−[A J C3+2A′ C3+2A Creg]. This independently verifies the reported compact QW-square relative signs, not its full vertical integration or collision boundary.

### Explicit matched one-W-raised seam: the apparent factor two is a section change, not an additional mode

The preceding massive projection can be calibrated on the actual one-scalar disk in precisely the same PCO section, which is stronger than comparison to the all-closed-raised density. For the mutually transverse tangent screen at h=Q=0 write d=6 common DD directions, n=2 tangent screen ND directions; the following Ward calculation works for either rank choice d+n=8. With z=e^(iθ), v=zbar and the consistent branch, define

    A(z,v)=(√(z/v)+√(v/z))/2,
    <J(z)J(v)>_W = α′ A/(2(z−v)^2),
    <ψ(z)ψ(v)>_W = A/(z−v)

in an ND direction. The W is an NS superprimary for the ND supercurrent, with no DD excitation. The contour of G_{−1/2} on the W at the origin can be moved to the two closed halves. In radial matter order W∞ ψ(z) J(v) G W0, graded contour signs give

    <ψ(z) J(v) G_{−1/2} W>_W
      = √(2/α′) <J(z)J(v)>_W − √(α′/2) ∂_v <ψ(z)ψ(v)>_W
      = −√(α′/2) ∂_v A/(z−v)
      = +√(α′/2)/(4v√(zv)).

Here ∂_v A=−(z−v)/(4v√(zv)). This can also be obtained by the separate excited twist and spin OPEs. The two PCO multipliers −1/2 and −1/√(2α′) produce +1/(16v√(zv)); the right ND reflection is plus. The W and closed ghost picture branches have the wrong φ charge for this section and do not appear. In the angular bc word above, with factor 2izv, the one-W-raised ND horizontal coefficient is +iz/8 per polarization. Reflecting the other PCO move gives +iv/8. Thus the reflection average is, with the common real polarization normalization,

    H_W dθ = i n cosθ/(8√8) dθ,
    H_C dθ = i(d−n cosθ)/(8√8 sin²θ) dθ

for the fully closed-raised section C. This fixes the relative sign in the shared radial/ghost orientation: the DD limit of H_W is negative in the i-stripped coefficient, whereas H_C has positive power and finite pieces. The vertical reflection-average primitive of D385 is exactly

    P_avg = −(z+v)/8 × (d−n cosθ)/[(z−v)√8]
          = i [d cotθ−n cscθ+n sinθ]/(8√8).
    dP_avg/dθ = H_W−H_C.                                  (4)

The primitive has only power singularities with no finite endpoint constant in the symmetric linear collar. Both sections' complete symmetric finite integrals agree (zero), but **their finite proper-time strip densities need not agree term by term**. This uses the actual Ward correlator and D385 primitive, not a hypothetical profile.

Near the D(−1) arc δ=π−θ, take t=tan(δ/2). In the explicit ordinary SWY fixture, f₃(w)=(w−2α)/(2w) composed with f(s)=s/(1−s) becomes (w−2α)/(w+2α); with the pure neutral node map a u and closed point i, sewing gives w=i a q and t=a q/(2α)=ab q/2 exactly, b=1/α. There is no hidden cubic coordinate correction in this fixture. The positive angular measure densities in t, before common i/(8√8), are

    C: [(d+n)+(d−n)t²]/(2t²) dt = (4/t²+2)dt,
    W: −2n (1−t²)/(1+t²)^2 dt = (−4+O(t²))dt.

The first line has constant +2 while W has −4. The explicit dP_avg in (4) precisely accounts for this unequal regular strip coefficient as well as the power term. Multiplying by g_s=2κ/π and dt/dq=ab/2, the regular q-density in i-stripped units is respectively +κab/(4π√8) and −κab/(2π√8). The second is exactly the negative-sign raw O_N product in §5 multiplied by g_s and the open local scale product ab (p=−1, shared orientation). The trace/traceless split above supplies its exact projected components. This resolves the factor-of-two and sign mismatch that would arise by comparing the PCO-on-W massive cubic against the differently sectioned fully closed-raised angular collar. The equality concerns the selected actual one-wave seam and its two trace-block components; it is not the complete two-wave contact, nor a proof that all other ghost/longitudinal components vanish in arbitrary sections.

For comparison the independent OSFT investigator's D388 MASSIVE-SEAM-CHECK has the same TL scalar contraction in an arbitrary symmetric matter tensor H, and derives the pure-arc DD open collar expansion π/t² Σ_(m≥0)(m+1)(d_cut/t)^(2m+1) in its own boundary-strip coordinates (here t is instead Im z). The leading regular term is a genuine gapped state sum, not an independent contribution when the full domain is integrated. Its half-integer radial ND series concerns the distinct moving BCC channel. These all-level checks and the explicit one-W PCO relation agree on the central bookkeeping result: the gapped contribution is real as a sewn component, yet its finite assignment requires the same projection/collar/vertical completion. It cannot be added a second time as a new independent constant correction.
