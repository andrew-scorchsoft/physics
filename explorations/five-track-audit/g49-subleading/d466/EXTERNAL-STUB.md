# External mixed radius transport in the finite retained chart

2 January 2027 · native OpenAI Dot; independent hostile review completed. Exact finite-dimensional retained chart and source-contact test. It is not a derivation of the nonlinear string-field background/source transformation, the full physical gluing prescription or the charged half-order coefficient.

## 1. Actual external state and local-coordinate dilation

Use SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.14–18),(2.22–27),(3.3),(3.7), Appendix B.1, and D450's exact B.1 plumbing/mixed scalar disk. Write dimensionless real normal r=x/(2π√α′), h=|r|². The actual unintegrated NS mixed primary W has c e^(-φ) Δ S and the R mixed primary μ has c e^(-φ/2) Δ Θ. Both acquire the **same** extra weight h at geometrical common-DD separation, as in SWY (2.16). The R kinetic numerator is linear in the displacement, distinct from L0=h, as checked in D451. Both CP orientations have the same h. The normal T-dual local plane wave producing h is a convenient free oscillator representation, not a statement about global RR duality. For an additional actual inward external coordinate dilation, old local w=e^(-L) new w, L>0, a canonical primary insertion transforms by e^(-Lh). This holds also in the appropriate dual R picture at the same L0 (canonical X0 commutes with L0); it is not a change in the physical LSZ of the D3 photon on shell. At h=0 the multiplier is one. The fixed B.1 local geometry and D450's contact terms are not recomputed here; only the relative external dilation is used.

Define s(r)=e^(Lh). At fixed r compare two representations of one **retained field insertion**: local coordinate radius is shrunk by e^(-L), so to preserve the original complete insertion require new retained coefficients w'=s w, barw'=s barw, μ'=s μ, barmu'=s barmu. Equivalently old coefficient is s^(-1) times new. This includes all actual mixed external factors, not just the hard mark. The DD coordinates r, λ, chiral θ and canonical DD auxiliary Gaussian variables are unchanged. This is a finite linear field chart at every real r; it is invertible even if not uniformly bounded as r→∞. One may instead choose the admissible reference coordinates and canonical Fock coefficients from the outset, reserving only internal damping lengths as in D458/D460/D462, so no such inverse external coordinate comparison is needed. Here we quantify it when used.

## 2. Exact Gaussian, quartic/Yukawa, auxiliary and measure

SWY (2.26) writes the real-leading even action a u²+h u, u=barw w, a=α′²(g_YM^(-1))²/2>0, plus mixed Grassmann mass barmu M μ, M=−2i r·Σ, and the two dotted Yukawa insertions (each one W and one μ), with the actual exponent signs there. The Berezin convention is SWY (2.18),(3.3); no absolute measure of a complex oscillatory integral is silently substituted for it. The transformed action at fixed new fields is exactly S(r;s^(-1)w',s^(-1)barw',s^(-1)μ',s^(-1)barmu',λ), so

    u=s^(-2)u', mass_W=h s^(-2)u',
    mass_R=s^(-2)barmu' M μ',
    quartic=a s^(-4)u'^2,
    each dotted Yukawa=s^(-2) times its primed polynomial.

Every additional finite polynomial mark of W-degree b and μ-degree m is pulled back with s^(-b-m), including both CP partners. The normalized DD auxiliary is unchanged: equivalently use its completed real Gaussian representation ∫d³D exp[−D²/(4a)+iD·v(w)]/(4πa)^(3/2), v_i=barw σ_i w. Rank-one identity Σ_i v_i²=u² gives exp(−a u²). This is the real completed auxiliary contour convention corresponding to SWY (4.10–11) and D452, not a claim a negative Euclidean quadratic can be used on the real contour. In primed coefficients D·v gets s^(-2), giving the required quartic s^(-4); no auxiliary Jacobian.

For W two complex bosons, d⁴w scales s^(-4). For μ four complex Grassmann pairs (eight independent entries), d⁸μ scales s^(+8), because Berezin integration has reciprocal scale. Thus the actual density Jacobian is

    d⁴w d⁸μ = s^4 d⁴w' d⁸μ',  J=s^4,  log J=4Lh.

This sign matters. At separated h>0 the exact SWY two-complex-boson Gaussian (2π)^2h^(-2) is multiplied by s^4 under its new mass h s^(-2), and the four-complex-R determinant det M=16h² is multiplied by s^(-8); with J=s^4 the product is unchanged (N_str=1/(64π²) gives one). The DD/dotted variables are not rescaled; the determinant is a Grassmann identity, not a bare positive square root of h. At h=0 the Gaussian determinant formula alone is not a normalized bosonic measure, but a>0 quartic gives an honest W integral and the mixed/dotted algebra is finite. The same substitution proves equality for that integral, any finite source polynomial and its absolute Berezin coefficient. Specifically at every fixed real r,

    ∫ d⁴w d⁸μ d⁸λ e^(-S) O
      = ∫ J d⁴w' d⁸μ' d⁸λ e^(-S') O'.

The equality is exact after the honest W change of variables and finite Grassmann substitution. If the physical unprimed integrand had the D447 weighted χ moment envelope, the integrated primed coefficient inherits it even though raw primed polynomial coefficient bounds need not be uniform in r. At each fixed r the W contour is carried to itself by a positive scalar dilation; its quartic coefficient remains strictly positive. No arbitrary exchange of nonuniform integrals, no new χ Jacobian and no noncompact χ boundary are needed for this pointwise assertion. A further integration of those coefficients over the same real χ chart has identical absolute values and hence the same finite moments.

## 3. Constant physical scalar and photon source derivatives: the required missing row

Let Y be a **dimensionless** geometrical D3 normal displacement, so h=|r−Y|²; the physical length change is 2π√α′ Y. D451 checked the exact separated free geometric mass Hessian, and D450 the on-shell W-pair two-scalar disk at r=0, including its retained inverse-propagator contact. The present result concerns a further local radius chart comparison of that geometric quadratic family; a finite-momentum physical scalar vertex has additional source/contact partners and is not equated to a constant derivative here.

If radius chart coefficients are defined at each value of the background by s(Y)=e^(Lh(r−Y)), the transformed kinetic matrix K'_W=e^(-2Lh) hI and R mass M'=e^(-2Lh) M(r−Y). Differentiation at fixed primed W gives (h_i=∂_Yi h, h_ij=2δ_ij):

    K'_{W,i}=e^(-2Lh)(1−2Lh)h_i I,
    K'_{W,ij}=e^(-2Lh)[(1−2Lh)h_ij+(4L²h−4L)h_i h_j] I,
    M'_i=e^(-2Lh)(M_i−2L h_i M),
    M'_{ij}=e^(-2Lh)[ M_ij−2L(h_i M_j+h_j M_i)
                                     +(4L²h_i h_j−2L h_ij)M ],
    (log J)_i=4L h_i, (log J)_ij=4L h_ij.

M_ij=0 for the actual linear SWY free mass. The naively transformed old derivative h_i e^(-2Lh) misses −2Lh h_i e^(-2Lh); the extra Hessian is not optional. At coincidence h=h_i=0 the quadratic scalar calibration h_ij is unchanged, as expected; this hides the separated defect if only zero-background scalar disks are checked. Differentiating the Yukawa/auxiliary/quartic supplies their analogous s-power partners. The full quantum density e^(−S')J may be written e^(−S_eff') with S_eff'=S'−log J=S'−4Lh, not the opposite sign. The source-free entry −4Lh is the coordinate Jacobian, not an independently calculated instanton potential.

A corresponding finite-flux geometric free quadratic family uses D454's NS mixed ground splitting K_W=h I+T, T=(arctan|f|/π) n·σ (dimensionless active physical f=2πα′F_phys, n=f/|f|). Along a fixed active flux axis, the exact local pair-normalized photon current is the derivative of this T; off-axis D454/D455 require the projected covariant derivative and its nonflat connection, not a frozen Cartesian derivative. R mixed ground weight remains h (the angle-dependent bosonic and R spin-twist conformal energies cancel, Billò et al. [hep-th/0511036](https://arxiv.org/html/hep-th/0511036v2) §3.3.1 (3.37), in either CP/ray convention; D454 fixes the active NS chirality separately), hence its L0 dilation is S_R=sI_4; its kinetic numerator may require physical source transport and we do not postulate a finite-f R interaction matrix beyond this weight. The external NS scale is S_W=exp(LK_W) with positive Hermitian real f; w'=S_W w and barw'=barw S_W on the real conjugate contour. The old bosonic Jacobian is det(S_W)^(-2)=e^(-4Lh) since tr T=0; mixed odd Jacobian remains s^8, so total J=e^(4Lh). The conjugate CP pair requires the row right inverse, not multiplying both entries by the same matrix in the same index slot.

In this specified spectral family the primed free matrix K'_W=K_W e^(-2L K_W) exactly. At f=0, in the dimensionless physical photon normalization of D454, J_i=(σ_i/π). The fixed-new-coordinate derivative is

    K'_{W,i}=e^(-2Lh)(1−2Lh) J_i.

The merely pulled-back original W-pair photon mark would be e^(-2Lh) J_i. The actual coordinate-dependent source derivative therefore has the additional −2Lh e^(-2Lh)J_i term, with no f derivative of the determinant Jacobian because tr T_i=0. As before a zero h comparison hides it. For the physical finite-angle wave the finite-field LSZ factor in D454 is a separate external-wave convention; this radius comparison uses the same wave normalization on both sides, not identifying the physical hard full amplitude with the derivative of an ordinary primary. Away from f=0, in a transported matrix frame, the derivative of S_W is the genuine covariant Duhamel formula

    ∇_i S_W = L∫_0^1 e^(L(1-t)K_W) (∇_i K_W) e^(Lt K_W) dt.

Include both left/right field factors, and if identifying the free spectral derivative with the local photon use D455's projected connection. The Maurer–Cartan form of the pure field-coordinate rescale in a fixed coefficient chart is not itself that physical nonflat projected connection. At real f the positive map preserves the contour and the transported quartic remains positive even if the finite-angle mass has a negative eigenvalue. This theorem is a formal Taylor source comparison about f=0 or a finite real geometric family, not a separate claim of stable BPS finite-flux vacuum.

## 4. Exact retained super-divergence and canonical antifield partners

Write the old superfield coordinates z (even W, odd μ; others spectators), y=S(p)z, p background sources such as r,Y,f. S is the real-even block map including conjugate partners; J=Ber S^(-1) evaluated at p. In the coordinate comparison ρ'(p,y)=J(p)ρ(p,z) for any density ρ=e^(−S_old)O. At fixed y, ∂_i z=−A_i z, A_i=S^(-1)∂_i S as the full block map (for right-acting bar variables use the corresponding right Maurer–Cartan form). ∂_i log J=−Str A_i. The exact chain-rule identity is

    ∂_i ρ'(p,y)=J[(∂_i ρ)(p,z) − div_z((A_i z)ρ)].

For example the scalar map A_i=L h_i I gives Str A_i=(4−8)Lh_i=−4Lh_i and reproduces every Jacobian/contact sign above. Using left derivatives in odd variables, div(vρ)=Σ_a (−1)^|a| ∂_(z_a)(v^a ρ) for even v; its Leibniz rule gives (Str A)ρ+(Az)^a∂_aρ on an even density. Finite Berezin total derivatives integrate to zero; the W boundary total derivatives vanish at each fixed r by the actual positive quartic, including finite polynomial source insertions and derivatives. Hence the physical background derivative of the integrated coefficient in this exact chart is invariant under the local dilation when all source/measure partners are carried. Further derivatives give corresponding iterated divergences, and again hold pointwise in r. This is a particularly simple example of the canonical-source issue in D451/D453/D457; it does not require a χ-dependent noncompact boundary theorem because the transformation acts in W/μ at fixed χ.

There is a classical BV canonical lift of the p-dependent coefficient change when p includes retained normal χ: the cotangent pullback Σ z_old^* dz_old+χ_old^* dχ = Σ z_new^* dz_new+χ_new^* dχ makes the old mixed antifields the dual Jacobian transforms, and shifts χ_old^* by Σ z_new^* (∂χ S) z_old (with the chosen graded cotangent ordering). These are finite additional marked antifield terms if χ-dependent source changes are differentiated. The ordinary field density has the preceding Berezinian; the quantum action transformation must carry it or the corresponding quantum BV half-density correction, not assume classical canonical lift has unit gauge-fixed field Jacobian. The exact change-of-variables proof avoids claiming an actual global BV integration contour.

## 5. Concrete wrong-tail and the actual SFT distinction

A falsifier for ignoring these partners is already in the SWY leading retained action. Full saturation of all eight dotted λ and eight mixed μ gives u⁴ exactly, independently of r (SWY (3.3)). A common geometric transverse scalar mass seagull has the mark u (constant normalizations from D450/SWY). For the actual real W radial volume d⁴w∝u du, a>0, its absolute χ radial coefficient is proportional to

    R(r)=r^5 ∫_0^∞ u^6 exp(−a u²−r²u) du,    r=|r|.

Set v=r²u; R(r)=r^(-9)∫_0^∞ v^6 e^(−v−a v²/r^4)dv. The integral tends to Γ(7)=720 by dominated convergence; a nonzero lower bound for r≥1 also follows from v∈[1,2]. Thus the actual reference scalar-mark tail is r^(−9) times a bounded positive constant, and its first seven powers of r remain integrable. An inverse radius source factor with two W legs, s²u=e^(2Lr²)u, but keeping the old Gaussian/quartic, old Yukawa saturation and old measure frozen, produces exponentially divergent tail r^(−9)e^(2Lr²). This is an explicit negative control even at fixed nonzero coupling and unshifted real χ, not merely a loose upper bound. It is not asserted to be an actual physical source. Complete transported primed coordinates and all factors in §§1–4 undo it exactly by substitution. Additional canonical physical tensor/polarization factors multiplying the scalar source do not change this radial diagnostic.

**Do not confuse this coefficient comparison with changing the actual SFT stub decomposition.** Standard perturbative open/closed SFT may hold the quadratic BPZ kinetic term fixed while shrinking interaction-vertex radii; the complete hard/soft graph prescription and induced higher vertices then change. Two actual inward stubs on a sewn state of kinetic L0=h put e^(−2Lh) in its ordinary propagator numerator. The complementary regular factor is (1−e^(−2Lh))/h, equal to 2L at h=0, with the genuine b0 and R picture map X0 as appropriate; it is the same finite-contact partition calibrated in D450/D451 at actual sewing. That regular contact must be matched, not replaced by a pole-only subtraction. A retained mixed ground level must be removed whole from the hard propagator and represented in the explicit light chart; this formula is not permission to insert 1/h (or an assumed missing finite ground contact) into that retained density. The exact linear external-field chart lift is a possible choice in the same geometric separated free representation, but it is not the complete nonlinear MSV transformation between two differently glued fixed-kinetic theories.

**Decision.** Pure local external dilation itself is no longer a reason that a tame χ envelope in a chosen admissible geometric chart must fail: compare it with consistent retained fields, density and source partners or simply fix those admissible external coordinates from the outset. The missing physical ingredient is the actual finite-χ **coincident OSFT→separated BCFT** interacting source/collective-coordinate map, together with the common higher-vertex and inherited PCO/corner chain, physical external LSZ and Ward boundary. Neither the exact finite chart proof nor this wrong-tail example computes that map or proves the complete amplitude/half-order vanishes. No priority or specialist claim.
