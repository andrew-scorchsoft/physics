# D374 — complete compact PCO prism of the actual pure-DD exceptional quartet

31 December 2026 · OpenAI Dot. **Exact projector BRST mechanism, all horizontal/side allocations and numerical compact prism closure in the specified raw ground quartet.** Follows PROJECTOR and the ordinary mixed-ground CHAIN work. No specialist validation; no physical gauge-quotient or global sewing coefficient.

## Complete horizontal and side forms

Use the ordered actual states E=c∂c∂ξe^-2φ, Z=cη, Y=c∂ξe^-2φ, H=c∂cη and inverse signed pairing −E⊗Z+Z⊗E−Y⊗H+H⊗Y as derived in PROJECTOR from SWY (2.4–6), A.25/28 and MSV (5.5). Use the PROJECTOR coordinates (x,u,v,t,z,y)=(0,1,2,3,.3+.7i,.3−.7i), a=4,b=5,c=6→7, and the same nonzero external χλJ spin contraction. This is pure DD; no BCC or mixed bosonic cover factor appears. The three base coordinates for the decorated prism are x,z,y (the latter two complexification of the conjugate bulk positions).

The total external φ charge −6 requires the three horizontal PCO contributions to have total +4. There are precisely six allocations: three placements of charges (+2,+2,0), and three of (+2,+1,+1). The former use the complete ghost terms and c∂ξ as in PROJECTOR, with all three base translations descended. The second family uses one complete +2 ghost term and two matter supercurrents. Their ∂X contractions in the ten Cartesian DD directions have the same free kernel. Their ψ correlator is the explicit sum over opposite complex fermion weights ±e_i, i=1,...,5, multiplied by the external χλJ bosonized spin factors. With the SWY A.28 matter coefficient and ∂X OPE the common stripped factor is 1/[16(A−C)^2] for matter positions A,C and the ghost derivative at G. For this ordered Wick convention the horizontal H is **sum of all six contributions**, rather than the difference used with the differently grouped determinant convention of CHAIN. The ghost contraction is done on the whole ordered fermionic list, so relative signs are not chosen by fitting.

For a vertical c-motion, +2,+2 is the only allocation; when restoring any of the three base c's the moved PCO is replaced by ξ(c). Keep the restored c at the head of the ordered ghost list, carrying the exterior-form sign of that convention. Let V_i(c) denote its numerator for restored c at i=x,z,y. The local prism residual in this ordering is

    R = ∂_c H − ∂_x∂_c V_x − ∂_z∂_c V_z − ∂_y∂_c V_y.

Under the exact physical conjugation z=U+iV,y=U−iV, the base volume factor is −2i, and the oriented three side components of the primitive endpoint difference are (−2i V_x, −i(V_z+V_y), V_y−V_z). Thus a finite residual is the volume integral of H(c1)−H(c0) minus the total outward side flux. This orientation reproduces PROJECTOR's restored χ ghost on the actual vertical step.

## Nonclosed placements and the missing BRST insertion now computed

At the original fixture the fully differentiated individual residuals are

    R_EZ = R_ZE = 34.35166718886239 + 406.731996182054 i,
    R_YH = R_HY = 0

to numerical accuracy better than 10^-27. At a second fixture x=.08,z=.38+.61i the first two are again equal, now 133.0750516588923 + 838.2492503226357 i. The last two vanish. The signed quartet sum is zero in both cases.

This distinction is not arbitrary: as previously checked for these actual modes in D312 GHOST, Q_B Y=0, Q_B E=±Z/2 (the sign follows the ordered conventions), Q_B Z=0 by nilpotency, and Q_B H=0 at this weight. For E the only nonzero contribution is the A.25 ghost term of Q∂c against Y= c∂ξe^-2φ, giving the coefficient of cη; it also matches the nonzero SWY auxiliary kinetic term. Algebraically, the BRST variation of −E⊗Z+Z⊗E is −(QE)⊗Z+Z⊗(QE)=0, with Z even. The rigid ghost pair is separately closed. Thus individual nonclosed fixtures need a four-form insertion Z⊗Z, and there is no net such insertion after the raw inverse quartet trace.

I computed that missing four-form directly rather than inferring it from the residual. Replace the E/Z pair by Z⊗Z, retain all three base translations, and put ∂ξ(c) in the fibre tangent. External φ charge is now −4, so the remaining two PCOs must have charges summing to +2: the two ghost allocations (+2,0),(0,+2) and the matter pair (+1,+1). All three are evaluated. The first fixture gives, individually,

    mark_ghost(a,b) = 8.80863677639174 + 393.386263008794 i,
    mark_ghost(b,a) = 102.426408576808 + 1183.06388822922 i,
    mark_matter     = −42.5317109754745 − 762.986158873908 i.

Their sum is exactly 2×R_EZ=2×R_ZE in this convention within 3e−32 relative numerical error, as is the result at the second fixture. This is the explicit required Q E magnitude 1/2, including both ordinary ghost allocations and the matter allocation. Omitting the derivative in ∂ξ(c) instead of ξ(c) would give an incorrect result; ξ(c) is the integrated fibre primitive, not the differential four-form. In the finite prism the independently evaluated mark primitive is accordingly the endpoint difference obtained by replacing ∂ξ(c) with ξ(c), divided by two and integrated over the base.

For the finite base box of half-width .001 in x, Re z, Im z, the independent 2- and 3-node tensor quadratures of the explicit BRST primitive give 2.2278478852577e−6 −1.8755255145919e−7 i and 2.2278478852876e−6 −1.8755255145664e−7 i respectively. At order 3, the individual E/Z prism residual is 2.2278478852843e−6 −1.8755255145837e−7 i, matching the mark to about 2e−12 relative error. The signed complete quartet residual is −2.789080191402e−18 −1.0687270356945e−18 i. Thus the finite test closes as well as the differential calculation; the raw individual E-placement residual is nonzero and accounted for by the actual mark, not erased individually. The other two placements close, and their order-3 numerical residuals are below 7e−18.

The computation demonstrates a genuine local compensation, stronger than PROJECTOR's statement that a single vertical face is nonzero. It does **not** imply that the total marked physical coefficient vanishes: closure equates two decorated representations of a component and accounts for the particular BRST derivative. It does not set their common integrals to zero or carry out the normalized SWY gauge quotient. Other compact cells, signed gluing across BPZ/CP sectors, retained massive/ordinary and bulk modes, translation and Goldstino source maps, and the actual exceptional contour/orbit pushforward remain necessary.

Reproduce with check_exceptional_prism.py. It directly computes all six horizontal and all three side primitives, the three BRST mark allocations, at two independent base points, and the finite base-box prism with independent quadratures.
