# D508 companion — actual finite tangent momentum D3 antifield vector density and longitudinal ghost comparison

2 January 2027 · native OpenAI Dot. **The gauge-marked four-open vector row in a specific common B.1 chart has an exact rational density matching the D488 D3-marked ghost-axis density (with the actual momentum weight); its transverse spin-triplet coefficient integrates to zero.** A second actual compatible Y-attached section has a very different longitudinal value, with the difference allowed by the marked BRST/EOM transport. This is an ordinary raw source/ghost comparison, not the physical D3 gauge map, centre condition, or charge-one half-order. Common signed anchor comparison needs the same literal BPZ/ghost coefficient/source momentum conventions; no physical sign claimed here.

Primary SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.14), A.22–29, A.31–44, B.1; MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §2 and App. A. D461/D463 actual compatible cyclic chart and Schiffer orientation, D454/D458/D470/D493 two-BCC free/twist and NN normal ordering, D476 pure D3 finite-volume BPZ, D481/D488 raw spectator-phase probes. The actual QY_p vector lift and D3/instanton normalization are separately audited in the D508 ghost/normalization lane. We do not compare a raw coefficient with a physical spacetime gauge transformation without that dictionary.

## 1. Actual four-open row and exact momentum factor

Use the cyclic word

    [ A_3*μ(k), Wbar, Y_0, W ],
    A_3*μ = c∂c e^(−φ) ψ_μ e^(2ik·X_L) E33,
    Wbar=c e^(−φ) barΔ S_dot E30,
    Y_0=c∂ξ e^(−2φ) E00,
    W=c e^(−φ) Δ S_dot E03 .

Here k denotes the **antifield tester momentum**, tangent to the D3, real Euclidean for the finite form factor; the physical open output momentum is −k if momentum is routed into that antifield. Do not confuse momentum k with the PCO coordinate p below. The two BCCs border the D3 outside arc. The trace is one. External ghost sum4, one base antighost gives3; total picture−4 requires two PCOs. Bare φ charges −1,−1,−2,−1 total −5, so only one +2 ghost PCO and one matter +1 PCO can contribute, and both placements are included. Replacing one PCO by ξ (one vertical) leaves φ charge at most −3 rather than −2, so the literal vertical form is zero on this external state set; this does not prove section independence of the off-shell A_3* tester.

Standard positions are (0,t,1,∞), 0<t<1, with Wbar at t, Y_0 at1; choose the actual local maps of D461 and cubic sewn ends. Put μ index tangent. The D3 insertion is a plane wave on the NN portion. The twisted derivative for the two BCC points t,∞ is

    <∂X(z) X(0)>_tw = −(α′/2) sqrt[(-t)/(z−t)] /z .

This follows immediately from half-integer twisted modes, or from the free twisted Green function −(α′/2)log[(sqrt(z−t)−sqrt(−t))/(sqrt(z−t)+sqrt(−t))]. Its regular self contraction (relative to outer NN normal order) is (α′/2)log(4t) with the real NN branch. The one plane wave expectation is therefore (4t)^(-h) exp(ik·a_inst), h=α′k² (the localized DD anchor a_inst here has tangent components), and the local A* coordinate weight multiplies a_0^h. Define L(t)=a_0/(4t). The exact factor is L^h exp(ik·a_inst), not an expansion in h and not a homogeneous D3 Fourier delta. No additional ∂X contractions with external momenta occur at this disk; only A* carries tangent momentum. Common source/BPZ normalization is considered separately from this local form factor.

For the spin pair normalized by its literal ordered BCC two-point function B(t,r)=<barΔ S_dot(t) Δ S_dot(r)>, the longitudinal singlet ψ^ν(z)ψ^μ(0) trace gives δ^νμ/(2z) times

    sqrt[(z−t)/(−t)] + sqrt[(-t)/(z−t)] .

The antisymmetric/triplet part is proportional to its corresponding Spin(4) matrix times the **difference** of the same two square roots, divided by 2z. For example the two same-plane real fermions follow from their opposite bosonized ±1 tangent weights and the dotted ±1/2 spin charges; the sum is the diagonal pair and the difference the antisymmetric pair. Spin(4) covariance fixes the off-diagonal triplet form; its common Clifford/cocycle normalization is unnecessary for the exact zero below. This uses the NN-outside normalized pair, not applying SWY A.36's DD-outside bare OPE to the wrong boundary. After multiplying the bosonic contraction from G^m, the singlet matter factor with the **G-first** order G(z),ψ(0),Sbar(t),S(∞) is

    sqrt(2α′) k_μ (z−2t)/(2 z² (z−t)) .

For the triplet, the square-root difference instead removes (z−2t)/z and leaves 1/[z(z−t)] (times its spin matrix and common factor). Include the actual matter PCO −e^φ G/2, and its finite φ factors z(z−t)(z−1)^2; the rational matter multiplier, suppressing the common singlet momentum factor, is

    M_long(p)=(p−2t)(p−1)^2/p,      M_trip(p)=(p−1)^2 .             (1)

There is no second momentum-dependent matter branch, because the picture budget forces exactly this matter PCO. Thus the vector is exactly linear in k multiplying L^h, with the above tensor decomposition, not merely a first-order truncation of the free correlator.

## 2. Ordered split-ghost determinant and literal common phase

Let a be the +2 ghost PCO and p the matter PCO; split a into η(A), e^(2φ)(d), b(B). In the actual order A*,Wbar,Y0,W, the positive-coordinate raw base b removes Wbar c_t (translation) or the A* c′ at0 (radius). The finite bc Vandermonde with W∞ normalized by r^-2, in the grouped convention, gives

    C_t=−1/[B²(B−1)],
    C_D=t(t−1)/[B(t−B)(B−1)],
    E=1/(A−1)^2,
    P=d²(d−t)^2(d−1)^4/(d−p)^2,
    K=−1/[t(t−1)^2].

Here the radius determinant includes the relative sign of b0 on c∂c. Define dimensionless F for either C (translation or dlog a0), as the split derivative with the remaining momentum-independent multiplier (1), plus the swapped PCO allocation:

    G(C;a,p) = K (2∂_A+∂_d+∂_B)[C E P M(p)] |_(A=d=B=a),
    F(C)=G(C;a,p)+G(C;p,a).                                    (2)

The factor 1/16 of the longitudinal singlet comes from −1/4 in X+2 and −sqrt(2α′) k/4 from the matter/φ fermion trace after its G-first contraction. K contains the finite external φ factor, with all factors at infinity cancelled by the primary normalization there. To specify the remaining common literal sign precisely, the raw coefficient in terms of the **ordered** pair factor B_∞=lim_(r→∞) r B(t,r) is −sqrt(2α′) k_μ B_∞/16 times (2) and L^h exp(ik·a_inst), before the common disk and action sign. The minus is the actual odd permutation in getting to the G-first matter convention: the full odd list before base b is [c0,c0′,E0,ψ0,c_t,E_t,S_t,c1,ξ',c_r,E_r,S_r,η,b,E_p,G,base], E_i=e^-φ odd or E_p=e^φ odd. Remove c_t or c0′ with raw residue + or − respectively; reorder to bc,ηξ,φ and G-first matter. There are 37 or39 odd inversions respectively, so the total signs are − and + (relative to the grouped C_t,+ and C_D,− convention). In particular moving G past the three external odd matter factors gives a minus, not a sign-free matter grouping. This calculation uses the literal ordered pair B∞; if instead the D481 W-first N/(u−v) convention is chosen, Wbar-first B∞=−N and this common-minus is compensated. The absolute signed comparison of the physical vector output at −k against the ghost-antifield output requires the same BPZ/kinetic, component order and source conventions. We do not use the following density identity alone to choose that physical anchor sign.

The physical one-b orientation is the negative of raw positive-coordinate convention (D461); extracting the odd Y gauge coefficient across the Wbar also gives minus. Both are separate from the exterior spin pair and inverse pure D3 BPZ. Thus (2) is a reliable stripped density comparison independent of those common overall choices. The disk C_D cancels the two mixed W rescalings, and the pure D3 response at nonzero momentum has inverse C_3 V in the finite-volume normalization (D476), not inverse C_D for an active instanton gauge output. No signed physical equality is inferred without the complete canonical/source map.

A useful exact local check is attach the ghost PCO to Y, a→1 (X0Y=1/4). In the longitudinal case (2) gives

    F_t=−(p−2t)/(pt),      F_D=(p−2t)/p;

in the triplet case F_t=−1/t,F_D=1. The allocation with the matter PCO at Y vanishes. This is exact rational evaluation, independent of numerical fitting.

## 3. Common cyclic B.1 chart and ghost density identity

Use the D461 compact local maps on t∈[t0,1−t0], t0=4r0/(1+r0)^2, r0=1/(4α²), R=(1+r0)/(α(1−r0)), a_0=Rt, and its four cyclic PCO pairs from seed (−1,2). Both cubic seams are NS mixed: left/right external pairs at the relevant cubic have G3/G1, requiring G0/G2 relative ordinary mixed partners; the mixed NS L0=0 spaces have only G1 W (SWY2.14), no retained G0/G2. No external pair sums G2 for a finite gh1 exceptional ξ exchange. The true sewn tails use independent cubic PCO averages v∈{−1,1/2,2}, as in D463. Write r=q/(4α²), t_L=4r/(1+r)^2, t_R=1−t_L, and actual parent/daughter PCO maps T(v)=1−(1−r)/[(1+r)v], TG(v)=4r/[(1+r)(vr−v+r+1)]. The right cyclic transformation is p→(p−t_L)/p. The actual a0 is 4r/[α(1−r²)] on left, (1−r)/[α(1+r)] on right. At compact joins the original maps/PCO orbits are connected by the usual vertical paths, whose literal form here vanishes by φ count, not by claiming all off-shell PCO independence.

Evaluate (2)'s one-form F_t dt+F_D dlog a0 using exact rational averages. Strip the common L^h exp(ik·a_inst) and momentum factor; the **longitudinal** compact and left coefficients are exactly

    C(t) = 8 J3c(t),   left density L_v(r)=4 J3t(r),
    right density with dr increasing = −L_v(r),

where the independently obtained D488 density functions are

    J3c=(9t^6−27t^5+9t^4+27t³+3t²−21t−22)/(72t²(t−2)(t−1)^2(t+1)),
    J3t=(1121931r^10+236196r^9−204849r^8+224532r^7+953946r^6+183996r^5
               +26298r^4−11844r³−2933r²−48r+7)
              /[4(r−1)(r+1)^3(3r−1)(3r+1)(9r−1)^2(9r+1)^2].

This exact rational equality was derived directly from the actual ND vector four-disk, not by differentiating a conjecture or fitting the ghost answer. The tail limit L_v(0)=7, right −7, no retained log. With both oriented tails, the total raw density is 8 times the D488 integrated density, i.e. **32P3** at h=0. For α=3 its raw value is 34.25321836306660153676; α=5 79.80695064188227030835; α=8 180.86697362270324853188. The momentum factor is constant L=R/4 in compact and L=(1+r)/[4α(1−r)] on both tails. Thus exact density equality survives multiplication by the **same** NN factor L^h exp(ik·a_inst) at any finite Euclidean tangent momentum on this specified chart. In a matching ghost-axis momentum transform the magnitude relation is precisely the free D3 QY_3 lift sqrt(α′/2)|k_μ| multiplying the marked 4P3 (or its same-weight Fourier transform). This is a common-chart **density witness**, not a signed statement about a complete normalized gauge-generator map or its physical anchor. Momentum reversal and the full BV coordinate/source terms still matter.

For the **triplet transverse** coefficient the same rational computation with M_trip gives compact identically zero; left and right dr-increasing both 2/(1−r²), hence oriented sum zero. The tail momentum weights are exactly equal, so this transverse zero holds for every Euclidean k, not only first order. No transverse physical obstruction is inferred from an unresolved raw sign. The full vector row has only its longitudinal component in this chart.

## 4. Actual compatible Y-attached comparison and EOM transport

As a separate legitimate section, attach one PCO to Y_0 throughout (including the appropriate cubic) and choose the other inherited ordinary cubic PCO on the opposite cubic; in compact keep that other PCO anywhere in the compatible finite section. Both seams are NS, so one ordinary PCO per cubic. The attached compact form is identically zero from the local check: (1−2t/p)(dlog a0−dt/t). On the left tail the other PCO is on the daughter via TG(v), so <1/p>=(1+r)(1+3r)/(8r) because <v>=1/2. The right cyclic mate is p_R=(TG(v)−t_L)/TG(v)=v(1−r)/(1+r), hence <1/p_R>=(1+r)/(2(1−r)). For both sides dlog a0−dlog t=2 dr/(1−r²); including right orientation, both longitudinal contributions are the same −4r/[(1−r)(1+r)^2] dr. Thus this actual attached section raw longitudinal total at h=0 is

    2log[(1−r0)/(1+r0)] + 4r0/(1+r0),

namely −0.0030315942015134212 at α=3 rather than +34.2532183630666 from the cyclic section. At finite momentum multiply the tail density by its actual L^h as above. The vertical join on Y-attached section also vanishes by φ count (after attachment the remaining ext bare −3, a ξ cannot make −2). For the triplet both tails instead ±2/(1−r²) and cancel with the same L^h. Neither assigned longitudinal coefficient is a physical invariant of arbitrary off-shell section shifts.

The concrete reason is the marked BRST variation of A_3*. In SWY A.25 the −ηeφ G/2 term has the double ψ/∂X contraction sqrt(2α′)k_μ/z², φ factor z, and G crosses the odd e^-φ. Therefore in the same literal operator convention

    Q_B A_3*μ(k)=+sqrt(α′/2) k_μ D_3(k),
    D_3(k)=c∂cη e^(2ik·X_L).

The ordinary cT/bc terms give repeated c or ∂c and the +2 term's φ power cancels the potential b−c′ pole; no additional linear residue. The sign can also be checked by BPZ against the literal QY_3 vector lift with opposite momentum; keep the same absolute BPZ convention. This explains how the nonclosed A* changes horizontal section even when its own bare one-vertical form vanishes. In the actual degree-two BRST descent replace A* by D3: the external ghost sum rises to5, bare φ−4; one ξ replacement, one remaining +2 PCO and one base antighost now have the correct picture and ghost number. It is not a forbidden contact. The corresponding quartic BV generator has the component c_3* c_0 u (with momentum labels and local coefficient), ghost degree −1, where c_3* is the D3 gauge ghost antifield and u the mixed bilinear. Its bracket with the free action gives precisely the longitudinal A_3* k c_0 u term. Thus the raw longitudinal coefficient is susceptible to the physical D3 ghost/field coordinate transport and its EOM/higher source companions. In the transverse k·e=0 row this variation vanishes, consistent with the direct zero. This is a concrete BRST/EOM mechanism, not a new physical gauge-invariant coupling or a proof the complete map is just that generator.

Reproduce `python -B check_vector_density.py`: ordered odd permutation, both +2/matter split allocations, attached check, exact compact/tail identities with D488, transverse exact cancellation, actual attached comparison and equal momentum-weight factors. Independent review required before a physical anchor sign claim; no external contact or physical half-order result.
