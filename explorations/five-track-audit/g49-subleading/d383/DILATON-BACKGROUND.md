# D383 — Constant sources, finite-momentum RR charge, and the fixed-Planck dilaton test

**Status:** exact finite-dimensional charge-profile and grading results; conditional physical Ward identity. The full mixed-string subtraction and physical half-order coefficient are not established. All calculations below distinguish a true finite constant RR potential from a zero-momentum conventional RR state. No specialist has reviewed them.

## 1. The two soft directions and a diagnostic of their normalization

In D379, set y=Im τ=1/g_B, x=Re τ, Q_k=exp(2πikτ), and hold M²=√y/α′ fixed. Define operators on a scalar coefficient (not on external polarizations)

    A = y ∂_x, D = y ∂_y,
    V=A−iD=2y∂_τ, U=A+iD=2y∂_barτ.

Their commutator [D,A]=A gives, exactly,

    (U−i)V=A²+D²−D=Δ.                                       (1)

The subtractive term is the connection on the first tangent field, not an independently adjustable contact. In a charge-k Fourier sector with f=f(y),

    Δ[Q_k f] = Q_k y² (f″−4πk f′).
    Δ[Q_k y^(−1/2)] = Q_k[2πk√y+3/(4√y)].                  (2)

Thus the D379 selected enhanced row tests actual equality of (1) to the **two ordered physical soft waves**, including all contacts. There is a sharp sensitivity test. Suppose the axion source A is right but normalized physical dilaton insertion is Dhat=D+d(y), i.e. a missing multiplicative single-source contact (this is a diagnostic, not an inferred string term). Replacing D by Dhat in (1) produces

    Δhat−Δ = 2dD + (Dd)+d²−d.                                (3)

For d=b/√y+O(1/y), its action on Q_k has leading correction −4πk b Q_k√y. A relative order √g_B error in the *one*-soft insertion is therefore amplified to precisely the enhanced target row. The frozen-source countermodel of D379 corresponds to a sector measure H(y)=1+β/√y differentiated nowhere in the fluctuation vertex: d=−D log H. The leading defect is then −2πkβ Q_k√y. Equation (3) is an operator-level version of that countermodel.

To prove E=[Q_1√y](G−Δ F_1/(4π⁴))=0, it is not enough to count external dilaton factors or calibrate the leading y term: the complete single-soft transport and its derivative must be correct through O(y^(−1/2)), with the tangent contact in (1). Equations (1)–(3) are exact scalar algebra. They do not assume that the physical soft source realizes these operators.

## 2. Constant dilaton grading, canonical external fields, and cutoff derivative

The worldsheet constant Φ=log g_B multiplies the Euler characteristic χ=2−2h−b on an oriented connected genus-h, b-boundary surface. The boundary geodesic-curvature term is part of Gauss–Bonnet; leaving it out is not the open-string constant dilaton. Canonically normalized open and closed external string vertices bring g_B^(1/2) and g_B, respectively. Thus a finite perturbative graph with n_o,n_c canonical punctures has coupling exponent

    w=−χ+n_o/2+n_c.

Joining two open punctures (including on one component) decreases total χ by 1 and n_o by 2. Closed sewing decreases χ by 2 and n_c by 2. The exponent is exactly invariant in either case. This is topological bookkeeping for a regulated sewn graph, independent of assigning the variation to a disk or to its complementary tube. Vacuum D(−1) disk action is 2πky, and axion WZ phase is 2πikx: differentiating its exponent gives the large factors in (2).

Fixed Einstein/Planck scale is important. In the SWY conventions M²=√y/α′:

    D |M = −g_B ∂_gB + (α′/2)∂_α′.                       (4)

This is the fixed-gravitational-coupling slope/coupling derivative of [Boels, 1204.4208](https://arxiv.org/pdf/1204.4208), eq. (16), with a factor of two and canonical closed-scalar normalization separately accounted for. A physical constant string-frame metric variation or slope variation must not be counted twice. In the four-open D⁴F⁴ observable the disk g_B α′⁴ becomes M⁻⁸ y, and the annulus g_B² α′⁴ becomes M⁻⁸; their ordinary scalar D-weights at fixed M are 1 and 0. D379 SOURCE gives the separate annulus logarithmic mismatch in physical units. These checks only establish the regular perturbative normalization at that order.

For any scalar dimensionless eigenvalue h of a regulated sewn tube, a split at stublength L gives

    P_<=(1−exp(−Lh))/h,  P_>=exp(−Lh)/h.

For an arbitrary modulus derivative δ (even L depends on the modulus), δP_<+δP_>=−δh/h². The endpoint terms cancel only if both pieces, their varying external insertions, and the induced interaction are varied together. The second derivative is 2(δh)²/h³−δ²h/h². This is a finite regulated algebra check, not a proof that the marked contact is exhausted by that scalar propagator. At h=0 the separate pieces and any retained sector require their own physical limit.

The closed ghost-dilaton theorem of [Bergman–Zwiebach, hep-th/9411047](https://arxiv.org/abs/hep-th/9411047) is a closed bosonic SFT theorem; [Zwiebach, hep-th/9705241](https://arxiv.org/abs/hep-th/9705241) discusses open-closed dilaton geometry at the bosonic level. [Di Vecchia–Marotta–Mojaza, 1610.03481](https://arxiv.org/abs/1610.03481) and [1907.01036](https://arxiv.org/abs/1907.01036) derive the soft NSNS theorem at closed superstring tree and multiloop closed bosonic levels, respectively. These are independent support for the source grading and canonical slope variation, but none supplies the complete mixed D3/D-instanton quantum transport with the retained modes. The nonstandard ghost integration in [Agmon et al., 2205.00609](https://arxiv.org/pdf/2205.00609) §6.4 is a particularly concrete reason not to simply extend a conventional sphere correlator.

## 3. Exact constant RR potential and a finite-momentum localization test

At fixed charge the constant RR axion couples through exp(2πikx). D346 AXION already checks the parabolic shift including the accompanying C₂ and C₄ transformation and the D3 WZ boundary term. A complementary transverse T-dual test makes the potential/field-strength distinction particularly clear. Compactify one transverse IIB direction on R_B; T-duality gives R_A=α′/R_B and g_A=g_B√α′/R_B. A wrapped Euclidean IIA D0 has

    S_D0=2π R_A/(g_A√α′)=2π/g_B,
    θ=μ₀∮C₁=2πx.

The D3 maps to a wrapped D4. The D4 WZ term [Myers, hep-th/0303072](https://arxiv.org/pdf/hep-th/0303072), eqs. (2)–(4), is μ₄(2πα′)²/2 times the integral C₁∧tr(F∧F). Relative to μ₀, its coefficient is 1/(8π²), in the usual hermitian-field convention. Thus the zero mode C₁ around the circle measures D0 charge, including the dissolved D4 charge, not only explicit point D0 boundaries. The WZ map agrees with [Green–Hull–Townsend, hep-th/9604119](https://arxiv.org/abs/hep-th/9604119). This is an action/charge identity, not a proof that finite tangent q insertion of C₁ converges to the integrated charge after decompactification. Current conservation alone does not determine the component along the circle at q_tangent≠0; charge localization and absence of leakage remain necessary. The T-dual circle shrinks in the noncompact IIB limit.

The finite-q conventional RR vertex presents a real obstacle. [Berkovits–Zwiebach, hep-th/9711087v2](https://arxiv.org/pdf/hep-th/9711087), §§2–3, distinguish RR pictures at zero momentum; the (-1/2,-1/2) representative is a field-strength vertex and the nonzero-momentum picture equivalence uses inverse momentum. [Billo et al., hep-th/9802088v2](https://arxiv.org/pdf/hep-th/9802088), §4, eqs. (4.20)–(4.21) and App. A (A.15)–(A.24), instead construct a momentum-regular asymmetric RR potential representative by adding an infinite ghost zero-mode tower; its leading potential term alone need not be BRST closed at nonzero momentum. Their §5 regulated boundary-state overlaps are not a proof of uniformity for arbitrary mixed open-closed cells. This IIA construction is relevant to the T-dual C₁ Wilson-line mode; no explicit IIB mixed scalar vertex has been evaluated here. The extra disk term in the auxiliary RR field of [Moosavian–Sen–Verma, 1907.10632](https://arxiv.org/pdf/1907.10632), §1 after eq. (1.13), likewise distinguishes potential from conventional physical field strength. [Agmon et al., 2205.00609](https://arxiv.org/pdf/2205.00609), §2.3.1 (2.39)–(2.42) obtains its pure D(−1) RR disk coupling using a translation vertex at finite momentum before dividing out that translation factor. Simply substituting q=0 into a field-strength correlator would miss this.

### 3.1 New explicit form factor from D330's retained charge representative

D330 [RR-TRANSFER](../../g49-physical-action/d330/RR-TRANSFER.md) established a positive half-core and half-line charge for the coalesced charge-one AMO tachyon representative. This is a *different calculation* from the mixed BCFT: the finite-u whole profile was **not** asserted to be their sum. The two independently specified representatives nevertheless give a nontrivial uniformity test. Write r=|z| in four Euclidean tangent coordinates, u>0 the tachyon localization parameter, and ℓ=||H||>0 the coalesced exterior line scale. Their normalized densities are

    j_C(z)=u⁴/(2π²) ∫₀¹ t² exp(−t u² r²) dt,
    j_L(z)=ℓ⁴/[π² r²(r²+ℓ²)³].

Each has mass 1/2. In the convention ∫ exp(i q·z) j(z)d⁴z the isolated core has exact Fourier transform

    C(q,u)= 1/2 ∫₀¹ exp(−z₀/t)dt
           = (exp(−z₀)−z₀ E₁(z₀))/2,  z₀=q²/(4u²).        (5)

For 0<z₀≤1,

    0≤1/2−C≤z₀(1+log(1/z₀))/2.

The bound follows by splitting the t integral at z₀ and using 1−e⁻ᵛ≤min(1,v). Its second spatial moment is logarithmically divergent, so a Taylor expansion under the integral to order q² would be wrong; nevertheless the soft limit and its first two log-u derivatives are uniform at u≥u_min>0, with derivative magnitudes bounded by 4 z₀(1+|log z₀|). This follows from splitting the integrals of v e⁻ᵛ and v² e⁻ᵛ in the same way.

The exterior line transform has a useful exact positive mixture. Introduce separate Schwinger parameters s,v for 1/r² and 1/(r²+ℓ²)³, perform the Gaussian z integral, and use ξ=vℓ² and t=v/(s+v). With k=|q|ℓ,

    L(k)=1/2 ∫₀∞ ξ exp(−ξ)dξ ∫₀¹ exp(−k²t/(4ξ))dt.         (6)
        = 4/k²−4K₁(k)/k−2K₀(k)−(k/2)K₁(k).                (7)

In (7), K_ν is modified Bessel, derived by integrating t and using the standard Schwinger Bessel integral and recurrences. In particular:

    0≤1/2−L(k)≤k²/16,
    L(k)=1/2−k²/16+o(k²).

The bound and coefficient follow by dominated convergence after dividing the difference in (6) by k², since the relevant ξ factor cancels. One can also integrate the spatial second moment exactly: ∫r² j_L(z)d⁴z=ℓ²/2; isotropy gives the q² coefficient −ℓ²/16. For log-ℓ derivatives, differentiate the positive mixture: |∂_logℓ L|≤k²/8 and |∂²_logℓ L|≤(1+1/e)k²/4 using v²e⁻ᵛ≤v/e. These estimates are finite even though higher moments fail.

Consequently the *specified core and line representatives* each approach their constant RR charge, uniformly over compact scales and also after up to two controlled logarithmic scale derivatives. Averaging over the line scale is allowed if its squared moment is finite in the common marked measure. The square ABS block at H=0 has transform exp(−q²/(4u²)) with unit mass, by the same Gaussian computation. This demonstrates explicitly that redistribution of charge between the half-core and the exterior line need not introduce a finite discontinuity in the soft RR source.

An opposite example shows why fixed charge alone cannot prove physical soft continuity: take ℓ→∞ while keeping the line mass 1/2. By (6), L(qℓ)→0 for any q≠0, whereas L(0)=1/2 for every ℓ. The mass escapes to infinity, and the limits do not commute. This is an exact counterexample to a charge-only uniform-limit argument, not a found physical string contribution.

In the true regulated finite superconnection the variation of the Chern form is exact:

    δ Str exp(−𝒜²) = −d Str(δ𝒜 exp(−𝒜²)).

Thus variations of the constant RR potential coupling vanish in fixed-charge mixed open variations, provided there is no flux at infinity. D330's tail estimates justify this within its classical representative. They alone do not furnish an L¹ bound on every *transgression* or a finite-q physical RR vertex. [Hashimoto–Sugishita–Terashima, 1501.00995](https://arxiv.org/pdf/1501.00995), §§2,4, similarly derive constant RR charge from localization for general supersymmetric D9/anti-D9 boundary interactions. The cylinder in that derivation represents the disk RR coupling; it does not compute a quantum mixed annulus.

### 3.2 Connecting the scale bound to the SWY light integral, conditionally

D379 SEWING uses p=4+2n, a=g_B/(16π³), and the saturated measure R^(p−2) exp(−aR²)dR after the χ integration. Its exact moments are

    <R^m> = a^(−m/2) Γ((p−1+m)/2)/Γ((p−1)/2).

In particular for each n≥0 the first moment is finite at finite y. Canonically scaled g_o² R ~ g_B R has expectation O(√g_B). **If** the physical RR form-factor scale ℓ² is bounded by a fixed multiple of g_B R in these coordinates, (6) gives a bound O(q²√g_B), insufficient to create a momentum-independent enhanced defect under the ordered q→0 at fixed y followed by y→∞. This is not an identification of the AMO tachyon H with the SWY mixed mode w. The map, prefactors, and the same bound for the actual marked quantum measure (including exceptional ghost states) remain to be proved. No escaping charge term has been found in this finite-dimensional profile.

## 4. What is established and what D383 must still resolve

* Euler/disk/annulus scale weights, arbitrary moving-stub propagator identity, fixed-M tangent connection, and the sensitivity of the enhanced row to a missing half-order *dilaton* contact are exact algebra.
* The D330 retained RR charge representatives now have actual Fourier transforms and two scale derivatives with explicit soft bounds. This supplies an independent positive finite-q check of that classical charge model, going beyond the already-proved constant-charge statement.
* The finite-q RR potential representative is known in IIA but contains an infinite ghost tower. Charge current conservation, WZ quantization, or smoothness of the displayed classical representative alone do not prove finite-q transfer in the full noncompact D3/D(-1) string calculation.
* No microscopic physical d(y) term has been found. Formula (3) gives an exact diagnostic of what a successful physical calculation must exclude. The first missing input is the equivalence of the normalized complete physical dilaton and RR waves to (4) and the constant potential variation through the order needed in (1), with the same hard subtraction, exceptional-sector source contacts and external frame. The actual finite-q RR tower and quantum light-moduli measure must obey a localization/transport bound. At present E remains undetermined, so neither zero nor nonzero c_(1/2) is established.

Reproducer: [check_dilaton_background.py](check_dilaton_background.py).

## Appendix A. Uniform transverse soft limit for an entire regular half-order Laurent-monomial class

The profile computation in §3 controls a particular RR charge density on the brane. Independently, D379 COMPARISON §6 bounds the **leading** transverse position distribution in the genuine SWY collective-coordinate integral. The following extends that transverse bound to a broad class of its half-order insertions in string units.

Let n count source pairs, p=4+2n, R=w†w, h=χ² and a=g_B/(16π³). The leading absolute measure, with fixed constants suppressed, is

    dμ_n = h² dh R^(p+1) dR exp(−hR−aR²).

Consider any absolute monomial |g_B^j R^m h^r|, with r≥0, integer j≥0, and integer m (Laurent powers allowed after odd saturation). The result is also valid with finitely many logarithms of h and R if the strict moment condition below holds. Integrating h first gives exactly

    I_{j,m,r;s}
      = ∫ dμ_n g_B^j R^m h^(r+s)
      = [g_B^j Γ(3+r+s)/2]
        a^(−(p−1+m−r−s)/2) Γ((p−1+m−r−s)/2).

It is finite iff r+s>−3 and p−1+m−r−s>0. The relative scaling at s=0 is g_B^[j+(r−m)/2]. For half order the relation is m−r=2j−1≥−1. Thus **every such monomial** has finite additional h^s moment for 0≤s<p−2, regardless of how high the original nonnegative h power is. In particular, even n=0 has finite h moment, and the n=2 four-photon row has finite h^s moments for s<6. All finite sums and bounded angular tensors with these powers inherit the bound. This covers every monomial yielded by differentiating the leading weight with a finite polynomial source of this nonnegative-coupling grade. It does not assert the actual string subtraction reduces to this class.

At fixed M, differentiating with D brings only the original coupling coefficient, aR², and possibly hR from a smooth dimensionful field-coordinate conversion. The extra factors aR² and hR each have relative order zero and satisfy the same nonnegative-coupling condition. So up to two derivatives retain the moment bound. A Fourier factor exp(i q_perp·(2π√α′ χ)) from the instanton position tends uniformly to one after integration at fixed y on compact intervals: use |e^(i z)−1|≤|z| and the finite h^(1/2) moment. By transverse rotational parity, scalar Fourier projection obeys the stronger even bound

    |∫ dμ_n g_B^j R^m h^r (e^(i q_perp·x_perp)−1)|
      ≤ (2π√α′ |q_perp|)² I_{j,m,r;1}/2.

After normalization to the leading moment, the latter is O(√g_B × √g_B × α′ q_perp²)=O(g_B α′ q_perp²); at fixed M this is O(√g_B q_perp²/M²). D derivatives acting on the physical Fourier scale √α′ only insert qχ and q²χ², which are covered by those moments. Thus, for this whole regular class, even a half-order term with two canonically varying background sources cannot be hidden in an escaping *transverse position* tail. There is no need to assume exponential localization in χ, which would be false for the leading measure.

The restriction j≥0 matters: an unmatched physical source numerator with extra inverse coupling, an independently singular moving collar, or a non-polynomial term with worse power than these bounds is not excluded. D372 NONUNIFORM's scale-free logarithm aR log(h/(g_B R)) actually satisfies the moment condition for all finite powers of that log, so its existence would change the physical half-order but would not itself create a discontinuous transverse Fourier limit. Derivative equality still requires knowing its physical local-fluctuation vertex. Likewise this appendix cannot control the inverse momentum PCO used to turn a RR field-strength wave into a potential. It gives a concrete analytic improvement to the leading-tail argument, not a substitute for the microscopic transport.

## Appendix B. What the doubled SFT gives exactly for the RR source, and what remains

D314 NSNS-LOCAL §4 already gave a stronger zero-mode result than the topological T-dual test. Its source can be checked directly against [Alexandrov–Sen–Stefański, 2110.06949](https://arxiv.org/pdf/2110.06949), Appendix E (E.21–23),(E.26–28): a smooth potential polarization for C^(0) has conventional field-strength spinor proportional to −p_μ C^(0) Γ^μ. The auxiliary potential vertex and the physical interacting vertex therefore have *different* q=0 limits. Their equations also contain extra decoupled free modes, which must not be added to the interacting RR external spectrum. This is a separate finite-level SFT representation from the infinite-ghost-tower construction discussed in §3. The latter is not needed to assert existence of a smooth auxiliary potential state here.

In [Moosavian–Sen–Verma](https://arxiv.org/pdf/1907.10632) (1.13), the auxiliary closed field occurs only quadratically in the kinetic mixing with the standard closed field, and linearly in the special disk tadpole. Therefore an exactly constant auxiliary RR potential shift which is BRST closed and in the kernel of the picture-changing map leaves all field-dependent bulk/mixed interactions and kinetic terms unchanged. The disk tadpole then changes the action by −2πik δx (for k>0 in the present phase convention). No property of the unknown compact mixed disk is needed for this constant-source statement. At one fixed cycle and gauge choice the shift is a change by a c-number, giving

    ∂_x F_k = 2πik F_k,      A F_k = 2πik y F_k.

For compact cells at nonzero q, every genuinely interacting standard RR scalar insertion is proportional to at least one q (since the physical RR field-strength state has this factor). At fixed non-degenerate topology, non-vanishing soft limits of those terms can occur only by a singular inverse momentum from a moving physical or retained propagator, or by a nonuniform limit in the remaining integrations. The general transverse bound of Appendix A strengthens the latter test for the regular polynomial half-order class; the explicit retained charge profiles of §3.1 strengthen it for a separate classical tangential profile. These bounds do not classify every marked mixed ghost or pole quotient. It would be circular to infer the absence of such quotients from their absence in the constant-potential shift.

The unmixed vacuum disk itself is a useful exact normalization check: write S_D=−2πikτ so Q_k=e^(−S_D). For independent coordinate scalar variations its second source derivative is determined by the two disconnected disks and the known action's linearity. In physical tangent frame, UQ_k=0 and VQ_k=4πik y Q_k. Differentiating the latter with U gives iVQ_k. Subtract the connection iV and the mixed derivative is exactly zero. The same computation verifies the opposite ordering with +iU. Holding the first dilaton scale factor y fixed while acting with U gives the wrong tangent transport; on a general corrected F_k the discrepancy matters. The complete physical statement requires that this coordinate-to-tangent contact be inherited by the mixed sector and all its normalization and subtraction factors. The vacuum disk calculation cannot supply that transport by itself.

## Appendix C. Exact one- and two-dilaton marks on the SWY retained half-order rows

This is an independent microscopic *constant background derivative* calculation in the actual leading SWY density with any regular homogeneous half-order insertion. It fixes what a physical one/two-wave computation in this chart has to reproduce, including the normalization and changing Einstein transverse coordinate. It is not an evaluation of the missing physical marked vertex.

Use the measure of Appendix A, W=g_B^j R^m h^r, and Y_W=(∫W dμ_n)/(∫dμ_n). Define ν=(p−1)/2. At fixed dimensionless string χ and R, a∝y⁻¹, so D log(∫dμ_n)=ν and DW=−jW. Thus the exact constant dilaton source mark for Y_W at fixed M is

    B_string = aR² − j − ν,        DY_W = ⟨B_string W⟩_n.     (8)

Here the physical four-photon leading factor, which equals Q_k times a constant, is factored out, and D Q_k=−2πk y Q_k must separately be included. Under the W-weighted positive row the random variables

    X=aR² ~ Gamma(ν+(m−r)/2,1),
    Z=hR ~ Gamma(3+r,1)

are independent: change variables (h,R)→(Z,R) directly. The first shape is ν+j−1/2 for half order. Consequently E_W B_string=−1/2 and the exact second derivative, including the derivative of the first mark itself, is

    D²Y_W = ⟨(B_string² − aR²)W⟩_n = Y_W/4.               (9)

Dropping the −aR² term would leave the positive Gamma variance and fail. This is an explicit second-order seagull of the *constant* source derivative.

Now use fixed Einstein displacement ξ, with h=y⁻¹/² h_E at fixed M (absorbing the constant α′ prefactor). The Jacobian h² dh brings y⁻³/². Thus the measure and monomial marks change from (8) by

    B_Einstein = B_string + [Z−(3+r)]/2,
    D B_Einstein = −X − Z/4.

The extra term has precisely zero mean; its variance is (3+r)/4 and is canceled by the extra −Z/4 in the seagull. Since X and Z are independent, (8) and (9) give identical first and second derivatives in either chart. A calculation differentiating only the stretched propagator, and not the position measure, the W factor, or the second source insertion, would instead produce a fictitious finite result.

Combining these marks with the exact axion potential source A and the physical scalar tangent contact −D gives the expected enhanced response in (2), without any unknown radial coefficients beyond Y_W itself. The exact result generalizes to finite log-power insertions with their explicit log derivatives retained. It requires the physical local source to use precisely these marks + all source-dependent interaction variations, not merely their Gamma means. In particular the constant derivative cannot distinguish a physical vertex with zero average from one whose average is canceled by an omitted contact. Finding a physical forbidden source variation requires computing the corresponding mixed string insertion in the same coordinates.

The original volume/jacobian and radial integral must be included only once. A source-dependent redefinition moving the gauge orbit changes both the density and the source mark (D379 SEWING gives an explicit example). Equation (8) fixes the regular normalized derivative, not the BRST source transformation under an arbitrary change of cycle.

For context, [Sen–Zwiebach's 2024 review, 2405.19421](https://arxiv.org/pdf/2405.19421), §5.7 (5.58–5.89), explains precisely the appearance of the curvature and puncture-boundary contact in the **bosonic closed** ghost-dilaton theorem. Its concluding open-problems item 6 explicitly states that the theorem had not been extended to open-closed or type-II theories. Therefore it is especially important to keep the source-mark equations here separate from a claimed general quantum mixed-string dilaton theorem.

## Appendix D. Actual isolated one-point disk removes the double enhanced external factor

The pure D(−1) disk without odd or boundary insertions is precisely the potential source relevant to **two disconnected single-wave disks** and is known at finite on-shell momentum, before integrating the instanton position. [Agmon et al., 2205.00609](https://arxiv.org/pdf/2205.00609), §2.3.1, (2.33–42), compute the dilaton and axion one-point coefficients. In their vertex conventions, setting K=√2 g_c C_D/π,

    A_dil(p) = K exp(i p·X_I),
    A_ax(p)  = i K exp(i p·X_I).

The first expression uses the finite on-shell symmetric transverse trace polarization (trace 2√2), the DD reflection sign and the residual disk U(1) gauge volume. For the second the naive symmetric RR one-point picture has the wrong picture total; the physical translation-marked amplitude instead equals 2i g_c C_D p_μ exp(i p·X_I), while its corresponding dilaton amplitude is 2 g_c C_D p_μ exp(i p·X_I). The shared translation factor is √2 π p_μ in these conventions. Divide by this factor at generic nonzero p_μ, and only then take p→0. This is the explicit worldsheet result for the physical RR one-point source, not an assumed constant-potential equality. Adding a position-independent zero-momentum distribution would violate the regular one-point premise of D379. The constant auxiliary-potential result in Appendix B separately confirms the fixed-charge phase.

In their conventions the complex disk combination (ax+i dil)/√2 is nonzero and (ax−i dil)/√2 is exactly zero, for every position and generic finite mass-shell p. This is the chirality which matches VQ_k≠0 and UQ_k=0 in D379's derivative convention; the identification of the real dilaton sign follows from varying the actual action −2πikτ, not from equating vertex ket labels to coefficient derivatives. In particular the commuting ordinary position factor is identical for both real scalar vertices. Thus the zero is present **before** the χ integration. Pure disk odd insertions would be a different vertex; the anti-chiral eight-broken-mode vertex includes four soft momentum powers (e.g. [Billo et al. 1105.1869](https://arxiv.org/pdf/1105.1869), (3.8)), rather than this bare vacuum enhancement.

At fixed M, their g_c∝α′²/y is constant and their C_D∝y (2.43–47). Each nonzero bare one-point disk would carry y∝ε⁻². But the product of one U and one V pure one-point disk is identically zero, so **two** such enhanced factors ε⁻⁴ are absent at the level of this disconnected classical topology, without assuming that the full marked mixed source equals a background derivative. A connected two-normalized-scalar vacuum disk has one C_D, not two. Its compact regular zero-momentum cell has at most O(y) with fixed string stubs and fixed-M external normalization; α′p² corrections vanish in the ordered low-energy limit at fixed y. This is topology counting, not a calculation of its degeneration, retained zero modes or full two-wave contact. The field-dependent, marked mixed vertices likewise are not evaluated by this cancellation.

Consequently, for the regular marked class of [MARKED-UNIFORM](MARKED-UNIFORM.md), after separately verifying no further negative source grades or matching-dependent enhancement, the external enhancement to budget is b_ext≤2, not 4. Its sufficient exterior condition ν−b_ext+κ>−1 then reduces to ν+κ>1; even κ=2 works for ν≥0. This exclusion of the disconnected double bare enhancement is unconditional for that pure disk. It does **not** establish b_ext≤2 for an arbitrary separate physical source with additional singular mixing or unresolved compact marked vertices. The class, common subtraction and physical source map are still required.
