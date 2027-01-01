# D388 — ordinary RR×RR mixed disk: exact compact spin kernel and closed collision

1 January 2027. **Actual tree-worldsheet component, not the full physical source.** Two ordinary RR scalar *field-strength* states and two zero-displacement mixed NS grounds with both PCOs on the mixed states give a nonzero finite-momentum compact integrand. At leading double-soft order their massless closed-channel collision reduces to two explicit angular power terms with zero symmetric finite parts. This tests the candidate enhanced two-wave mixed contact in D386. It does not justify applying an inverse momentum to recover a retained RR potential, omitting the exceptional or overlapping sewings, or setting the full physical E to zero. No specialist review.

## 1. Subspace, picture census and normalization

Primary sources: [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.11–14),(2.22–24), (A.36–39), (B.2–3); [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1), (2.25–28),(2.36–42),(2.54–56); [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), (1.2),(1.9),(1.13),(1.18–22), §2. Repository references: D348 RR-DISK, RR-DISPLACED (one RR source); D385 DISK-EXCEPTIONAL (mixed scalar and algebraic contacts); D386 CLOSED-RR-SEAM and SOURCE-CENSUS (potential distinction and topology weights).

Fix the two open NS BCC ground primaries at 0,∞, the D3 arc positive real and D(-1) arc negative real. Ordinary bulk RR scalar vertices at z,zbar and w,wbar have picture (-1/2,-1/2), two W states each -1. Total picture -4 requires two PCOs. Intrinsically apply one SWY X0 to each W in a fixed affine-germ chart. The raised open vertex has the B.3 matter term proportional to c τ^m σ_m S and the ghost term proportional to η exp φ ΔS. The latter is impossible here by φ-charge conservation: the two RR pairs already have total φ-charge -2, and the other raised W has φ-charge 0 or +1. Thus the surviving terms have both W's ND excited twists at h=0. These are on-shell W grounds; changing the PCOs globally still requires the common decorated-chain boundary terms. In particular two PCOs cannot be dismissed by the one-PCO vertical φ rule in D348: replacing one PCO by a ξ difference leaves the other X's e^(2φ) term capable of balancing the total φ charge.

Use the residual positive dilation to set |z|=1; the remaining real moduli are θ=arg z, ρ=|w| and ψ=arg w. In this gauge the bc/Faddeev-Popov measure follows from fixing 0,∞ and the radial dilation at z. Its determinant is constant at |z|=1; the unfixed second puncture has ordinary area measure ρ dρ dψ (up to the total chosen orientation). This is different from the pure DD disk, where PSL(2,R) can instead fix three real closed coordinates. I keep the overall RR vertex and bc normalization common and quote **relative spin/φ coefficients**, not an absolute four-point scattering normalization. Local open picture coefficient before the bosonized fermion matrix is 1/√(2α′) in SWY units (see D348); the real-axis spin factor 1/√2 then gives B.3's 1/(2√α′). The ττ two-point relative to ΔΔ is α′ δ_mn/4, from A.38–39. Each real-axis spin product is 1/2; the two real axes of each complex ND plane give 1. In this connected contraction the two complex planes have equal weights, so the normalized spin component is the average of the two raised ND spin weights a=(+,+)/2 and -a. Restoring the two equal plane weights and the two pre-spin PCO coefficients gives the common factor 1/4 before the overall RR and mixed external-state normalization. A change of common spinor orientation may reverse both kernels but not any relative signs or a vanishing finite part.

For the first exact slice take both null RR momenta in a common complex normal plane, p proportional to e_+, k proportional to e_-; p·k≠0, no tangent components. Their bosonic contractions with τ in the ND planes vanish identically, so the ττ connected contraction above is complete at h=0 on this slice. Normal SO(6) symmetry makes the double-soft scalar polarization proportional to p_D·k_D. For the second slice take the RR momentum plane in ND. The same connected contraction gives the leading two-soft term p_N·k_N; additional contractions of one or both excited twists into the momentum exponentials contribute two additional soft momenta and are tracked separately in §4. I do not equate the whole ND amplitude to its leading spin kernel. For the W-singlet projection, at this connected contraction level spin charge conservation forces the two RR vector OPE charges to be opposite in the same plane. Off-diagonal momentum terms in the W triplet need separate treatment outside this scalar projection.

## 2. Exact spin/φ kernel by charge sum

Set z=u²,zbar=v²,w=x²,wbar=y², with UHP-continuous roots (e.g. u=e^(iθ/2), v=e^(-iθ/2)); define C=(x²-u²)(y²-u²)(x²-v²)(y²-v²) and D=uvxy(u+v)(x+y)C. Use the D348 conventions: chiral ten-dimensional spin weights A=(±1/2)^5 with even minus parity; J(B)=+1 for opposite ND signs and -1 for equal ND signs, relative to the pure D(-1) spin lift. For a closed vector charge e_j, the eight allowed pairs satisfy A+B=e_j. The other RR pair C_s+D_s=-e_j similarly has eight choices. Their physical vector tensor is the dual of the spin OPE cocycle. For fixed raised mixed weight a, the neutral sequence is

    a, A, B, C_s, D_s, -a.

In the cocycle c(A,B)=exp(iπ Σ_(i>j) A_i B_j), divide by c(A,B)c(C_s,D_s)c(a,-a). The remaining phase is c(a,0)c(0,-a)c(e_j,-e_j)=1 (only one complex direction in the last product). Independent exact code verifies this modulo 8 with integer doubled weights for every enumerated pair. Each term of the neutral spin plus φ correlator is consequently

    J(B) J(D_s) ∏ z_i^(a·A_i) ∏_(i<j)(z_i-z_j)^(A_i·A_j−1/4).

The last exponent is always integral, 1,0,−1. The first exponents are half-integral and are evaluated on the fixed roots. There are 64 terms, and both opposite complex charge signs produce the same averaged coefficients. The normalized (a,-a averaged) results, stripping p_D·k_D or p_N·k_N and the common factor discussed above, are

    R_D = 4(u−v)(x−y)[u²v²+u²xy+uv(x²+2xy+y²)+v²xy+x²y²]/D,
    R_N = −2(uv+xy)[4(uv+xy)²−(u−v)²(x−y)²]/D.                 (1)

For either a separately R_D is the same; R_N needs the average away from collision, with individual kernels differing by their 1/(xy) versus 1/(uv) factors rather than by an arbitrary phase. Both (1) are invariant under simultaneous exchange (u,v)↔(x,y), as required for the two identical bosonic RR waves and their common PCO placement.

A useful independent sign calibration is to omit both W spin weights and set the reflection to pure DD (J=1). The same enumeration gives the pure RR spin/φ kernel

    R_pure = 32[2z zbar−z w−z wbar−zbar w−zbar wbar+2 w wbar] /
                  [(z−zbar)(w−wbar) C].

For z=i, w=iρ it becomes −16(1+ρ²)/[ρ(1−ρ²)²]. Its radial functional dependence precisely matches the ordinary pure AA integral in Agmon (2.56), where the exponential factor is ((1−ρ)/(1+ρ))^(p·k) in their momentum units. The absolute normalization still uses their RR conventions and pure bc measure; this is a check of the nontrivial shape and relative phase of (1), not a free division by the RR momentum.

## 3. Closed massless collision, trace cross-check and symmetric finite parts

Multiply (1) by the two approaching holomorphic/antiholomorphic pairs (z−w)(zbar−wbar). At x=u,y=v the exact residues are

    L_D = −8/[uv(u+v)²],
    L_N = −4(u²−6uv+v²)/[uv(u−v)²(u+v)²],
    L_pure = 32/[(u−v)²(u+v)²].                                 (2)

At |z|=1 these become

    L_D(θ) = −2 sec²(θ/2),
    L_N(θ) = −csc²(θ/2)−2 sec²(θ/2),
    L_pure(θ) = −8/sin²θ.                                      (3)

This is a real enhanced candidate *before* the common open-end subtraction, not a uniform p·k suppression: in the normal slice the exponential is |(z−w)/(z−wbar)|^(α′ p·k), so integrating the individual interior closed collision against its area form yields the standard simple pole 2π/(α′ p·k), times the local sewing normalization and the residue. The explicit RR field-strength p·k can be canceled by this pole in the ordered soft limit. For the tangent slice the same local exponent follows from the ordinary short-distance singularity of the twisted propagator; its regular image factors differ, and must accompany the residue. One cannot drop (3) just because both external field strengths vanish at exact zero momentum.

Independent NSNS factorization check: the RR-RR same-chirality spin fusion onto a vector on each half is polarized by the trace tensor proportional to p_M k_N+p_N k_M−η_MN p·k (this form also follows directly from a two-vector Clifford trace). For opposite null complex charges confined to one plane its diagonal entries vanish in that plane and are equal in the remaining eight real directions. The W-raised ψψ spin average contributes −cosθ in ND relative to the DD +1 reflection; in the pure DD reference all eight enter with +1. Thus a normal momentum plane leaves four DD plus four ND, ratio (4−4 cosθ)/8, while a tangent plane leaves six DD plus two ND, ratio (6−2 cosθ)/8. Multiplying L_pure by those distinct ratios reproduces both (2) exactly. This checks signs and multiplicities without reusing the four-spin sum. It establishes the *massless factorization polarization*, not an off-shell metric field-coordinate identification.

For each compact angular interval the closed analytic continuation at fixed θ gives a local residue from (3). Next apply the symmetric angular finite part, with equal cutoff δ at both arcs and the actual simple power coefficients removed. Primitives are

    F_D = −4 tan(θ/2),
    F_N = 2 cot(θ/2)−4 tan(θ/2).

Hence ∫δ^(π−δ) L_D = −8/δ+O(δ), ∫δ^(π−δ) L_N = −12/δ+O(δ). Both finite parts are **exactly zero**, and stay so for an independently scaled odd local germ at each end (subtract the correctly converted leading pole). A nonsymmetric germ δ=aε+bε²+... creates an endpoint constant; the associated sewing contact must then be included, not silently retained or discarded. This is the iterated compact closed-collision then symmetric angular FP, not an exchange of limits at intersecting collars.

## 4. Finite fused exponential and raised-twist correction

At the closed collision, P=p+k. In the same affine-germ free-field representation define a_N=α′ P_N²/2 and a_D=α′ P_D²/2. After extracting the local singular |z−w|^(α′p·k) the remaining fused bulk exponential in a DD direction contributes (2sinθ)^(-a_D). This follows from the standard reflected momentum -P_D. In each ND direction the twisted Green function is −α′/2 log[(√z−√v)/(√z+√v)], and the regular self-contraction is +(α′/2) log(4z). With reflected momentum +P_N the product of the two self factors gives 4^(-a_N), and the cross factor tan(θ/2)^a_N, with a common continuation phase. The total fused exponential in this fixed chart is therefore

    E_P = 4^(-A) sin(θ/2)^b cos(θ/2)^c,
    A=a_N+a_D, b=a_N−a_D, c=−a_N−a_D.

This is an OPE residual in this chart; off-shell intermediate local-coordinate factors, matching the propagator and the source maps, are additional. In the analytic endpoint finite-part prescription its connected-twist angular moments are

    I_D(P) = −2*4^(-A) B((1+b)/2,(c−1)/2),
    I_N(P) = −4^(-A) [B((b−1)/2,(1+c)/2)+2 B((1+b)/2,(c−1)/2)].

Both beta denominators are Γ((b+c)/2)=Γ(−a_D), with numerator gamma factors analytic near P=0. Thus I_D=-4π a_D+O(|a|²), I_N=-6π a_D+O(|a|²), with the common branch/normalization as above. For purely ND P the analytic connected moments are exactly zero near P=0. This analytic value agrees at a=0 with the explicit symmetric FP; for arbitrary finite P it is a specified analytic regularization, not by itself a proof of a common hard-string subtraction. In particular there need not be a single domain of independent P invariants where both endpoints converge simultaneously; one may introduce independent endpoint regulators first and then continue them to zero. The gamma denominators are not fictitious physical propagators.

The extra excited twist contractions are also controlled *at the fused residue*. Differentiating the same twisted Green function with an insertion at t gives the bosonic ratios at the open endpoints

    τ_m(0)/Δ(0) : −α′ P_m/2 (1/u+1/v),
    τ_n(∞)/Δ(∞) : +α′ P_n/2 (u+v).

The connected ττ contraction is α′ δ_mn/4. Combining all three gives the exact replacement matrix at fusion

    δ_mn → δ_mn − α′ P_m P_n (u+v)²/(uv) .

The additional term vanishes in a purely normal slice. In the pure tangent opposite-charge slice, the surviving real-axis spin trace for excitation in that plane is one quarter of the connected four-real-axis trace at the closed collision, since both a signs give identical residue there and the spin vector norms are equal. Rotating P within the complex plane (or using the paired P_± components) therefore multiplies (3)'s tangent residue by

    1 − α′ P_N² (u+v)²/(4uv) = 1−2 a_N cos²(θ/2).

Its difference from the connected term has analytic angular integral 2 a_N 4^(-a_N) B((1+a_N)/2,(1−a_N)/2)=2π a_N+O(a_N²), where the connected pure tangent beta moments vanish and the remaining cosine simplification gives csc²(θ/2)+1. It introduces no constant at P=0. The finite-P statement is restricted to these opposite-charge slices and the displayed regular fused component. Generic tangent/normal projections, momentum-dependent spin triplet terms, displacements and other PCO arrangements have not been treated to all finite orders.

In either fixed slice p=t p₀ then k=s k₀, the leading compact collision amplitude has prefactor p·k canceled by 1/(p·k), yet the displayed fused angular residue is O(P² in string units) and tends to zero under the second soft limit. Non-collinear P component squares that stay finite during the first but then vanish during the second are harmless in this analytic chart. This is an explicit improvement over a bare compact p·k argument. It establishes no equality to an absolute metric/dilaton coefficient after all common physical vertices, vertical terms and overlapping endpoint subtractions are included.

## 5. Other endpoints and actual RR potential caveat

For a single closed field reaching the D3 arc, u→v with other puncture fixed, R_D vanishes, while R_N is finite (possible separate exponential and higher momentum powers remain). No individual open simple pole in R_N arises from that spin kernel on this arc, in agreement with the absence of the flat D3 one-RR/one-NS massless vector trace at ordinary picture (D348). Reaching the D(-1) arc means u→−v; there are actual nonzero simple poles, with stripped residues

    (z−zbar)R_D → −16(x−y)/[xy(x²−v²)(y²−v²)(x+y)],
    (z−zbar)R_N → −16(xy−v²)/[vxy(x²−v²)(y²−v²)(x+y)].

These are not independent finite inverse-L0 exchanges. The flat DD RR source has the retained translation coupling, obtained by differentiating its charged pure disk e^(ip·x); the RR on the mixed side at small momentum and fixed displacement has precisely the translated logarithmic source in D348 RR-DISPLACED. The complete retained projector, orientation and other possible auxiliary partners must still be multiplied before claiming the absolute finite residue. The explicit poles mean there is no uniform absolute dominated-convergence claim at all boundaries of this disk.

At ρ→0 with angular variables bounded away from their arcs, R_D=O(ρ^(-1)), R_N=O(ρ^(-3/2)); the second closed area form gives ρ dρ, so both leading stripped kernels are integrable. The reverse end follows by the symmetric exchange of the two closed waves and re-fixing the radius. This excludes a mixed-ground pole in the displayed leading connected contraction at fixed angles. At finite tangential momentum the additional τ/exponential terms have further kinematic factors, and an actual W-ground pole requires its own residue: a one-RR/two-W amplitude at nonzero tangential momentum is not generally zero (D348); never divide by a zero retained eigenvalue to assign a finite additive contact. Simultaneous angular/radial degenerations, in particular the intersection of the closed-collision collar with a DD endpoint, are not bounded by the compact estimates above.

The ordinary physical RR scalar in Agmon (2.25–28) is a field-strength state. For a regular c exp(-3φ/2) spin half at finite momentum SWY X0 produces its field-strength companion proportional to slash p; at zero momentum §2 of D386 CLOSED-RR-SEAM proved this for the asymmetric boundary tower after b0+ removes the c0+ component. A retained c0+β potential, however, has one-sided nonzero picture map without momentum and full G zero at k=0. Dividing an ordinary amplitude such as (1) by p or by p·k cannot construct this exceptional state. In fact MSV (1.13) has **all ordinary stable interacting vertices** as {(Ψ^c)^N;(Ψ^o)^M}; its separate special RR potential disk functional {tilde Ψ^c}_D is linear and has no two-W/mixed insertions. The kinetic inverse has distinct ordinary ΨΨ and mixed Ψ-tilde blocks, and the hole-creation source includes the projected Ghat, not the full ordinary two-sided G (D386). Thus shifting only a decoupled constant tilde RR component with Ψ unchanged cannot generate a new direct mixed W² two-potential vertex in that action. That is an action-level restriction on one possible background representative. It is NOT a proof that the physical finite-q axion soft limit transfers to that constant representative with all retained/exceptional contributions. In particular it leaves the absolute source map across the exact zero-momentum projection and the mixed potential companions of D386 uncomputed.

## Decision

Two actual ordinary RR field strengths on the mixed W disk have the explicit nonzero compact kernels (1). The massless closed pole can cancel their explicit soft numerator, and its residue is independently reproduced by the traceless two-vector polarization projection. The symmetric angular FP and the displayed regular fused exponential/twist correction eliminate a constant from that specific iterated closed-collision channel. There remain genuine DD endpoint poles and intersecting collars, the two-PCO vertical sector (not absent by elementary φ count), potential/retained source map, nonuniform displacement and common exceptional transport. No absolute full physical E or half-order coefficient has been calculated.

Reproduce: python -B check_rr_disk.py (symbolic integer-weight charge sum, cocycle residue, both momentum planes, pure radial reference, angular primitives and fixed-angle endpoint bounds).

## 6. Additional exact pure tangent compact completion and simultaneous radial corner test

The opposite complex null tangent slice permits more than the fused correction in §4. Choose the first RR momentum coupled to ψ^+ in the first complex ND plane and the second to ψ^−; call a=α′p·k. At W0 with dotted r=(+,-)/2, the ψ^- raise in this plane gives raised spin weight a_spin=(--)/2. The accompanying bosonic τ^+ contracts only the second momentum at (x²,y²), because the ND complex Green function pairs opposite complex coordinate charges. At infinity the conjugate ψ^+ raise gives τ^- contracting the first momentum at (u²,v²). Their product, relative to the connected ττ contraction of this one complex plane, is exactly

    −α′ p·k (u+v)(x+y)/(xy).

The other ND complex plane has no external momentum and no such contribution. At this fixed dotted state the connected sum is the average of the a_spin++ and a_spin-- kernels after restoring the common two equal plane weights. In fact from the individual exact sums in §2,

    R_{--}/R_N = 2xy/(uv+xy),     R_{++}/R_N = 2uv/(uv+xy).

Consequently the whole extra term relative to the connected R_N on this slice is −a (u+v)(x+y)/(uv+xy), with the factor 1/2 from selecting one of the two complex planes included. At the opposite dotted state the selected raise is ++, the bosonic product has denominator uv instead of xy, and the same result follows. Off-diagonal plane terms are zero because the external momenta have only one plane, and the two RR OPE charges sum to zero so the open spin weights must be opposite. In the real variables |z|=1, w=ρ exp(iψ), t=log ρ the exact compact completion multiplier simplifies to

    R_N^complete/R_N = 1 − 2 a cos(θ/2) cos(ψ/2) sech(t/2).        (4)

At x=u,y=v this reduces to §4's 1−2a cos²(θ/2) and independently verifies its factor. For the pure normal opposite-charge slice the extra product is identically zero. The other terms in the amplitude are the appropriate free momentum exponential and common vertex normalization; (4) does not construct another picture section or incorporate h>0.

To test a simultaneous closed collision and open-arc approach, write ρ=e^t and retain the area measure ρ dρ dψ. Set D_±=cosh t−cos(θ±ψ). Then direct simplification of (1) gives the following exact coefficient of dt dθ dψ in the chosen gauge, before the momentum exponential and common normalization:

    K_D = −2 tan(θ/2)tan(ψ/2)
            [cosh t+1+cosθ+cosψ]/(D_- D_+),

    K_N = −2 cosh(t/2)
            [cosh t+1−2sin²(θ/2)sin²(ψ/2)] /
              [cos(θ/2)cos(ψ/2) D_- D_+].

At the DD end set θ=π−δ, ψ=π−η. In a blow-up ray (t,δ,η)=λ(T,D,H), with compact angular ratios staying away from every proper subface (D=0, H=0, T=D−H=0, etc.), both kernels have leading homogeneous degree −4 and Taylor corrections in **even** powers of λ only: each cosh/cos factor is even, and the singular pair of cotangents or inverse sines has even total parity. The normal momentum exponential for p²=k²=0 on this slice is the reflected cross ratio

    (D_-/D_+)^(a/2),

of degree zero with only even corrections, since D_± both start at degree two. The tangent momentum exponential is instead the product of four twisted factors

    [(u−x)/(u+x) · (u−y)/(u+y) · (v−x)/(v+x) · (v−y)/(v+y)]^(a/2),

with branches fixed in the chart and common constant phases. It also has degree zero at the DD end (two numerator zeroes and two denominator zeroes), with only even-power corrections; using differences of logs of roots rewrites the ratios as tanh of a linear complex half-angle, or its inverse at opposite root signs. Formula (4) is even in this same common λ, and at DD its correction is O(a λ²). Thus the three-dimensional radial area multiplies λ^-4 by λ²dλ, a power divergence, with no λ^-1 dλ logarithmic term at a=0. No new isolated radial 1/a pole originates from this simultaneous region with all proper angular ratios held in a compact subset.

At the ND end θ=δ,ψ=η the normal kernel has degree −2 (both tangents vanish linearly); the tangent kernel has degree −4 and its four twisted numerators instead vanish simultaneously, while all their denominators stay nonzero. Its exponential has degree 2a and even corrections. The successive radial powers are λ^(-2+2a), λ^(2a), etc., with the first radial pole at a=1/2 rather than at a=0. Formula (4) is again even and its correction is O(a) here. These expansions exclude a distinct *radial* soft gamma pole at either simultaneous corner of this complete horizontal opposite-charge component. They do NOT bound the angular coefficient uniformly down to its proper subfaces. A correlated cutoff or angular blow-up may meet a retained translation, W-ground, or closed factorization pole. The actual sum of their vertical/exceptional contacts must still be supplied; no global finite part is inferred from this parity argument.

## 7. Actual two-PCO vertical primitive is not zero by picture counting

There is a useful concrete obstruction to using the one-PCO φ-selection shortcut (D348) here. Attach one PCO to W∞, keep W0 in picture −1, and replace the other moving PCO by its vertical difference ξ(b)−ξ(a). The SWY B.3 ghost branch −η exp φ ΔS/4 at W∞ balances the charge exactly: RR four halves give −2, W0 gives −1 and W∞ gives +1. No matter twist excitations are left in this sector. The unraised ND spin r=(+,-)/2 and its conjugate at infinity replace the two raised a_spin in the charge enumeration. The e^(−φ) at W0 gives the additional (uvxy)^−1 factor to the four-spin correlator. For a normal RR plane the r spin kernel equals R_D before that extra factor. For the chosen tangent plane it equals one of the individual R_{++},R_{--}; averaging the dotted states reproduces R_N. This equality is directly checked by replacing a_spin in the exact charge enumeration, not inferred from horizontality. At interior closed collision |z|=1 their extra (uv)^−2 is exactly 1, so the **same** local residues (3) occur in the vertical row.

For instance take the base two-form row on which the b contours descend the two w halves. With c order (0,z,zbar,w,wbar), b_w b_wbar removes the final two c factors and leaves (up to the fixed contour-order sign) c(0)c(z)c(zbar), whose correlator is z zbar(z−zbar). There is no c at W∞ in this ghost branch. Using finite R for W∞, the φ, spin and twist factors grow R²: φ gives R³, opposite ND spin and twist each give R^-1/2. The η(R)ξ endpoint difference is (b−a)/R²+O(R^-3), up to the common Grassmann order sign; their product has a finite nonzero primitive proportional to b−a. The compact two-form on the fixed-θ transition face therefore has a nonzero p·k residue with a surviving closed collision pole. This demonstrates an **actual** vertical contribution in this sector, not merely a possible charge inventory. Its sign relative to another base/PCO orientation must include the matching ordered antighosts and reflection. I do not claim its arbitrary endpoint shift is physical: a co-moving attachment or complementary cell must compensate within the common chain. The two-PCO vertical result prevents promotion of the ordinary horizontal zero-FP to a whole physical source proof.

Reproduction also checks (4)'s two selected raised-plane ratios, the exact real-variable radial kernels and their endpoint scaling, and the vertical spin/φ charge shifts.

## 8. Same-ray comparison with the shared physical 5-DD + 3-ND NSNS screen

This extension removes the objection that the two pure momentum slices alone are different experiments from NSNS-DISK. Choose orthogonal unit real directions n in ND and d in DD, and finite complex null rays

    p = A(n+i d),      k = B(n−i d).

Then p_N²=A², p_D²=−A², k_N²=B², k_D²=−B², p_N·k_N=p_D·k_D=AB and p·k=2AB. The mutual screen perpendicular to p,k and their reflections is exactly five DD and three ND, as in NSNS-DISK §1. These are ordinary physical null rays; A→0 first at B fixed, then B→0, with fixed screen. In the W-singlet trace the RR bilinear now gives the connected coefficient

    AB [R_N+R_D] = (p·k)(R_N+R_D)/2.                          (5)

This follows from charge neutrality: each vector OPE charge is in one complex plane, and a pair carrying one normal and one tangent charge cannot neutralize the W spin, which is supported in ND only. For both vector OPE charges in the same plane their scalar contraction and averaged kernel is the one already enumerated. The extra τ product still cannot supply cross-sector RR polarization: τ acts on ND bosons and the unraised spin above is independent of the normal vector charges. More generally, the connected W-singlet bilinear is p_N·k_N R_N+p_D·k_D R_D (at its displayed two-momentum order); an unprojected W triplet and momenta in several tangent planes can have additional terms not captured by this scalar statement.

On these particular mixed rays, because both tangent momenta are collinear with the **same real axis** n, the complete extra excited twist contraction selects that one real axis. Both bulk momenta can now contribute to either endpoint. From the exact first derivative contractions (§4 with the individual positions kept separate) the ττ matrix replacement relative to its connected α′/4 covariance is rank one,

    δ_mn → δ_mn − α′ n_m n_n
       [A(1/u+1/v)+B(1/x+1/y)] [A(u+v)+B(x+y)].

The real-axis spin norm of this selected axis is 1/2 versus the total four-axis norm 2. For R_D either a_spin has equal contribution, and for R_N the dotted average of the selected plane gives the same a_spin average as the full connected sum. Hence **both** kernels in (5) have the common exact compact multiplier

    F=1 − (α′/4) [A(1/u+1/v)+B(1/x+1/y)] [A(u+v)+B(x+y)]
     =1−α′[A² cos²(θ/2)+B² cos²(ψ/2)
                 +2AB cos(θ/2)cos(ψ/2) cosh(t/2)].             (6)

No other matter PCO branch survives in the compact horizontal chart at h=0, by §1. This formula is for the W scalar trace on the same real-axis rays, not for a general four-photon projection or arbitrary non-collinear tangent momenta. In particular the distinct factor (4) presupposes *pure tangent complex opposite null directions*, whereas (6) has *real collinear tangent components* and nonzero normal components to enforce nullness. Do not substitute one contraction into the other.

The exact free exponential on these mixed rays (with the common DD-continuous phase) is the product of

* self factors sin(θ/2)^(α′ A²) and sin(ψ/2)^(α′ B²) from each null wave, since its normal and tangent self-invariants are opposite;
* the reflected DD cross ratio (D_-/D_+)^(α′AB/2);
* the four-factor twisted ND ratio in §6 with exponent α′AB/2.

Thus the interior closed collision has the expected singular |z−w|^(2α′AB)=|z−w|^(α′p·k). After extraction, the fused momentum P=p+k has a_N=α′(A+B)²/2, a_D=−α′(A−B)²/2. Its E_P is the general fused exponential of §4, and F reduces to 1−2 a_N cos²(θ/2) on both components. Moment normalization by p·k in (5) gives the exact leading collision residue

    (L_N+L_D)/2 = −1/2 csc²(θ/2)−2sec²(θ/2)
                = −(5−3cosθ)/sin²θ.                           (7)

Independent physical screen check: the two-vector RR collision polarization p_M k_N+p_N k_M−η_MN p·k equals −(p·k)Π_MN for these rays; it is zero in the mixed n,d plane and has exactly the shared 5 DD + 3 ND directions of the NSNS physical polarization. Multiplying L_pure by its spin-reflection ratio (5−3cosθ)/8 gives (7) directly. The primitive is 5 cotθ−3 cscθ (negative of the one-mark matter kernel in NSNS-DISK), with zero symmetric endpoint finite part. The relative minus sign here is in the *spin/φ residue divided by its RR pure spin normalization*, not a fixed absolute phase between the full RR×RR and NSNS×NSNS amplitudes: the latter requires the two physical closed-state normalizations, three-closed sphere residue, closed/open antighost orientations and all common matching. It also does not equal the NSNS cross Wick four-point kernel pointwise.

At finite small P the connected beta moments are those of §4. The factor cos²(θ/2) in (6) raises the c exponent in those beta integrals by two, so their numerators and denominators after this shift are analytic near P=0 (Γ(1−a_D) rather than Γ(−a_D)); the correction has explicit a_N and vanishes as P→0. For example (7) multiplied by cos² has angular form −(1/2)cot²−2; its analytically continued integral at P=0 is −3π/2 because symmetric FP ∫csc²=0 and cot²=csc²−1. Thus the additional F factor contributes +3π a_N+O(|a|²), while the connected part (I_N+I_D)/2 contributes −5π a_D+O(|a|²). Neither supplies a constant in this fixed, iterated analytic/symmetric cutoff prescription, and the two limits A→0 then B→0 are explicit. The derivative identity also checks the one-mark physical 5DD+3ND horizontal screen structure. It does not determine metric/dilaton auxiliary exchange at the closed pole under a different finite subtraction.

The simultaneous corner test survives on these common rays: near DD the Koba cross factors and the sine self factors have degree zero with even corrections, and both parts of (5) have λ^-4 leading radial kernel as in §6. Near ND the product of the sine self factors gives λ^(α′(A²+B²)); the four twisted ND numerators give λ^(2α′AB), while the DD ratio has degree zero. Their combined degree is α′(A+B)²=2a_N, shifting the radial powers by that exponent. Formula (6) has even parity under common λ; no distinct radial logarithm at near-zero a_N appears on compact proper angular ratios. The holomorphic correlated collar q=(w−z)/(w−zbar) of D388 DISK-UNIFORM is consistent with this parity: reflection of signed boundary angle δ maps w(−δ,q)=conj w(δ,bar q); log-radius t is unchanged and both signed angles reflect. The conjugation-symmetric annulus in q therefore pairs the odd angular corrections **provided the branch and actual section are transported consistently**. The same observation does not bound the angular factors down to their nested proper subfaces, where the ordinary closed pole, retained DD or W channels and the explicit §7 vertical primitive remain. The original horizontal two-RR versus NSNS mixed *same-ray* comparison is now made on the common screen and momentum family at the ordinary spin/factorization level; full physical U,V common subtraction and potential completion still unproved.

### Compact correlated holomorphic collision collar

One can strengthen the local radial test at the proper closed subface q=0 without using an independent rectangular global cutoff. Use the D388 DISK-UNIFORM holomorphic collar variable q=(w−z)/(w−zbar), so

    w=(z−q zbar)/(1−q),
    d²w=|z−zbar|² |1−q|^-4 d²q,
    |z−w|²=|q|² |z−zbar|² |1−q|^-2 .

Fix |q|≤q₀<1 and a signed angle δ about a boundary end, carrying the same branch and germ by reflection. Near an endpoint the relevant square roots are analytic in δ,q,qbar on this compact chart (choose the UHP lift first). The exact identity for Im(w) is Im(z)(1−|q|²)/|1−q|². Thus the image and open boundary denominators, after their common angle powers are factored, are bounded away from zero on |q|≤q₀. The two closed approaching differences give precisely |q|² times a smooth nonzero factor and the angular Jacobian supplies δ². In the DD case, and the leading tangent ND case, the rational combined measure from (1) therefore has the form δ^-2 |q|^-2 times a real-analytic function with bounded Taylor coefficients at q=0,δ=0. In the normal ND case the angle factor is instead degree zero, and its coefficient is harmless in this argument. The horizontal momentum correction (6) is analytic there. The exponential factors extract |q|^(α′p·k); at ND the common mixed-ray extra factor is δ^(2a_N) as in §8. Remaining exponentials are analytic near this chart (after positive local moduli are factored) with bounded derivative coefficients for compact small momentum invariants.

A circular q angular integration removes odd q monomials in the smooth residual. The δ reflection q→qbar preserves the circular compact collar so signed odd δ contributions pair away, with the consistently transported spin/ghost branch. In this compact *local* intersection the joint Taylor subtraction of the q=0 coefficient and the leading δ^-2 coefficient thus commutes: writing the residual as H(δ,q), subtract H(δ,0), H(0,q) and add H(0,0); after the even angular projection there is at least a factor δ²|q|² in the double-subtracted part. The remaining radial integrals near q=0 and δ=0 have uniform positive powers for sufficiently small complex a_N and p·k. The actual q pole coefficient is exactly (2) or (7), with its reflected Koba factors, not an additional corner-dependent constant from a new inverse soft radial pole. This is a local subtraction identity for the specified symmetric ordinary branch, not a proof that the physical subtraction realizes it. It excludes neither q→1, approaching the proper open angular ratios, other PCO-face pieces nor the transported retained/auxiliary terms. The explicitly nonzero §7 vertical primitive must still have its actual common-chain companion.

Independent native-agent checks reproduced both collision residues and their symmetric finite parts; another verified the common mixed-ray reality, the twisted first derivative products and the fused beta denominators. No absolute NSNS/RR relative phase of the full two-scalar amplitude or corresponding exceptional contact has been derived here. That remains a separate physical identification.
