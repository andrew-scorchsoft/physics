# D385 — one closed scalar, two mixed NS boundary changes: a separated disk test

**Result:** exact finite horizontal physical-screen form factor in a fixed external-coordinate chart, explicit vanishing of the equal-weight off-shell BRST defect for a particular matched PCO transfer, a direct ghost-dilaton primitive test, and an actual linear-h source slope that matches the classical fixed-M kinetic variation. This remains a one-modulus disk subcalculation, not an unconditional physical \(E=0\) result. No specialist validation.

Read [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) §§2.1,2.2 and A.22–31,B.1–3; [Agmon et al. 2205.00609v1](https://arxiv.org/html/2205.00609v1) §2.3 (2.36–42),(2.47), §6 for vertical forms; [Mamade 2612.39804v1](https://arxiv.org/html/2612.39804v1) (4.1–5); [MSV 1907.10632v2](https://arxiv.org/abs/1907.10632v2) for the independent RR potential field and special disk term. Repository bridges: D313/SCALAR (coincident NS screen and pure-DD calibration), D348/RR-DISK and RR-DISPLACED (ordinary RR field strength), D314/SOFT-CONTACT (common reflection collar), D346/SOFT-CONTACT (actual A,B BRST pair), D383/RR-ORDERED and DILATON-PCO-SCOUT (physical potential and ghost representative distinctions). This is not a novelty/priority survey.

## 1. Actual separated physical dilaton screen

Take conjugate mixed NS ground states at \(0,\infty\), D3 on positive real axis, D(-1) on negative. Closed doubled positions \(z=e^{i\theta},v=e^{-i\theta}\), \(0<\theta<\pi\). Both open states have weight shift \(h=\chi^2>0\) and are off shell in SWY's zero-energy chart. In the six uniformly DD directions the stretched ground is represented by the free chiral exponentials with charges \(l,-l\) at \(0,\infty\), where

    l = D_phys/(πα′),  h = α′ l²/4,   D_phys = 2π√α′ χ.

This is the same free-field convention as D348/RR-DISPLACED. Give the two open external coordinates fixed stub scales in the global chart, multiplier \(Z_h\) with \(Z_0=1\), independent of θ. The chiral DD propagator is \(-\alpha'\log(z-v)/2\). Work on a generic complex Euclidean null slice \(q=p+k,\ p^2+k^2=0,\ k\cdot\chi=0\), \(Q=\alpha' k^2\). The physical screen chosen in D313 contains five DD and three ND directions, perpendicular to q and its reflection. For this slice it contains χ. The common phase \(e^{i k\cdot D_{\rm phys}\theta/\pi}=1\), and the other exponential factor is \(E_Q(\theta)=\sin(\theta/2)^{-Q}\).

Put both ordinary closed scalar PCOs on their own closed halves (picture (0,0)). The free DD exponential gives an additional contraction of the two bosonic currents. Since

    i∂X^a(z) e^(i l·X(0)) ∼ α′ l^a/(2z) e^(i l·X(0)),

the product with right DD reflection −1, summed over the normal screen, is

    −α′² l²/(4 z v) = −α′ h.

No extra factor of five: the normal screen sums the projection of l² once, and l belongs to the screen. Neither single-current cross term contributes; \(k\cdot\chi=0\), the screen is transverse to both q and its reflection, and the normally untwisted ψ fields have no spin twist from the stretched exponential. The spin-current and connected derivative-pair contractions are exactly the coincident D313 ones. In D313 units (overall α′/8 stripped), the full angular integrand of this ordinary physical representative is therefore

    I(Q,h) = Z_h FP ∫₀^π E_Q(θ) {
             (5−3cosθ)[1+Q(1+cosθ)/2]/sin²θ − 8h } dθ
           = 4π Z_h (Q−2h) H(Q),
    H(Q)=Γ((1−Q)/2)/(√π Γ(1−Q/2)).

The equality uses D313's analytic continuation at D3 from Re Q<−1, the common DD power subtraction, and the convergent extra term \(\int E_Q=\pi H(Q)\). The subtraction coefficient at DD remains 8 (times \(Z_h\)), independent of Q and h in the braces. The extra h term is regular there. At Q=0 the first summand has elementary primitive \(-5\cot\theta+3\csc\theta\); its finite constant at both endpoints is zero. The added term is exactly \(-8\pi hZ_h\). Numerical quadrature in the convergent D3 domain independently checks (and includes) the finite DD subtraction.

By the same labelled two-position NSNS reference as D313, the common normalization multiplying the stripped angular I is \(g_B/(32\pi^2)\) per unscaled \(r_0=\bar w w\), relative to the pure translated NS dilaton one-point. Thus in this horizontal chart

    A_NS,mixed / A_NS,pure = Z_h g_B r₀ (Q−2h)H(Q)/(8π).
    A_NS,mixed / A_NS,pure |_{Q=0} = − Z_h g_B h r₀/(4π).       (1)

This is a definite nonzero separated **screen** response, not a primitive constant \(g_Br_0\) at coincidence.

For comparison vary the classical mixed action term \(S_{\rm mix}=h r_0\) at fixed physical relative separation, canonical w and fixed \(M^2=\sqrt{y}/\alpha'\), \(D_y=y\partial_y\). Then \(D_y h=-h/2\), hence \(D_y\exp(-S_{\rm mix})/\exp(-S_{\rm mix})=h r_0/2\). Dividing by the pure \(D_y Q_1/Q_1=-2\pi y\) gives \(-g_B h r_0/(4\pi)\) **exactly**. Equation (1) agrees through linear h (\(Z_h=1+O(h)\)); the chart multiplier at nonzero h is not part of the free kinetic action and requires transport if comparing higher orders. In particular \(\langle h r_0\rangle_n=3\) under the leading SWY measure, so this slope is ordinary order g_B, rather than relative half order. The leading average of this piece in the pure-disk-relative units is \(-3g_B/(4\pi)\), with the next \(Z_h\) term O(g_B^(3/2)) in the regular class. This does not imply the ordinary-order whole amplitude slope equals this term.

The restricted direction \(k\cdot\chi=0\) matters for off-shell open states. At generic normal direction the screen projection no longer includes all χ, and physical-gauge-equivalent scalar polarizations need not give identical off-shell sources without transporting the field frame. We make no general finite-q claim for the NS disk in such a frame; the chosen direction is sufficient for the named scalar-singlet zero-momentum chart, not the full arbitrary-angle soft theorem.

## 2. Equal-weight off-shell BRST defect under a particular PCO transfer

The D314 section comparison was on shell. For this specific disk at h>0 one can check the actual extra term rather than assume all PCO moves respect off-shell amplitudes. Use the ordinary physical NSNS state (both closed halves initially -1) and two mixed W states in -1 picture. With ordering \(c(0)c(z)c(v)c(R)\), \(R\to\infty\), let the angular antighost contract the closed-position variations \(z'=iz,v'=-iv\); keep W local coordinates fixed. Closed full state is Grassmann even and the two open states odd. In this chart an off-shell ground W has \(Q W=-h c\partial c e^{-\phi}{\cal V}\) (equivalently proportional to h with the common sign fixed from weight 1+h). Its two appearances in the sum have opposite external ordering signs.

Define \(B(y;x_0,\ldots,x_3)=\langle b(y)\prod c(x_i)\rangle={\rm Vand}(x_i)/\prod_i(y-x_i)\) in a fixed ordering, \(B_0=B(y;0,z,v,R)\). Move one PCO from a to b and hold the other at y. The vertical insertion \(\xi(a)-\xi(b)\) together with the original four e^-φ fields requires the remaining PCO's ghost X₂ terms (\(e^{2\phi}\eta b\) and derivatives). The ordinary zero-form vertical ghost primitive from D312/D314 is, up to its common fixed overall constant,

    D(y)=y(y−z)(y−v),  f(y)=1/(y−a)−1/(y−b),
    V(y)=−¼[2D(y)f′(y)+D′(y)f(y)].                            (2)

For the off-shell defect the prism has both the ξ-difference and the angular antighost. There must still be X₂ by φ charge. A possible second dξ term from y moving with angle has the wrong φ charge and vanishes. In the external ghost word insert the extra \(\partial c\) at one W, represented by differentiating an independent c at u. The two angular contractions are

    F_0 = ∂_u [iz B(y;0,u,v,R)+iv B(y;0,u,z,R)] at u=0,
    F_R = ∂_u [−iz B(y;0,v,R,u)−iv B(y;0,z,R,u)] at u=R.

The relative b signs follow from commuting b through two W ghosts in the first expression before reaching the closed puncture, but through only one in the second. The composite \(c\partial c\) transforms like c under the W coordinate germ (the anomalous cc term vanishes), so the same infinity normalizations apply in both ratios. Direct Wick expansion gives

    F_0/B_0 → −i(vy−2vz+yz)/[y(z−v)],
    F_R/B_0 → −i(−v+2y−z)/(z−v),
    (F_0−F_R)/B_0 → 2i(y−z)(y−v)/[y(z−v)].

Multiplying by the original bosonized φ factor leaves

    D_def(y)=2i(y−z)²(y−v)²/(z−v),
    V_def(y)=−¼[2D_def(y)f′(y)+D_def′(y)f(y)] .                (3)

The common factor −h and bare matter trace are omitted. This is not identically zero for arbitrary PCO placements! But if the remaining PCO lies on the opposite closed half y=v when moving a=z to b=0, then both D_def and D_def′ vanish and f is analytic at y for every interior angle. Interchanging z,v gives the same exact zero for y=z, a=v→0. The same property holds for a local X₀ contour about the remaining closed puncture: the analytic function (3) has zero constant coefficient in any regular local germ, before taking the closed collision limit. This verifies the particular transfer of D314 even for equal nonzero off-shell h. An independently chosen generic PCO position or a chart variation of W is **not** covered. The separate Q_W defects must not be discarded; their relative sign is essential for the double zero. An independent reviewer (D385 channel test) rederived both Wick contractions, relative signs and the ratio above; the physical chain qualification remains.

In this example one can independently check the extra DD h contribution after raising the W at 0 instead of the left closed half. The normal part of the W picture-raised matter operator contains \(\alpha' l\cdot\psi/2\) from the same supercurrent OPE; contract it with the unraised normal ψ at z and contract the remaining reflected bosonic current at v into the stretched exponential. The product in the same pre-PCO convention is \(-\alpha'^2 l^2/(4zv)\) again. The common PCO normalizations/φ factors are inherited from D314 and the pure reference. Thus the direct h term itself is unchanged in the chosen transfer; the ordinary PCO contour effects occur in the pre-existing connected/ghost parts.

### Endpoint and exceptional counterpart in the reflection-symmetric chart

For the two specified moves the ordinary primitive (2) is −z/4 and −v/4 respectively. The average is −(z+v)/8. At \(k\cdot\chi=0\) the bare two-ψ matter factor is precisely its h=0 expression times \(Z_h\): up to a fixed sign it is

    Z_h E_Q(θ) (5−3cosθ)/(z−v).

At DD the resulting averaged period is an even function of δ=π−θ divided by an odd one; it can have a simple inverse δ but no finite constant. It also has zero endpoint limit at D3 in the analytic continuation domain Re Q<−1. The exact off-shell defect (3) is zero **at any finite endpoint cutoff** with the specified local X₀ on a closed half. This does not allow approaching both colliding PCOs at other fixed coordinate ratios: the formula has f denominators that may diverge and the fixed-chart exact-limit prescription is part of the result.

For the DD collar use D314's explicit closed/open node germ (mixed node map \(f(w)=(w-2\alpha)/(w+2\alpha)\), pure-side coordinate \(x'=a u\), \(a>0\)). Sewing \(wu=-q_{\rm strip}\) gives

    δ = 2 arctan(a q_strip/(2α))
      = (a/α)q_strip + O(q_strip³).

The existing 8/δ power subtraction therefore makes no finite shift relative to its matched strip divergence. The classical −8h term is regular at DD and no subtraction of its constant value is needed. The external W coordinates from the mixed cubic can be inherited unchanged when this Möbius collar is glued; mirror the collar at the D3 arc with the conjugate mixed labels and equal stub magnitudes. On the direct angular cell use those same external W scales. This is a specific symmetric fixture, not a proof that arbitrary chosen cubic vertices admit such a global section at other moduli.

For the algebraic off-Siegel DD auxiliary A, D314 finds the pure closed/one-A correlator at the reflection-symmetric positions with remaining pure-side PCO on the two opposite closed halves to have coefficients +i/2 and −i/2 (common pure matter trace stripped). Its average is zero. This is independent of the shared mixed W cubic coupling to A, even when its \(h\)-dependent external factors are kept. D346 gives the actual \(Q A=B=-c\eta/2\), and the complement sign for arbitrary PCO jet at h=0. We have not inferred its generic h>0 contractible-pair identity by dropping \(HQ R\); instead use the two fixed sewn-compatible sections and the explicit defect calculation (3) in this disk. A transport involving other PCO paths or actual different cubic chart data still needs the full h>0 counterpart.

The physical retained DD translation residue is proportional to \(k\cdot\chi\), because the pure scalar translation derivative is proportional to k and the mixed W mass derivative to χ. It vanishes in this slice, not by setting an inverse zero-level propagator to a finite number. The pure D3 transverse-vector residue contracted with the mixed displacement source likewise has the normal vector k on one side and χ on the other (screen scalar is SO(6)-covariant with no other normal vector on the pure side), hence zero. The tangent photon pure scalar one-open coupling is identically zero in the D314 symmetric cell, including virtual tangent momenta: only the symmetric reflected trace and antisymmetric fermion current or cancelling derivative contractions occur. Single R exchange has the wrong parity. Ordinary D3 Siegel gauge at generic tangent momentum is the chosen chart, not a new exceptional-state prescription.

Thus at coincidence and for the **linear-h relative scalar response in this restricted regular fixed-coordinate disk**, the named power/auxiliary/vertical endpoint tests introduce no extra finite correction to (1). In a complete SFT amplitude the actual common cyclic chart, field-coordinate transport, exceptional-sector completion and other topologies must still be identified. We have not computed a chart-independent off-shell vertex for arbitrary h.

## 3. Direct raised ghost dilaton on this unstable base

The base W two-point disk is unstable; with the extra closed puncture it has **one** real modulus, not the two antighost position insertions used in Mamade's general argument. Use Mamade's *already raised* D^(0,0) operator (4.1) and primitive (4.3):

    χ^(0,0)=−½(∂c−bar∂ cbar)+(c∂φ−cbar bar∂φbar),
    D^(0,0)=−Q χ^(0,0).

In the direct raised representative the two W fields already supply total φ charge −2. There is no remaining PCO; of the terms in (4.1), only the φ-neutral chiral \(c\partial^2c\) difference survives the charge rule. Use regular linear translating local charts on the two halves of the closed state, and fixed external W charts as above. The one angular antighost contracts c(z) to \(z'\) but contracts \(\partial^2c(z)\) to the second derivative of its local coordinate vector field, zero in this translating chart. The remaining ghost integral is

    <c(0) ∂²c(z) c(∞)> = ∂z² (const·z) = 0.

The same for v. Thus the direct raised ghost-dilaton top form is identically zero here. This is not an argument that all superghost terms are killed by two position antighosts; they are excluded here by φ charge and the single remaining bc contraction.

At a vertical zero-form endpoint the primitive's \(\partial c\) difference has equal constants on z,v. The extra \(c\partial\phi\) term also gives identical products \(({\rm const}\cdot z)(1/z)\) and \(({\rm const}\cdot v)(1/v)\), because the only external φ exponentials sit at 0,∞. Their difference is exactly zero in this chart, rather than setting the \(\partial\phi\) collision universally to zero. The equal off-shell W weights also give cancelling two external QR ghost contributions beside this *odd* primitive: with finite R the normalized three-c derivatives in the two words \((0,u,R)\) at u=0 and \((0,R,u)\) at u=R are both −1, while the angular antighost on the middle primitive has opposite signs. The \(\partial c\) contraction of a constant translation vector is again zero. This checks the simple chord of BRST descent in the direct representation. It is consistent with the canonical Euler exponent −1+2/2=0 for the W kinetic term at fixed h; the physical screen's nonzero linear-h effect (1) instead corresponds to varying the physical slope/metric at fixed M.

### Covariant trace and physical screen in the direct zero-momentum chart

D385 CLOSED-DILATON §1 independently checks the covariant trace plus ghost dilaton closed boundary state normalization (D(-1) matter trace −10 plus ghost +2 equals the physical trace −8; D3 −2+2=0). In the direct mixed disk at q=0 the covariant **matter** trace has six DD and four ND directions instead of five and three. In the perpendicular slice its classical stretched-current term is unchanged: all of χ already lies in the physical screen. Thus the change of the stripped angular matter integrand is simply

    [(6−4cosθ)−(5−3cosθ)]/sin²θ = d/dθ tan(θ/2).

The D3 endpoint value is zero; the DD endpoint is \(2/\delta+O(\delta)\), with no finite constant in the same symmetric collar. Its relative finite part is zero. The direct already-raised ghost contribution above also has zero horizontal form and zero primitive in the translating chart. Therefore covariant zero-momentum trace and physical screen lead to the same direct finite scalar coefficient here after the additional matching power subtraction, including the separated h slope, with the common pure boundary state normalization. This is a precise test of the apparent longitudinal/ghost difference in this one chart. It is not an equality of their standard-picture fully sewn amplitudes; at finite q an exact representative change may involve inverse momentum or off-shell external-state conversion.

**Crucial sewing limit.** This result uses the already raised ghost state; it does not construct the common SFT gluing of its standard (-1,-1) source. Indeed if one takes D^(0,0) on the pure closed/open component with internal NS state at its usual picture −1, the disk would require a *negative* extra picture insertion. The mixed cubic with two W fields at −1 would meanwhile require a positive one. One must transfer pictures across the node (e.g. use complementary 0/−2 internal representatives with the required enlarged-pairing maps), or keep the source in (-1,-1) and carry its two PCOs through actual decorated collars. The direct calculation alone cannot justify either operation in the exceptional DD/ghost sector. In particular it does not prove the absolute full ghost-dilaton transport when the local charts themselves move. This makes precise why the unstable W two-point base differs from the stable three-open test in D383/DILATON-PCO-SCOUT: here no PCO remains after ghost source raising, but sewing its representation is a separate constraint.

## 4. Ordinary RR potential caution on the same disk

The previously calculated ordinary RR disk D348/RR-DISPLACED uses the field-strength vertex plus one PCO. In our \(k\cdot\chi=0\) slice its normal-displacement term and retained DD translation log vanish exactly, giving \(Z_h g_B r_0 QH(Q)/(8\pi)\) relative to the calibrated pure RR one-point. There is no unresolved PCO positional ghost contribution on this disk: changing its only PCO to ξ leaves φ charge −3, including the off-shell W defect, rather than −2. Pure RR/A has φ=-3 with no remaining PCO; hence no algebraic auxiliary scalar contact in this chart. The pure D3 photon or scalar RR one-open vertex is absent by the rank-2/4/6 Clifford trace. The ordinary RR finite result begins at Q=O(q²) and tends to zero; even division by one momentum in this particular slice would not turn this regular term into a constant.

For a general direction the D348 explicit formula has a retained DD logarithm with residue proportional to \(i (k\cdot D_{\rm phys})e^{i k\cdot D_{\rm phys}}\); subtract as the actual translation state, not as an arbitrary massive inverse. The relative normal-sign-averaged finite remainder is O(h q²), but a momentum-inverse conversion of an **unaveraged absolute** finite O(q) field-strength contact could be O(1). In full physical SFT the ordinary field-strength vertex cannot simply be divided by q to manufacture a mixed RR potential vertex. The MSV special pure disk potential one-point maintains the universal axion charge phase and is accounted separately. This calculation does not supply arbitrary mixed RR potential/ghost tower contacts. See D383 RR-ORDERED for the independent mixed Ramond bilinear and the same distinction.

## Decision

The fixed-M \(h r_0\) variation is now matched by an explicit finite **ordinary physical scalar screen** disk component and by a specific equal-weight off-shell PCO transfer whose defect vanishes exactly. The direct raised ghost coupling agrees with zero Euler slope on the canonical kinetic term, and the explicit symmetric endpoint tests exclude a new coincidence constant in this regular section. This removes an isolated local source candidate at the relevant half order and gives a definite ordinary-order benchmark. It is not the missing full marked wave identity: a generic physical background deformation must still transport the standard ghost/potential source through all collars, match arbitrary directions and hard odd marks, and include the remaining annulus/measure/exceptional terms. The actual physical \(E\) and c_half remain open.

Reproduce with `python check_disk_exceptional.py`: actual Wick recursion finite-R ratios, both closed PCO moves, generic nonzero defect contrast, direct ghost primitive/BRST signs, finite angular quadrature, no finite symmetric collar shift and fixed-M source derivative.
