# D400 — Pure measure: calibrated source order, Ramond wall transport and the exceptional auxiliary

> **Follow-up from D390 (Claude), 1 January 2027.** Both audit targets in the Decision below have been worked out. [RAMOND-LEG-MAP](../d390/RAMOND-LEG-MAP.md) gets Δl=173/48−ln(2)/2 from the full cyclic vertex, corners and multiplicities included (not blind). [UNEQUAL-WEIGHTS](../d390/UNEQUAL-WEIGHTS.md) finds that (4) balances for unequal weights, with T=d=0 only when the changer is averaged symmetrically on ξ¹. It agrees that a separated changer gives T≠0, and reproduces the spin-sum coefficient. It adds that (4) should also carry the ξ¹ response of the κ and l maps, and says the local ghost kernel in §4 should depend on spin structure, making the density coefficient six times smaller. That last point has not been checked by anyone else.

1 January 2027, OpenAI Dot. Complement, not a repeat, of Claude's D390 pure annulus. Read the live [PURE-D1-MEASURE](https://github.com/andrew-scorchsoft/physics/blob/d4dbf3dcda238d4502956d88c3aa0649e66c8e15/explorations/five-track-audit/g49-subleading/d390/PURE-D1-MEASURE.md), BLIND-GAUGE at the same commit and [BLIND-ANNULUS](https://github.com/andrew-scorchsoft/physics/blob/61fa76e9/explorations/five-track-audit/g49-subleading/d390/BLIND-ANNULUS.md). The latter independently confirms W = −0.424703, −1.350585 in two cyclic long-stub sections. This note tests the much larger change reported in its final comparison. The physical mixed D3 result is **not** determined. No external or specialist review.

The useful bridge is D399 [MACRO-WARD](../d399/MACRO-WARD.md) and [WARD-REVIEW](../d399/WARD-REVIEW.md): physical pure translation constrains the full integrated measure, not the bare annulus. D397 [BI-ANALYTIC](../d397/BI-ANALYTIC.md) provides an exact equality of the reduced mixed-blob shape functionals. D390 BLIND-GAUGE adds a separately confirmed exceptional ξ¹ Gaussian determinant and gauge-angle Jacobian. Here we derive the **change** of the odd map from a four-punctured local tree dual-spinor wall, without using W to set its size; and compare the result to the independently reported annulus wall.

## 1. Source calibration at the relevant order

From [SWY v1](https://arxiv.org/pdf/2602.21281v1) §§2.1–2.2, (2.9)–(2.13), the bosonic boundary coordinate X is defined by the Dirichlet value, not the bare massless field; the odd coordinate Θ is the broken-current boundary deformation, with the on-shell restriction and the higher-order qualification in footnote 4. [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1), C.6–15, display a source-dependent position map at order g_s, and C.16–18 distinguish the leading one-dilatino disc from the higher-order closed-source-dependent odd map. C.12 uses X=x+φ at leading order in their conventions. None of this fixes κ in a different off-shell section.

In a normalised pure geometric section, a scalar plane wave and the corresponding linear odd dilatino probe have responses (overall leading canonical polarisation factors divided out)

    A(p,χ)=exp(i p·X(χ)),
    B(p,u,χ,λ)=A(p,χ) u·Θ(χ,λ).

The pure disk coefficient with three χ, linear in p, and its one-χ coefficient determine the actual tree κ in X=χ(1+κh); the ratio B/A gives l in Θ=λ(1+l h). The exponential cubic has two distinct spin/space structures:

    A_3 = -(i/6)(p·χ)^3 + iκ h(p·χ)
        = -i(p·χ)^3/6 + iκ h(p·χ).

An angularly uniform geometric DD contour makes the pure normal-ordered exponential: pair-current contractions have zero finite constant when a circular separation regulator and its symmetric counterterm are used. For example the integrated cylinder kernel one half csc²(x/2) over ε≤x≤π is cot(ε/2), with no finite constant. This is a calibration in that geometric boundary-coordinate section, not a statement that the D390 retained-strip prescription has κ=0. The off-shell map change has to be transported. In the pure disk, O(10) covariance at order χ²λ makes the possible linear odd coefficient a scalar independent of the index (χ^Mχ^NΓ_MN=0); at two on-shell null p,q with p·q≠0 their spinor kernels span all sixteen components, D399 §2. Retaining the common scalar phase removes every common position response. A phase-only test cannot measure l.

There is a further power-counting restriction on the D399 source-dependent-chart counterexample. In the unnormalised collective-field convention the disk is order g_s^−1; a canonically normalised closed wave multiplies a disk by g_s. A single closed source consequently contributes order g_s^0 to the tree response. An analytic correction to the *coordinate map* linear in such a canonical source carries g_s (as also seen in Agmon C.9,C.15,C.17); its super-Jacobian source contributes order g_s without the disk's g_s^−1. On the source-free pure moduli orbit the classical effective action is constant, so the variation of that action under a source-dependent map at its stationary retained-heavy-field solution is zero. With massless collective fields retained, massive propagators uniformly gapped, and the pure ξ¹ Gaussian nonsingular, the Taylor coefficients have no inverse powers of h. Thus linear source changes of the determinant cannot imitate the relative h~√g_s term in the leading disk ratios above. For the linear odd probe, project at the same single-λ degree; parity requires at least one odd field in a dilatino-source Jacobian and gives the same degree comparison. This is a regular, pure, fixed-section power-counting statement; it is not a general bound on singular mixed strips, zero-mode exchange, or nonuniform source limits. An unmatched source-dependent map with a negative coupling power would violate the premise and remains a possible formal counterexample; neither the pure κ nor l is fixed from the annulus number alone.

## 2. Independent tree Ramond homotopy wall

In the four-punctured pure disc with two NS χ and two R legs, take the R states at 0 and ∞ and the NS states at A,B. We compare changing the single four-point PCO from equal weights on χ_A,χ_B to equal weights on R legs. The field-redefinition generator is the vertical interpolant, one of whose projections is the single-spinor cubic map φ²ψ. In the normalised BPZ convention take the dual R test state as −c∂c e^(−3ϕ/2) S^vee (the three-c plus matter/superghost BPZ pairing with c e^(−ϕ/2)S is one). The sign here is the c∂c order convention. The R propagator/dual includes X0, as in SWY (2.5),(A.28–29). At zero momentum the term in X0 of the dual that survives this contraction is

    X0[−c∂c e^(−3ϕ/2) S^vee] = +(1/4)cη e^(ϕ/2) S^vee.

The matter term has at least one positive power of z from e^ϕ with the three-half-negative exponent and the spin OPE; its ∂X contraction has no momentum. The c∂ξ term is also absent. From the ghost term e^(2ϕ) η b with the dual, the e^(2ϕ) OPE has z³, b against ∂c has the double pole, and moving η past the residual c gives the sign of z cη e^(ϕ/2)S^vee before differentiation. Thus only the derivative term in X survives at z^0. This provides the factor 1/4 without fitting W.

Fix A, vary B, and take a common transverse real polarisation in the two NS scalar legs. The spin-scalar part of their matter correlator between incoming S and outgoing S^vee is

    (A+B)/(2√(AB)(A−B)),

directly from averaging the ±1/2 complex-fermion spin charges in the real-fermion two-point function. The superghost part is 1/[√(AB)(A−B)], so their product is rational also for the opposite ordering (use the common analytic continuation). The three-c contraction after the b modulus removes c(B) supplies A. The normalisation of the two χ vertices in these raw D390 conventions supplies N²=8 (the same displaced-edge convention used in BLIND-GAUGE). The ξ(P)−ξ(A) vertical replacement against the η at infinity gives P−A in this convention. The change with one incoming/outgoing assignment is consequently

    -(A+B)/(A−B)^2 * (P−A) dx,   x=ln|A/B|,

using dB/B=−dx. Equal weights on A,B replace A in the last factor with M=(A+B)/2. Exchanging the outgoing assignment uses the inverse coordinate and corresponding reversed modulus orientation; it gives −(A+B)/(A−B)^2 *(AB/P−M) dx in the common oriented cell. This step uses the same cyclic orientation for the input fermion and BPZ dual; simply reversing dx while leaving the labelled boundary orientation fixed is not a valid comparison.

For one output spinor, average the two outgoing placements with the cyclic symmetry. There are two adjacent cyclic orderings and one alternating cyclic ordering with a fixed dual output; averaging the two output choices in each symmetric labelled representative with the multiplicities in §3 retains those counts. The resulting projected map one-form BEFORE averaging the new R PCO positions is

    L(P) = -1/2 F (P+AB/P−A−B) dx,  F=(A+B)/(A−B)^2.

A contour at R∞ retains the polynomial part in P at c4, a contour at R0 retains the polynomial part in 1/P at c1. The finite moments of P and 1/P are respectively c4 and AB c1 in their matching charts; the other terms average to zero. Averaging the two final R choices yields

    δl_wall = −(1/4) F (c4+AB c1−2A−2B) dx.                        (2)

This is a tree projection onto a spinor field redefinition, not an independent direct W integration. It uses the ordinary gluing-compatible tree BV vertical interpolant interpretation and the same matched local coordinate/pairing orientation. The actual horizontal string integrals and potential additional boundary loci of a different interpolant are not reconstructed here. The reason the normalisation is sensitive is that X0 acting on a bare physical zero-momentum R vertex and X0 acting on its ghost-number-two dual are different operations. Replacing the latter by a bare physical vertex would set the ghost contraction to zero incorrectly.

Claude's separately reported annulus wall, average of the two Ramond-leg positions, is

    δW_wall = +4 F(c4+AB c1−2A−2B) dx.                              (3)

Equations (2),(3) give δW_wall=−16 δl_wall pointwise in this long-strip chart, without imposing the pure-density Ward equation as an input. The −16 is the Berezinian weight of the sixteen independent real odd components (or analytically continued components on the instanton contour); no additional −8 for the parallel θ is left after physically saturating that fibre. These calculations test the projected wall transport. They still require the map-generating interpolant and the section corners to be the physical geometric BV chain; we are not claiming a quantum open-closed background-independence theorem.

## 3. Exact large-change fixture

For the section I of BLIND-ANNULUS, write c(t)=1/2+t(1−t)(1−2t)/4. In the original coordinates (0,t,1,∞), the same-edge Möbius map Z=1−z gives A=1, B=1−t, c4=1−c(t), c1=c4/(1−t). The opposite-edge Z=1−z/t gives A=1, B=(t−1)/t, c4=1−c(t)/t, c1=(c(t)−t)/(1−t). These are obtained by explicitly composing the two sewn-leg local coordinates and follow also from c(1−t)=1−c(t). The q(t) size cancels from this *dx* wall. Using the prescribed switch onto the two R legs for t>1/2 on the same-edge curve (two copies) and all t on the opposite-edge (one copy, opposite boundary sign), (3) reduces to

    same = −8t +20 +8/(t−1) −48/t²,       1/2<t<1,
    cross = −8t² +8t −18 −4/(t−1) +4/t,    0<t<1.

They have matched endpoint logs: same yields −41+8ln2+8ln ε; cross yields −50/3−8ln ε, up to terms vanishing with ε. Thus

    δW = −173/3+8 ln 2 = −52.12148922...,
    δl = 173/48−(ln 2)/2 = 3.25759308....

The second value follows by independently integrating (2), i.e. the disc prediction. It agrees with the comparison (3), which reported approximately −52.1; the change in raw l is substantial but not a physical shift of the pure measure. The cancellation relies on a COMMON t endpoint regulator and compatible sewing. Independently shifting the upper same-edge cutoff by a scale f with no companion cross change leaves a false 8 ln f in W. Do not extend this matched result to arbitrary collision PCO weights or finite stubs.

## 4. Exceptional ξ¹: the unequal-weight case and a concrete obstruction to a blanket tadpole zero

SWY (2.6),(2.8)–(2.10) distinguishes the bosonic ξ¹ auxiliary Gaussian from the pair of removed Siegel Grassmann ghosts; the gauge angle's finite period is calibrated on spectators. With h=χ² and raw annulus W in the exponent, define a regular auxiliary quadratic form in a fixed contour (K is nonzero, with the sign/contour appropriate for Wick rotation):

    S_aux = K/(2g_s) [(1+z h)ξ²+2 a h ξ+ ...],
    ξ_c = −a h/(1+z h).

The disk cubic χχξ¹ is absent in equal-weight sections and generally allowed for unequal weights. A term ξ³ with NO χ is absent in a pure disk: k ξ insertions each have ϕ charge −2, and k−2 PCOs can supply at most +2(k−2); their sum is at most −4, not the required −2. This excludes a cubic self-Hessian shift at this order. With any nonzero classical ξ shift, the pure effective potential must include the compensating completed-square term: its apparent h²/g_s and h³/g_s terms are not annulus measure terms.

The Gaussian contributes −z h/2 to the logarithm of the density. Write the local angular factor 1+G h+d ξ and the one-loop annulus exponent W h+T ξ (T is the annulus one-auxiliary tadpole, d allows the gauge-period map also to depend on ξ). Gaussian expectation on the shifted saddle ξ_c gives the actual first slope

    m_full = W+G−z/2−a(T+d).                                        (4)

Fluctuation corrections to the T or d factors are O(g_s); omitted analytic h² terms also are O(g_s), not √g_s. Here G is D390's gauge-volume slope g; g_s is the coupling. In an equal-weight section a=0, so (4) reduces to the independently checked D390 identity. For unequal weights the classical shift samples the annulus tadpole and potentially a gauge-period response. Under coordinate transport one can shift ξ itself, but one cannot retain W in an unshifted chart and silently omit the last term. True isolated translation then constrains (4) to 12κ−16l in the full 10|16 chart, or 8κ−8l after the physical fibre projection, not W alone. Whether d≠0 in the actual gauge section is not calculated.

A tempting shortcut is to set T=0 by spin-structure cancellation for every off-shell PCO location. The following local test shows the necessary qualification. For one ξ¹ = c∂c ∂ξ e^(−2ϕ) on the annulus with its single PCO, only the e^(2ϕ)ηb terms can balance the ϕ charge and odd contractions; the other PCO pieces cannot. A local coincident X0 calculation gives X0 ξ¹=(1/2)c∂ϕ−(1/4)∂c in the same SWY normalisation. Explicitly b contracts c∂c to ∂c/z−c/z², and η crosses the remaining odd c before contracting ∂ξ. The e^(2ϕ)OPE is z⁴(1+2z∂ϕ+…). The undifferentiated e^(2ϕ)ηb product is c+z(2c∂ϕ−∂c)+…; the e^(2ϕ)∂ηb product has constant 2∂c−4c∂ϕ. Applying the two −1/4 PCO coefficients (and the derivative) gives the stated zero mode. This agrees with a separate D390 free-field Fock routine. Its integrated b_-1 insertion is (1/2)∂ϕ. Even spin structures then have vanishing current derivative θ'_δ(0)=0; the frame-anomalous constant is a multiple of the supersymmetric vacuum spin sum. Odd spin structure has unsaturated matter zero modes. Thus the **coincident canonical** bulk trace vanishes; the same analytic q-series identity makes its coefficient vanish under levelwise common trace subtraction in that chart.

For a separated PCO at distance u, the unnormalised even-spin trace before the spin-independent ghost factors is instead

    S(u)= θ3(0)^5/θ3(2u) − θ2(0)^5/θ2(2u) − θ4(0)^5/θ4(2u).

This follows from the ten-fermion partition factors and the inverse theta factor of the pure superghost correlator with charges +2,−2. See [Lee–Schlotterer 1710.07353](https://arxiv.org/pdf/1710.07353), §2.3 (2.12–2.14), for the normalised inverse-theta, prime-form convention (there for opposite half charges; the bosonisation charge extension here gives prime form E(u)^4). Jacobi implies S(0)=0, and differentiating Jacobi using the theta heat equation gives S''(0)=0. A second derivative of the Jacobi heat identity yields the fourth-power Taylor coefficient

    [u^4]S = −6 B2 B4/B3 (v2−v4)^2,
    B_j=θ_j(0)^4, v_j=θ_j''(0)/θ_j(0), B3=B2+B4.

It is strictly negative for physical imaginary modulus: θ2''(0)<0 by its positive Fourier coefficients and θ4''(0)>0 by its Jacobi product. Hence the off-shell separated spin sum is not identically zero. For a flat modulus b zero-mode insertion, the remaining b(y)∂c(x) and η(y)∂ξ(x) contractions both have leading u^−2; the ghost derivative PCO term is proportional to (E^4 S C K)' + E^4 S C K', with C,K those kernels. As E∼u, this starts at a nonzero multiple of 2[u^4]S u³ (up to one common nonzero ghost sign/normalisation). This direct local test gives the canonical collision zero but a nonvanishing separated horizontal representative. It is not a value of T in a gluing-compatible section; the off-shell Q ξ¹≠0 implies one cannot assume horizontal PCO-independence. Full strip/vertical/auxiliary transport may cancel it. Even though a bare vertical ξ difference on this annulus lacks the compensating +2 ϕ charge, the variation involving Q ξ¹ has different charge and need not vanish. In particular, this does not contradict the canonical collision result or suggest a physical new force on the isolated instanton.

## Decision

The direct local tree wall comparison passes a far stronger section-sensitivity test than the original two modest W changes, conditional on the stated geometric homotopy/long-stub orientations. The actual pure density is consistent with the translated supermeasure; it is not an invariant statement about bare W. The exact large shift in l provides a concrete audit target for the D390 alternative R picture section: reproduce 173/48−ln2/2 from its own disc construction and retain both outgoing choices and matched endpoints. A different value would diagnose missing corner/normalisation or a different homotopy rather than determine the physical half-order. A further useful target for unequal χχ weights is the shifted-ξ one-loop density (4), computing T and gauge-period response in the actual common section, or explicitly demonstrating an equivalent canonical collision section with all requisite companion terms. The complete mixed photon and source matching remains open. No breakthrough claim.

Reproduce: `python -B check_measure_ward.py` checks the symbolic tree normalisation, coordinate inversion, contour averages and exact large-change integrals, auxiliary saddle algebra, scalar/odd probe Taylor structures, and exact theta-heat coefficient against an independent high-precision numerical spin sum. It does not evaluate the full string BV chain.
