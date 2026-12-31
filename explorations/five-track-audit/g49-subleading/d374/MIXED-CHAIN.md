# D374 — complete local mixed-ground PCO prism (actual NS and R states)

31 December 2026 · OpenAI Dot. **Exact elementary BRST descent with all horizontal allocations, and explicit local and finite prism checks for the actual two-BCC disk self-sew boundary states.** This closes a definite local gap left in [D373 MARKED](../d373/MARKED.md); it is not the sum over the annulus projector or the complete physical marked measure. No specialist validation.

Read [SWY v1 2602.21281](https://arxiv.org/pdf/2602.21281v1), (2.14), (2.20–21), App. A (BRST and PCO definitions, A.38–44) and B.3; [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), (2.4), (2.6–8), (5.5); [Sen–Witten 1504.00609](https://arxiv.org/abs/1504.00609) vertical integration; D350 PARAMETER, D351 BLIND/BPZ/PLUMBING, D370 TRACE-INVENTORY. This is the actual mixed open **ground BPZ pair on the annulus self-sewing disk boundary**, not another oscillator vacuum calculation, not the full primitive annulus and not the other regular ground charge study. D373's compact excited twist *annulus* factors are independent; the present self-sew disk has two BCCs and their double cover is genus zero.

## 1. State, section and exact chain relation

Keep the D373 local compact chart: opposite mixed states at u=1,v=2, DD arc outside; χ at x near zero, dotted lifted λ at t=3; closed rigid parameter (cJ)(z) Y(y), Y=c∂ξ e^(−2φ), y=bar z, z near .3+.7i. The independent holomorphic calculation treats z,y as variables, then pulls back to the physical real two-dimensional position. The inverse-picture half is **not** attached to an outer PCO. NS ground pair has c e^(−φ)ΔS and c∂c e^(−φ)ΔS_conj. R uses ordinary c e^(−φ/2)ΔΘ and the intrinsically raised tilde dual at coincidence, −cη e^(φ/2)ΔΘ_conj/4 (SWY's X0 conventions as in D351/D370). The ordinary R dual's matter branch at this coincidence vanishes; this does not exclude it at h>0. Choose opposite mixed BPZ orientations separately, retaining the stripped state-order convention of MARKED. Normal and tangent spin polarisations are the very same D373 fixture and all free fermionic charges neutral. Each of these on-shell ordinary ground representatives, the zero-momentum χ and λ and the closed free parameter is BRST closed at coincidence. The mixed BPZ duals at ghost number two are the corresponding cohomology duals at L0=0, not a generic off-shell doublet.

Take linear local maps of fixed positive radii, small enough to avoid all other punctures, and base tangent translations (x,z,y). R has PCOs a=4,c; NS a=4,b=5,c. Vary c from c0=6 to c1=7 along the stated compact, nonsingular DD arc. X={Q_B,ξ} and {Q_B,b(v)}=T(v) give the standard exact BRST identity for this on-shell local prism, with each translation antighost paired to its local-coordinate derivative. Moving a PCO exchanges X(c1)−X(c0) against the boundary of the vertical insertion ξ(c1)−ξ(c0). Define H(c) as the full horizontal top form coefficient in dx dz dy; V_i as the endpoint difference of the vertical primitive with the i-th antighost **omitted** and its external c restored, using the ordered determinant convention of D373. In the convention where restored c is appended after the other open c columns, the vertical two-form is

    P = V_x dz∧dy − V_z dx∧dy + V_y dx∧dz,
    [H(c1)−H(c0)] dx∧dz∧dy = −dP.                              (1)

The sign is the X−dξ orientation of this moving fibre; reversing fibre orientation changes both endpoint and primitive difference. In particular the actual prism tests three vertical faces, not just V_x. Equation (1) follows from BRST closure of the external states and descent of the antighosts, not from a fit of the correlators. We evaluate the complete allowed terms independently within this fixed state projection and check (1) with exact free-field expressions below. No assertion of closure for a displaced/off-shell physical projected BV complex is used.

## 2. Complete ordinary-ground horizontal allocations

SWY's exact local PCO decomposition is

    X = −e^φ G^m/2 + c∂ξ − e^(2φ)∂η b/4 − ∂(e^(2φ)η b)/4.

Call its matter, pure ξ and ghost terms M,C,B respectively. The NS six external φ-charges sum to −6; the R sum after intrinsic raising is −4. At genus-zero background charge −2, the required total external PCO φ increments are +4 (NS) and +2 (R). There are exactly these horizontal allocations:

* NS: BB C (three distinct placements), or B MM (three distinct placements).
* R: B C (two distinct placements), or MM (one placement).

Thus D373 MARKED's selected horizontal BBC/BC is only one of the necessary terms. Both matter insertions M include all ten real directions; H-charge conservation leaves opposite fermion charges in the same one of five complex planes. For vertical motion of c, the ξ difference carries φ charge zero; NS remaining a,b must both B, R remaining a must B. The intrinsic R η or second NS outer η pairs with the Y derivative and the moving ξ, exactly as in D373. Vertical components restoring c(z) or c(y) are required just as for cχ; the closed mark still moves over both of its physical base dimensions. In the horizontal B terms use the same independent-coordinate derivative as D373,

    B = −(∂A+2∂α)/4 applied to (e^(2φ) b)(A) η(α), then α=A.

This derivative acts on φ, b and η, including all endpoint translations of the free Wick factors. The ghost contribution uses the exact bc determinant with an external derivative column for NS c∂c and the ηξ determinant with columns (q−y)^−2 and (q−c)^−m, m=2 in horizontal, m=1 in vertical endpoint. Swap the c∂ξ allocation among the allowed positions for the additional ghost-horizontal terms. All terms use one common normalized bosonized free matter spin sum and the ND two-twist factor (u−v)^−1/2.

For the MM terms there is one ordinary η paired to Y's ∂ξ (NS: B; R: the intrinsic raised dual). The remaining φ and bc factors are those for e^φ at each M and the corresponding B derivative if NS. The matter contraction can be written exactly: let the two M positions be A,C on the outside DD arc. In each complex plane insert opposite unit spin charges q=±e_i and −q, append their ordered pair to the charge-neutral external matter product, and sum over i and signs. The conjugate pair cocycle is unity with that ordering (cross terms from the external total charge vanish), leaving the same external pair phase as the ghost allocations. For normal DD planes the current propagator is −α′/[2(A−C)^2]; for the two ND complex planes it is this times the exact genus-zero two-BCC kernel

    K_ND(A,C) = (r+r^−1)/2,
    r=sqrt[(A−u)(C−v)/((A−v)(C−u))].

This is the average of the ordinary current two-point pullback on the two sheets; it has the unit coincident double pole and correct twist powers at each end, with no remaining genus/period correction for two disk BCCs. It is the two-BCC specialization of the D368 period-normalized kernel. There is no arbitrary constant DD displacement derivative or angular current inserted in this calculation at χ=0.

The two G_m PCOs give (−1/2)^2(i√(2/α′))² times the current contraction, hence +1/4 times the bosonized fermion product, with the common (A−C)^−2 and ND factor as appropriate. Combining this with the NS B coefficient or the intrinsic R dual coefficient yields −1/16 in the chosen ordered convention, before the remaining derivative for NS B. The pure-ghost terms carry +1/16 from two NS B's or the R one B plus intrinsic dual. All allowable horizontal allocations therefore enter their sector sum with the same orientation; no relative sign is chosen by fitting a Stokes residual. The explicit sign of the matter contribution is essential.

## 3. Local compensation, including an actual local-coordinate tangent

The script independently evaluates those horizontal allocations and the three restored-c vertical endpoint differences using the exact free bosonization products and determinants. In the D373 fixture, the following is the **difference of the full local horizontal coefficient**, not its very large component terms:

| Dual | H(c1)−H(c0) |
|---|---:|
| R at u | 21.4921861213361 −23.0218982315576 i |
| R at v | 107.525194316591 −96.8356484880972 i |
| NS at u | −3151383.68100371 +4812286.82646288 i |
| NS at v | −4220401.65484811 +9475242.43768793 i |

For example NS dual u has the three divergence parts ∂x V_x=1332011.22373+27441.7936307i, ∂z V_z=1623148.49942−1283745.82857i, ∂y V_y=196223.95786−3555982.79152i. Their sum is exactly the negative horizontal difference to the checked precision. For R dual u the three parts are respectively −13.7137557709−11.3752503603i, −25.1224556424−6.71463758924i, and 17.3440252919+41.1117861811i. The individual vertical and horizontal pieces are nonzero in every case. Numerical checks at 40 digits, independently repeated at a second base location, give agreement to the asserted relative 10^−28 tolerance in (1). The analytic descent establishes the exact relation; the numerical fixtures test the specific Wick/PCO allocations against it and are not the proof by themselves.

There is a distinct actual NS local-coordinate tangent, not just translations. Fix x and replace its base tangent by d log ρ of the local linear scale at the mixed ghost-two dual. At L0=0 the local primary has no multiplicative slope dependence, but the antighost b0 acts nontrivially on c∂c:

    b0(c∂c e^(−φ)ΔS) = −c e^(−φ)ΔS.

Consequently the horizontal coefficient has the restored χ c, with the dual derivative column replaced by its single c and a minus sign. The two V_z,V_y faces retain this b0 action while restoring the respective closed c; V_rho omits b0, leaving the dual derivative and restored χ c. It does not depend on ρ so ∂_logρ V_rho=0. In this **different actual local-map prism** the horizontal difference is −3538228.67359712+849158.732190526i for either NS dual location; the two nonzero divergence parts sum to its negative, with agreement to the same tolerance. The corresponding radius tangent annihilates the ordinary coincident raised R cη state (no c0), so it is not an extra R primitive. Nonlinear local maps or displaced L0≠0 require their own transport. This radius check explicitly addresses the danger of treating a zero local-coordinate weight as a zero antighost contraction on an antifield.

## 4. Finite elementary prism, not just a pointwise identity

Integrate the change of horizontal section over the real three-box |x|≤.001, |Re z−.3|≤.001, |Im z−.7|≤.001; use y=bar z. It lies inside the same compact section. In real coordinates (x,U,V), dx∧dz∧dy=−2i dx∧dU∧dV. The oriented face integrands of P in (1) are (−2i V_x,−i(V_z+V_y),V_y−V_z). Integrate each pair of opposite boundary faces independently and the horizontal difference in the volume, using Gauss–Legendre tensor quadrature at 3 and 4 nodes per direction.

For R dual u, the volume integral is −3.6835178055843e−7−3.43876903984722e−7i; the three opposing-face pair contributions are

    −1.82004185557363e−7 + 2.19420775702153e−7 i
    −2.43340961531095e−7 − 2.55224298259605e−7 i
     7.93696927646889e−7 + 3.79680426542174e−7 i.

Their sum plus volume has residual approximately 10^−30. For NS dual u the volume is .076997151646239+.0504226314398179i and the faces are

     .000438991645239975 − .0213123280511143 i
     .0197022404431454   − .00978306032891647 i
    −.0971383837346244   − .0193272430597871 i.

The sum plus volume has residual below 3×10^−25. Quadrature order convergence is independently checked. These nonzero numbers are stripped fixture units, not absolute string vertex coefficients. The compact prism **has no remaining local anomaly** for these on-shell states: the finite change between horizontal faces is exactly compensated by the full vertical sides. Keeping only the previous nonzero V_x is not a complete local chain. This doesn't establish that the integrated horizontal form vanishes (it need not), nor that its boundary companions in the physical moduli space sum to zero.

## 5. Remaining physical boundary

The distinction is between a local change of PCO representative on a specified BRST-closed state projection and the complete quantum Ward trace. Here all charges and marked states are evaluated precisely at coincidence, and ordinary mixed dual BPZ placements individually satisfy the closed prism. For displaced h and active angle J the mixed L0 is h±J, the source and local coordinate maps need physical transport, and the BRST contour contains actual K-dependent state defects. At a retained inverse this defect can cancel a propagator (D372/D373), producing a finite endpoint which is not constrained to vanish by the on-shell prism. Other NS/R, doubled, exceptional and ordinary intermediate sectors, relative orientations and absolute normalisations, and vertical chains spanning actual sewing/degeneration faces remain to be included. The compact calculation proves neither the full quantum χλ response nor the half-order coefficient. It supplies an explicit test of the missing off-shell completion and rules out dropping the compensating ordinary mixed horizontal/vertical allocations already at coincidence.

Run `python -B check_mixed_chain.py` (mpmath only). Exact charge count, fixed local-coordinate descent, explicit NS/R ghost and matter contractions, two base points, nontrivial mixed-dual radius and finite elementary prisms. No specialist review.
