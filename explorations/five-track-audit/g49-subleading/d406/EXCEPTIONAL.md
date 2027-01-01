# D406 — the exceptional NS endpoint and its physical auxiliary partner

1 January 2027 · OpenAI Dot. **Exact local identities, and a uniform cutoff test for the transverse pure-IIB one-mark side cell.** This closes a particular possible leftover in [D405 CHAIN](../d405/CHAIN.md) and [CUTOFF](../d405/CUTOFF.md): is the finite lateral compensation lost when the side separating leg degenerates onto a ghost rather than an ordinary propagating state? It also checks the outer side-to-vertex seam. No specialist validation. No result for the full measure, the complete `a1`, or the D3 correction is asserted.

Sources reopened from the primary PDFs: [Agmon's thesis](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), (2.1–3), (2.69), (2.81–90), (2.94–111), (A.7–13); [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632), §2 geometric sewing; [Sen 2104.11109v3](https://arxiv.org/pdf/2104.11109), §4 massless open integral; [Barman et al. 2606.06596v1](https://arxiv.org/pdf/2606.06596), §6 and App. B for the **normalisation control only**. The latter is a different type-0 theory, not this IIB trace. The sign, vertex normalisations and positive contour convention follow [D404 sign bridge](../d404/sign-bridge.md), independently calibrated against IIB NS poles and metric response. Earlier IIB [D391 BLIND-SEAM](../d391/BLIND-SEAM.md) found a spin-summed repair to (2.109), but not the individual-spin proof and actual jointly regulated endpoint coefficient below. The general Ward and elliptic identities themselves are standard; no priority claim.

Kill test: a nonzero pure-vertical open-annulus ghost trace, a nonzero constant part of the averaged R neck kernel at the q1-degenerate endpoint, a surviving q2 zero-mode term in the auxiliary cubic self-sewing, or a mismatch between the level projector and local Q Laurent coefficient invalidates this closure. We test these in the actual side family rather than replacing its finite shape by a rectangular strip.

## 1. Exact separating-plumbing chart

Use `Q=q2`, `b=q1/(2L)`, `L=αλ`, `x=Q/α²`. From (2.69),(2.82),(2.84),(2.88), without dropping powers of b,

    z'=-2b/(z-b),
    w2=2α(z+b)/(3b-z), w3=2α(z-b)/(z+3b).

The Möbius matrices of w2,w3 are `[[2α,2αb],[-1,3b]]`, `[[2α,-2αb],[1,3b]]`. Their sewing `M2^-1 [[0,-Q],[1,0]] M3` yields fixed points ±r and strip half-length T by

    r/b = sqrt[(1-9x/4)/(1-x/4)],
    cosh(T) = (1+3x/4)/(2 sqrt(x)),
    u=2 atan(r),
    p=2 atan[r/(sqrt(3)b)].

The sign of the Möbius trace is removable by choosing a lift; the multiplier and fixed-point ratio are as displayed. In particular **T and p are independent of q1 exactly**, not just at leading large L. The cubic point z'=exp(iπ/3) maps to z=i sqrt(3)b. This agrees with the adjoining central chart to the accuracy (or the explicit collar repair) detailed in D405. For q1→0 the closed puncture becomes a small-u displacement from the open insertion at w=0. The open vertex coordinate can be chosen at Q=1 to agree with the actual sewing and extended smoothly into its vertex region; the thesis acknowledges it does not specify that extension. No invariance under a singular extension is assumed here.

## 2. The q1 exceptional state is not the q2 Ramond ground trace

Equation (2.1) gives the NS zero-level states. In a simultaneous phase convention consistent with the raw quadratic pairing use

    U=c∂c e^(-2φ)∂ξ,     ζ1=ηc,
    ζ2=b0 U,              κ2 with b0 κ2=ζ1.

Ghost numbers are 1,2,0,3 respectively. (The names κ1 and U are equivalent here.) The BRST contour of (A.7–13) gives `QU=2ηc=2ζ1`; the other three BRST images vanish at this level. In particular `{Q,b0}=0` on the level-zero subspace implies Qζ2=0. Thus the exceptional part of the zero-level complex splits into the contractible U,ζ1 pair and the retained gauge/dual pair ζ2,κ2. The homotopy `h ζ1=U/2`, zero elsewhere, obeys

    {Q,h}=P_{U,ζ1},   h²=0.

It is **not** the identity on all level-zero NS states. With the matched BPZ pairing this is the exceptional inverse kinetic contraction, not an integration over ζ2 and κ2. Sen gauge (2.2–3) retains U as the finite propagating auxiliary; its phase must be transported with its two vertices. In the raw `exp(S)` conventions D404 finds P_U=−1/2 and the mixed two-surface sewing effectively +1/2 from the geometrical external factors. There is no extra loop factor in the once-separating CO-to-annulus exchange. The rigid ζ2 gauge volume is accounted for separately by the physical gauge pushforward, not by this local contraction. The ten translations have no unmarked open-annulus vector tadpole by target-rotation symmetry; one R separating leg on the CO disc is forbidden by fermion parity/picture balance. The retained cohomological and gauge integrations elsewhere are not computed here.

The R ground modes propagate (or are projected) in the **q2 self-sewn loop**, not the q1 NS separating line. The R ground spin weight 16 and its `P2/(2u)=8/u` pole are compatible with the independent dual R tower check: the NS spin weights supply precisely the opposite pole by Jacobi. The q1 exceptional projection does not warrant dropping the R ground piece from an unprojected vertical comparison.

## 3. Actual IIB per-spin auxiliary partner

Notation: `ρ=exp(-T)`, `E(p)=2ϑ1(p/2|ρ)/ϑ1'(0|ρ)`, `θν(p)=ϑν(p/2|ρ)`, `e=∂p log E`, `hν=∂p log θν`, `Pν=θν(0)^4/η^12`, `σν=(+,-,+)` for even spins 2,3,4. The odd spin has unsaturated matter fermion zero modes. From the actual D405 fixed-spin primitive at an ordinary local PCO position p,

    Rν(u,p)=θν(2u)/(θν(0)E(2u)) × θν(p-u)E(p+u)/[θν(p+u)E(p-u)]
            =1/(2u)+(e-hν)(p)+O(u).

The pole is universal, the constant is not. For the R self-sewing the cubic vertex has no PCO, and the moving PCO is the matched averaged neck insertion. Its actual contour kernel in D405 is a cotangent term plus an odd sine series in u; it consequently has only the common `P2/(2u)` pole and **no constant** in the q1→0 expansion. This uses the two matched contour representatives and compact separated neck, not a point PCO at a guessed real p. The side q1-degenerate primitive in the stated S units is therefore

    C(T,p)=P4(e-h4)-P3(e-h3).                         (1)

If all even spins instead use the same local p, the answer is `Σ σν Pν(e-hν)=-Σ σν Pν hν`. In either case the cancellation of the pole is exact. The change to an averaged, spin-dependent neck representative is not accomplished by using the point-Pco expression for every spin and then removing its spin-2 contribution from just the exchange.

**Per-spin identity, not a spin-sum fit.** Take the Weierstrass function for the doubled annulus periods in the p coordinate. The Jacobi ratios obey

    (θν(p)/θν(0))²/E(p)² = wp(p)-eν,
    (log E)''' = -wp'(p),

where `eν` on this line is the corresponding half-period value of wp. For the first equality the left side is elliptic, has a double pole of coefficient one at zero and a double zero at the corresponding half period; the difference from wp is constant. The second follows since `-(log E)''` has the same pole and periodicity, and differs from wp by a constant. Hence exactly in each spin,

    E(p)² θν(0)²/θν(p)² × (log E)''' = 2(e-hν).       (2)

This corrects (2.107–9) with E², not E; for a common p the spin sum on the right is `-2 ΣσνPν hν`. It also proves the identity before applying a linear contour average to an individual spin. No IIB correlator coefficient from type 0 has been inserted.

One can establish the ghost sign and square of E directly using the BRST difference rather than assuming the printed third-derivative expression. In the ordered raw torus bracket,

    <Bt [X(p)-X(p')] U>
        = <Bt [ξ(p)-ξ(p')] Q U>.

The stress-tensor term from `{Q,Bt}` is the moduli derivative of `<[ξ(p)-ξ(p')] U>`, identically zero because it has two c's and no b on the torus. Local-radius derivatives also vanish for U, which is a weight-zero primary: the inhomogeneous c∂c transformation is proportional to c² and vanishes. The raw `QU=2ηc` contour is the one checked against the kinetic pairing in D404. Moving c across the two odd fields ξ and η gives no extra sign. The ηξ difference of (2.97), without the common bulk-boundary pole, is `(e-hν)(p)-(e-hν)(p')` in a matched spin convention. Multiplication by `<Bt c>=2πiη²` and the remaining spin partition, with the existing 1/2 spin/reflection quotient of (2.101), gives `2πi σν Pν(e-hν)` per dt. The location-independent integration constant is zero: the doubled-correlator inversion p→−p fixes the weight-zero insertion and reverses the oriented B_t contour, so the one-open integrand is odd. Equation (2) supplies the same absolute odd function and excludes the printed parity-even expression. This uses only the regular even-spin correlator (or its linear contour average with transported local coordinate), with choices avoiding spurious poles.

Thus the **raw** annulus-U coefficient is `2i∫ C dT`, for the actual side assignments of (1). In the common local-p region the corresponding expression is `−2i∫Σσ P h dT`. With raw CO coupling `−2i`, the mixed contraction effective +1/2 and the two reflected interfaces, the auxiliary exchange is `+2∫ C dT`, exactly opposite the raw wall `−2∫ C dT`. This is the local pair in D404 sign-bridge §2, now applied before spin summation and to the actual side's degenerate endpoint rather than assigning all spins a local p. In S units both raw signs are reversed together. Any unequal spin assignments or different q2 projector on the two faces would spoil this cancellation; a single-spin use of the *spin-summed* formula would be wrong.

## 4. The literal q2 projector and the finite endpoint number

At q1=0 the auxiliary U is primary, and its annulus amplitude has only the modulus antighost. Transport of the external local chart has no contribution, nor does a PCO derivative term without B_t (two c's, no b). Thus one may compare the actual operator-level Laurent expansion in the local Q coordinate with the analytic pullback `C dT`. In this sector the Q^-1 term of that form is the level-zero contraction: it is not a guessed subtraction at fixed geometric T. The massive projector 1-P0 deletes that term, for the tangent and the matching auxiliary exchange simultaneously. The separate finite U-in-U-out self-contraction at the q1=0 double degeneration is the cubic UUU vertex of (2.99): six c's and at most one b from the single PCO, so it vanishes by the three sphere c zero modes. In R sewing the averaged spin-2 constant in the auxiliary endpoint is zero. This handles the exceptional auxiliary partner without turning the retained gauge/cohomological measure into an ordinary propagator.

Compute the actual finite-Q remainder analytically. At long length `v=ρ²` and fixed p,

    P4-P3=-16-256v+O(v²),
    e=½cot(p/2)+2v sin p+O(v²),
    P3 h3-P4 h4=-4 sin p + v[-16 sin p cos²p+64 sin p cos p-144 sin p]+O(v²).

It follows that

    C0(p)=-8cot(p/2)-4sin p,
    C1(p)=-128cot(p/2)-16 sin p cos²p+64 sin p cos p-176 sin p.

At `p0=π/3` these are `C0=-10sqrt(3)`, `C1=-202sqrt(3)`, `C0'=14`. The exact Möbius trace gives `T=T0-x/4+O(x²)` with `T0=log(α/sqrt(Q))`, and `p=p0-(sqrt(3)/2)x+O(x²)`, `v=x+O(x²)`. Hence

    C(Q)=-10sqrt(3)-209sqrt(3)Q/α²+O(Q²/α⁴),
    ΔB_Q = C T_Q - C0(T0)_Q
          = -(C-C0)/(2Q)+C(T_Q+1/(2Q))
          = 107sqrt(3)/α² + O(Q/α⁴).                 (3)

The coefficient 107√3 is a genuine nonzero *finite local projected endpoint density*, not a fitted cancellation or a residual in the full answer. The second term in ΔB_Q is the coordinate transport, and omitting it changes the coefficient. It is uniform down to Q=0 by analyticity (the even-spin pole is canceled; `p` remains in a compact interval disjoint from its spurious divisors; v and T-T0 are analytic in x). There is **no factor of L** in this remaining q1-degenerate auxiliary end, so the integrated endpoint remainder vanishes as α^-2 even for L/α² finite nonzero. The folded two-side absolute magnitude is only `214sqrt(3)/α²+O(α^-4)`; the paired auxiliary contribution has the opposite orientation. This is a much stronger check than a state-counting assertion that every boundary form vanishes at q1 or a claim that the integral is small at fixed L.

## 5. Outer Q=1 seam

Choose the CO-to-open-annulus vertex charts compatible at Q=1 with the actual cubic sewn chart. At q1>0 the base tangent along this seam is purely u because T is exactly independent of q1. For the transverse NSNS representative with one retained PCO and one replaced by a vertical ξ difference, only the η-containing part of the raised closed vertex can contribute. It has a single c; the matter term with no η cannot saturate the ξ insertion. On the doubled annulus the one b and the one c must both supply their torus zero modes: B_u has no b zero-mode component (its local Schiffer contour is a displacement contour, with zero integral on the constant cylinder b mode). Consequently B_u gives zero, independent of the detailed ξ endpoint. This checks the actual Q=1 tangent, not an assumed flat tangent everywhere; on the central seam dT is nonzero and D404's Ramond contribution survives. At q1=0 the pure-vertical U annulus transition again has c∂c and no b, so vanishes. A pure two-vertical NSNS corner has no b either. These are genuine ghost-counting zeros only for these regular separated transverse representatives. They should not be asserted for a second dilaton with its extra ghost terms (D404 already finds nonzero B_u there), or for a singular chart in which the two vertical insertions collide with the marked field.

**Decision:** no finite path-enhanced missing term from this explicit transverse NS separating auxiliary/regular endpoint at q1=0 or its flat Q=1 side-to-vertex seam, when the matched projected sewing of D405 is used. The compensation of D405's 272/3 is thus not lost through this particular endpoint. The computation does not fix the zero-mode measure over all fields, the BPZ/BV boundary insertions for the other representative or the full R dual-sector marked pushforward, the retained ζ gauge Jacobian, or the closed-channel degenerations. A common finite physical source across all charts is not excluded. No observable prediction, no contact recommended from this result alone, and no claim to have proved the finished Agmon coefficient.

**Reproduction:** `python -B check_exceptional.py` checks exact cubic matrices, the exceptional finite complex, the symbolic small-x coefficient and independent theta-function evaluation of (2) in each spin and (3) for finite α and Q, including Q as small as .001. The small numerical x remainder was initially tested with a too-tight bound of 1000x; the directly measured next coefficient is near 2059.4x, so the final test allows 5000x and asserts convergence to the independently symbolic 107√3. A direct finite integration is also evaluated; no numerical fitting to the expected full one-insertion result. No literature novelty claim is made for the standard Ward or elliptic identities themselves.
