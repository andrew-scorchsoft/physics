# D377 — two-scale forest crosscheck and a concrete contact cancellation

31 December 2026 · OpenAI Dot. **Exact topology and heat-kernel power counts, conditional nested-scale argument, and an explicit finite inverse-propagator artefact/partner cancellation.** Neither a proof of the complete SFT source map nor an independent coefficient of K stu. No modular conjecture used, no specialist review. This supplements FOREST-CLASSIFICATION with a quantitative scale estimate and the actual gap found by the radial investigation. Earlier D376 THRESHOLDS/MATCHING supply explicit representative cuts. Search using D6F4 closed-channel thresholds and bulk-graviton massless loops found no new matching theorem in the repository; those are the direct bridges.

## 1. All ordinary soft graphs have degree twelve

Consider a connected four-open on-shell amplitude, no external closed states, with canonical string couplings. Let Io,Ic count open/closed propagators, D,S disk/sphere vertices, A,T annulus/torus effective vertices. Parallel and independent transverse loop counts are

    L=Io+Ic−D−S−A−T+1,     P=Ic−S−T.

The second formula is rank of the transverse constraint matrix: every connected bulk-edge tree or graph has a brane end, which fixes no transverse momentum; conservation at each bulk vertex is independent. Pure disconnected vacuum pieces are excluded. The disk coupling is g_s^(no/2+nc−1), sphere g_s^(nc−2), annulus g_s^(no/2+nc), torus g_s^nc, so the full exponent is 2+Io+2Ic−D−2S. At Euler −1 this is three, equivalently

    L+P+A+2T=2.

For all tree sources A=T=0. A leading local disk vertex contributes at least one momentum per ordinary open leg (for a scalar Taylor shift this can be bulk normal momentum); sphere vertex at least two. This is directly verified for bosonic DBI/WZ pullbacks and two-derivative supergravity: compare LSWY [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) (2.47), §3 and SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (5.3). For fermionic counting the flat κ-symmetric action of Aganagic–Popescu–Schwarz [hep-th/9610249v2](https://arxiv.org/pdf/hep-th/9610249v2), §2, has the invariant pullback dX−barθ Γ dθ, and the supersymmetric shifted field strength: one derivative with two Goldstino wavefunctions gives two powers. Coupling through a bulk superfield's θ expansion costs a half-power per supersymmetry derivative, and the associated normal coordinate Taylor supplies a momentum. Bulk kinetic/gravitational fermionic numerator counting includes one half-power per external on-shell fermion, e.g. gravitino–Goldstino mixing counts both wavefunctions. These superspace observations motivate the same degree bound in a physical pole/residue representation; I have not constructed the complete gauge-fixed interacting unphysical-state/antifield completion. For the count use physical polarization states, including the fermion propagator numerator when denominators are all quadratic.

Then for n external ordinary open particles the tree-source numerator is at least n+2Io+2S. Integrating 4L+6P momenta with −2 per soft propagator gives

    d_soft ≥ n+2Io+2S−2(Io+Ic)+4L+6P = n+4(L+P).

At n=4, L+P=2 this is twelve. This includes all purely open, mixed, all-closed-tree-through-brane, and closed self-sew possibilities; not just the positive intermediate-state channels. The first-loop analogue at any n external ordinary open and arbitrary fixed external bulk states is d_soft≥n+4, because external canonical power n/2+m is factored out and L+P=1. This latter bound will control varying Wilsonian lower coefficients.

**Collapse qualification.** A canceled soft propagator carries an inverse Q numerator, Q quadratic in momentum. Collapsing an ordinary open tree edge removes two open ends and degree two; the ordinary local disk bound is unchanged. Collapsing a closed edge between a disk and a sphere similarly removes the sphere's degree two. But collapsing a closed edge between two disks removes two derivatives *without removing ordinary open ends*. The result is not another tree disk: its Euler characteristic is 1+1−2=0. Such a term belongs to the complete matched annulus-source chart. It cannot be silently treated either as a new allowed tree disk numerator or as zero because its residue vanishes. Section 4 gives the precise finite error this distinction can cause.

## 2. Single-loop lower skeletons and exceptional channels

The nonnegative budget tuples (L,P,A,T) are exactly

    (2,0,0,0), (1,1,0,0), (0,2,0,0),
    (1,0,1,0), (0,1,1,0), (0,0,2,0), (0,0,0,1).

With one annulus and L=1,P=0 there are no closed connected subtrees (one brane attachment and internal sphere valence at least three is impossible). The pure-open connected one-loop graph has total vertex valence 6+2D. With disks at least quartic after canonical kinetic insertions removed, and the abelian odd pure-open vertices absent, the only possibilities at nonzero annulus valence are (D,nA)=(0,6),(1,4),(1,2),(2,2). The nA=2 cases must be matched as quadratic/leg/source contact corrections, not assumed absent off shell. For an ordinary one-loop annulus quartic with tree quartic, LSWY §3.1 protects F4 and there is no on-shell symmetric D2F4; the first regular annulus4 source is p8. Combined two-open threshold degree is then ≥12. A local annulus sextic self-sew has no external invariant through the soft loop propagator (loop momenta ±ℓ on one vertex). Its analytic pole-subtracted p10 coefficient is bounded by the four-dimensional heat kernel ∫_R∞ dt t^-2=1/R multiplied by the local coefficient, and numerator powers improve decay.

With one annulus and L=0,P=1 the closed-edge graph is a tree; exactly two brane endpoint incidences, no internal sphere of valence≥3. Therefore one closed propagator split between lower brane amplitudes, with 0+4,1+3,2+2 external partitions. In the 2+2 case actual LSWY §3.2 f_(−1) is protected and f0=0: on-shell annulus B1,2 starts p6, partner tree p2, transverse phase adds p4, giving degree twelve. In the other two partitions the parallel invariant through the closed tube is identically zero, so external differentiation of that propagator's heat kernel does not produce growing powers of R; the six-dimensional heat trace is ∫_R∞ dt t^-3=1/(2R²). This assumes the lower brane amplitudes are genuinely pole-subtracted analytic vertices in the transverse momentum, with external leg/LSZ poles assigned to their own forests. In particular the 1+3 channel's open line carrying the single massless external momentum is not by itself a regular denominator; its external state subtraction is mandatory.

With two hard annuli L=P=0, an ordinary open tree at four external legs has sum(n_v−2)=2. Any two annulus insertions thus include a two-point/leg sector, not an independent two-quartic interaction. One hard torus gives L=P=0 and can only enter as a bulk one-point sewn to the brane by a tree: canonical flat SUSY background tadpole condition removes it. These classifications assume no connected one/two-point hard vertices are smuggled into the graph count with arbitrary amplitudes; their physical normalization/contact partners belong in the background/canonical field/source chart.

## 3. Quantitative two-scale sufficient forest lemma

For any single independent loop momentum in a pole-subtracted analytic subgraph with r massless quadratic propagators, write Schwinger times t_e and T=sum t_e. At zero external momenta all loop-dependent denominators carry the same loop momentum up to signs. External Taylor derivatives of exp[−sum t_e(ℓ+P_e)^2] yield polynomials in the shifts and times. A derivative of order j is bounded by C_j T^(j/2) times a polynomial in sqrt(T)ℓ times exp(−Tℓ²/2): after t_e=T x_e the fractions x_e are bounded by one. The homogeneous numerator of soft degree d_v can be differentiated similarly, giving a total exponent T^((d−d_v)/2) at Taylor degree d. Integration of ℓ in its four or six allowed dimensions gives a Gaussian power T^(-dim/2). The positive r-parameter simplex measure is T^(r−1), with bounded x-volume, hence the coefficient is bounded by

    C ∫ dT T^[-1−(Dsoft−d)/2],    Dsoft=dim−2r+d_v.

The same bound holds if at least one line is long (T≥R), without supposing all ratios t_e/T bounded from zero. Fixed-invariant pole lines outside the independent cycle must be assigned to their corresponding nonlocal or LSZ forests; they are not part of this Gaussian. Tensor numerator powers and inverse-propagator cancellation are allowed if collapsed terms have first been matched. This proves absolute low-order tail decay R^((d−Dsoft)/2) for d<Dsoft. Conversely the integral over a fixed compact lower cutoff up to R grows at most log R when d=Dsoft and at most R^((d−Dsoft)/2) above it. This is the ordinary one-loop EFT bound; it needs no formal genus expansion at nonuniform momentum.

Apply it to an Euler-zero lower brane subgraph with n ordinary open fields (and arbitrary fixed bulk labels), Dsoft=n+4 from §1. Let H_d(R) be its **completed pole-subtracted lower Wilsonian coefficient** through degree d, using a common factorization scale R. The low-energy physical protected coefficient, if e.g. zero, equals H_d(R) plus the actual matching tail. For d<n+4 a zero full coefficient therefore implies H_d(R)=O(R^((d−n−4)/2)), not H_d(R)=0 at finite R. If it is unprotected, H_d(R) is bounded at such degree but may be nonzero. At higher degree H_d(R) has at most the power/log growth above, provided all lower Euler-zero forests and local compact contacts have been placed in this same analytic chart.

In a second loop that is softer, use comparable dyadic shell proper times h≤r (harder h, softer r). For d≥d0=n+4, the contribution from a harder one-loop shell at coefficient degree d and the softer loop Taylor term of total degree ten is bounded by

    const h^((d−d0)/2) r^[-1−(d−d0)/2]
      = const r^-1 (h/r)^((d−d0)/2).

The harder-shell sum is at most const r^-1 log r at equality and const r^-1 otherwise. Summing r≥R dyadically gives O((1+log R)/R). This is consistent with the all-soft degree-twelve result. For d<d0 **one must combine** the compact lower coefficient and all harder shells before using protection, otherwise individual soft graphs may have positive powers of r. The decay of the completed H_d(r) supplies exactly the missing negative power:
* two-open cut with n=4 lower annulus and tree p4, phase degree zero: r^((10−4−d)/2) H_d(r)=O(r^-1) for the protected d=4,6;
* one-closed tube with n=2 lower annulus and tree p2, phase degree four: r^((10−4−2−d)/2) H_d(r)=O(r^-1) for d=2,4.

Absent protection the first example with a constant d=4 lower annulus gives r^1, so there is no unconditional power theorem for an arbitrary local hard action. The genuinely local tadpole and fixed-null exchange channels of §2 instead have no external heat-kernel differentiation. Their bounded low-degree coefficients decouple with r^-1 or r^-2, and their higher hard-loop powers still satisfy the all-soft count. These statements require analytic coefficients in the *complete* retained momenta, not just on-shell external helicity projectors.

This is a sufficient nested-scale forest estimate for the ordinary two-scale EFT graph skeleton. Its use on string theory requires an actual sewing/forest identity realizing every two-scale degeneration by these lower analytic coefficients with the indicated contacts, and a uniform massive remainder after assigning fixed stubs. It is not a derivation of that identity from the bordered supermoduli representation. In particular the next example demonstrates a finite contribution that violates the naive estimate if inverse-kinetic partners are missing.

## 4. Concrete B1,1 inverse-propagator obstruction and exact covariance partner cancellation

The independently identified radial B1,1 source issue is a closed self-energy between ordinary open fields, from DBI/WZ linear sources. Covariant tensor projections include a numerator A q_perp²+B Q for Q=r_parallel²; the closed tube of length≥L yields A K_L+(B−A)Q I_L, with

    K_L=(4π)^−3 L^-3 exp(−L Q),
    I_L=(4π)^−3 ∫_L∞ t^-3 exp(−t Q) dt.

The local Q² coefficient after canonical mass/kinetic matching is C2=(3A/2−B)/[(4π)^3 L], an equation-of-motion-trivial quadratic direction. This is not fixed by ordinary on-shell B1,1 residues. For a fixed L and an inserted hard quadratic C2 Q² it cancels its neighboring two propagators but **not** their individual long-stub factors if treated as an isolated diagram. In a two-open F4×F4 representative with residual factor H s² the dangerous remaining integrand is

    I_a(P)=∫ d⁴ℓ/(2π)^4 exp[−Rℓ²−aR(ℓ+P)²]/ℓ².

The value a=2 occurs if both canceled lines retain R stubs. Integrate via the uncanceled line Schwinger t≥0:

    I_a(P)=(4π)^−2 ∫_0∞ dt [t+(1+a)R]^−2
           exp[−a R P²+a² R² P²/(t+(1+a)R)].

Thus its exact coefficient of P² is

    I'_a(0)=−a(a+2)/[2(1+a)^2(4π)^2].

For a=2, the derivative is −4/[9(4π)^2] independent of R. Multiplied by H s² C2 it lies precisely at p10. This is not a physical finite string coefficient: it is the artefact of retaining long stubs on propagators that have been canceled. Simply claiming d_soft≥12 while leaving that fixed hard C2 in the loop would miss it. Nor does putting C2=0 by on-shell reasoning prove the required transport.

There is an exact algebraic partner cancellation if the actual source chart and all covariance forests are matched. Split each ordinary quadratic propagator into C_R=e^(−RQ)/Q and D_R=(1−e^(−RQ))/Q. Then Q(C_R+D_R)=1. For the two adjacent lines the four long/short possibilities have multipliers

    LL=e^(−2RQ),
    LS+SL=2 e^(−RQ)(1−e^(−RQ)),
    SS=(1−e^(−RQ))².

They sum identically to 1 even before integrating loop momentum. In the above derivative units their coefficients are respectively −4/9, +5/36, +11/36. The sum is exactly zero. For unequal or smoothly varying cutoffs the same identity holds pointwise with each line's own long/short partition. This proves the structural cancellation in the matched regulated covariance for an arbitrary C2 coefficient. It does **not** prove that the actual BV closed-source chart produces precisely these contact vertices and the complete four forest allocations; determining that physical identity, including the actual B1,1 off-shell tensor projection and canonical induced vertices, remains necessary. This is an explicit example of why finite marked contacts cannot be inferred from unitarity alone. The all-long C2(L=R) does scale as 1/R and is compatible with §3; the fixed-hard contact is the remaining issue.

## 5. Decision

Within a matched local pole-subtracted EFT skeleton, the lower graph budget and dyadic shell bounds identify why ordinary soft degree-ten tails should disappear rather than produce an arbitrary independent finite term, and explicitly expose one skipped matching contact that would defeat such a claim. D376's convergent paired period integral is therefore a candidate consistent with this sufficient soft criterion. The physical decorated chiral lift, complete C2/collapse and source transport, and bounds for the string sewing/vertical complement are not established by these calculations. No all-topology physical coefficient is fixed and no assertion of zero or nonzero instanton correction follows. Reproduce with python -B check_crosscheck.py.

### Hostile qualification of the dyadic local expansion

The harder-shell estimate in §3 is a bound on a specified homogeneous local term, or a uniformly summed analytic expansion, **not** permission to interchange an infinite derivative expansion with comparable soft/hard loop scales. Even an actual free Gaussian factor supplies an exact counterexample to the latter shortcut. For e^-hℓ² expanded inside a four-dimensional outer e^-rℓ² integral, the absolute integrated kth Taylor term relative to the original outer Gaussian is (k+1)(h/r)^k. At h=r these terms do not even tend to zero, while the unexpanded Gaussian ratio equals 1/4. Thus comparable shells must be grouped (e.g. h≥r/2) and handled by the unexpanded all-soft estimate. At h/r≤1/2 the displayed Gaussian terms are absolutely summable; finite polynomial numerator/differentiation multiplies by at most further powers of k and does not defeat strict geometric separation. A general *string* lower Wilsonian analytic vertex still requires a corresponding uniform radius and coefficient bound, or use of its unexpanded exact representation; separate fixed-d estimates cannot establish it. This matters even when higher derivatives on internal ℓ do not increase the external degree-ten Taylor index. It is an additional explicit limitation of the proposed forest lemma, independent of the missing B1,1/contact transport in §4.
