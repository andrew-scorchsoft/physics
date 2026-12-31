# D380 — independent readback of finite-momentum collar and uniform forest tests

31 December 2026 · OpenAI Dot second wave. Audited FINITE-MOMENTUM, check_finite_momentum.py and the later singleton partition clarification. Neither this review nor these scalar tests are specialist validation or a physical p10 coefficient. The all-state compact matching remains necessary.

## 1. Physical strip normalization and signed moment (passes)

Use the free boson action 1/(4πα′)∫|∂X|² on half strip width w=1/2. The orthonormal transverse zero mode has squared wavefunction 1/w=2; the n≥1 modes have boundary product (2/w)σ^n=4σ^n, where σ=+1 same side or −1 opposite. Their one-dimensional kernel at separation d is exp(−2πn|d|)/(4πn). Multiplying by the Gaussian inverse kinetic normalization 2πα′ gives 2α′∑ σ^n exp(−2πn|d|)/n. This recovers the actual signed cylinder image 2α′ b_±, including its absolute normalization. The zero-mode kernel has quadratic flow action 1/(8πα′) along the strip; its covariance on the theta graph is 4πα′ times the graph inverse Laplacian. Thus C(x,y) relative to separable terms is −2πα′R(x,y), precisely the Green sign used in FINITE-MOMENTUM.

Two equal and two opposite side assignments multiply by +1 and −1, respectively, from the oriented boundary one-forms. Integrating over both signs of the difference d gives

    J(z)=(2/π)∫_0^1 [(1−v)^−z − (1+v)^−z] dv/v.

The first coefficient is (2/π)(ζ(2)+ζ(2)/2)=π/2; independent positive square-log integrals give (2ζ(3)−ζ(3)/4)/π =7ζ(3)/(4π) at second order. Analyticity in a disk |z|<1 follows by uniform integrability of (1−v)^−r times powers of log(1−v) for any r<1. In fact the exact expansion is holomorphic throughout Re z<1 if local compact z domains are taken. The equality of the two local side sums beyond quadratic order is important. It is not by itself a statement about the off-diagonal cross-cap KN factor or total chiral measure.

The first moment deficit is independently obtained from the odd image series:

    ∫_0∞ d(b_−−b_+) dd = 2/(2π)^2 ∑_(n odd) n^−3 =7ζ(3)/(16π²).

The total oriented covariance integral on a length-t interval is 8α′[t∫(b_−−b_+)−∫d(b_−−b_+)]+exponentially small, hence πα′t−7α′ζ(3)/(2π²). The deficit is real, and applies to the strip before cap completion. It cannot be promoted to an additive topology-relative shift in a physically matched chart.

## 2. Actual theta graph and odd caps (passes, conditional cover)

The cycle matrix with rows (1,0),(0,1),(−1,−1) is divergence-free. A unit flow along the path between points has energy L0, and minimizing over cycle corrections gives L0−VᵀY⁻¹V with V=x C_e−y C_f. This is the exact resistance, including the same-edge path with L0=|x−y|. It is nonnegative by the minimizing energy formula. For one tight interior pair of momentum Q=−p−q and two null singletons p,q on A,B, covariance −2πα′R and p⋅q=Q²/2 give the exponent −S[R(x,A)+R(x,B)−R(A,B)]/2, S=2πα′Q², i.e. −S x(t_e−x)c_e. Its exact bound

    ∫_0^t exp[−S c x(t−x)] dx ≤ min(t,4/(S t c))

follows by splitting at t/2. It does not need any claim of positive crossed Mandelstam invariants simultaneously. A separate analytic sector with Re S>0 and bounded ratios of the other invariants to |S| is sufficient; generic physical scattering itself is not such a positive real cone. The scalar estimates do not establish that one common analytic continuation of the whole physical sum is already known. Threshold and contour prescriptions remain essential.

The actual single-cap current cancellation requires the *complete* cap arcs, extending through all three tails. The stable differential is real on the boundary and a residue r dξ/ξ has purely imaginary integral around the removed semicircle (real r); the real part of the full cap integral is only the regular O(e^−2πR0) remainder. This is not a statement about each individual boundary segment. The authors' newly added partition condition is essential: if the cap arcs move with another puncture, their would-be unweighted zero need not hold. Keeping the curtain at a fixed cap radius and assigning near-cap translating clusters to enlarged no-long-centre cells is the correct sufficient partition. Its existence with actual marked chiral forms/contact partners remains unproved.

Between separated cap variables each one-variable variation of the graph exponent is O(|z|R0) and the nonseparable mixed variation, directly from the quadratic cycle correction, is O(|z| R0²||Y⁻¹||). Subtracting both singleton integrals gives the exact form of bound with two separate first variations or one mixed variation. Including the two absolute current volumes O(R0²) yields the stated O(R0^4)(|z|²+|z| ||Y⁻¹||). The local pair signed factor is O(|z|). The joint mixed cap term therefore really is of order |z|² before integrating moduli; it cannot simply be declared cubic or zero. The document correctly retains its integrable contribution to the physical Taylor comparison.

For comparable shapes, ∫ λ^−2 R0^4 λ^(C|z|) min(λ,4/(S t_e c_e)) dλ produces the O(|z|³ log^5) remainder after the two first variations, for fixed generic S∼|z|. With |z| ||Y⁻¹|| and ||Y⁻¹||=O(1/λ), the other joint contribution divided by z² is absolutely integrable. The [1,3] cap graph-centre exponent is exactly 1 (channel momentum p²=0), so that pattern correctly uses the no-free-centre R0^4 bound and does not invent exponential damping.

With polynomially disparate lengths, write t1=λ−β,t2=(1−v)β,t3=vβ, v≤1/2, t1 largest. The volume Jacobian is β and D=t1β+β²v(1−v)≈λβ. Direct inverse gives

    t1 c1=t1β/D,
    t2 c2=t2(t1+t3)/D,
    t3 c3=t3(t1+t2)/D.

Consequently the first two ratios have positive uniform lower bounds, the third is bounded below by constant times v. In particular the exact elementary average of the shortest-edge centre bound (absorbing fixed constants into S) is, for Sβ≥4,

    ∫_0^(1/2) min(vβ,1/(S v)) dv = [1+log(Sβ/4)]/(2S);

for Sβ≤4 it equals β/8. This independently checks the stated splitting and logarithmic powers. The joint cap integral is bounded by λ^−1 λ^(C|z|)R0^4 ∫_(λ^δ)^λ β^−2 dβ, integrable for C|z|<δ. The cubic bound uses the extra β^−1 at most as logλ; above λ~1/S the additional log(Sλ) integrates against λ^−2+small exponent. This gives O(z³ log^6) as written. At subpolynomial scales, no such uniform δ domination follows, so a genuinely compact or slowly growing short strip remains a distinct forest problem.

These are valid sufficient bounds for the matched scalar chiral collar and exact graph exponent. They are not a derivation of the full chiral/ghost cap decomposition or interacting hard-source measure.

## 3. Fixed-cap DtN and exact source comparison (WORLD-SHEET-UNIFORM)

Independently integrate the 1D harmonic equation u''=k²u with two endpoint values. The integrated energy is [u* u′]_0^L, giving k coth(kL)(|a|²+|b|²)−2 k csch(kL)Re(a*b). Reversal of y maps ψ_n to (−1)^nψ_n; the zero mode and both diagonal terms are invariant. Thus 2|a b|≤|a|²+|b|² gives the exact ε=sech(k_min L_min) relative form bound for both signs, independent of the caps' off-diagonal couplings. Since the actual cap DtN terms are PSD, they need no separate mixed-entry estimates. Schur minimization preserves the multiplicative inequalities because the latter apply to *every* high-mode completion for each fixed low-mode endpoint. Passing to the energy Hilbert completion modulo global constants, E_0^−1/2 E_± E_0^−1/2=1+H_±, ||H||≤ε. The ordinary resolvent identity immediately gives the stated 2ε/(1−ε)^2 cross-covariance bound. This is a true infinite-mode quadratic form argument, not a claim that the finite test matrix is a D3 cap.

The largest-gap seam relabeling passes: with at most four points the largest empty longitudinal interval is at least L/5; its midpoint is at least L/10 from every insertion. Reflection of the second half is an involution of discrete side choices at fixed longitudinal coordinates. It does not remove any placement-order chamber; no artificial derivative of the seam is needed for the *ordinary* scalar insertion integral. The seam may not automatically be moved inside ghost exact-form boundary integrals, which is why the comparison must be restricted to the specified chiral lift.

The direct stripped Green mode satisfies

    g_n(x,x′) = [exp(−k|x−x′|)/(2k)]
                [(1−exp(−2k x_<))(1−exp(−2k(L−x_>)))/(1−exp(−2kL))].

For a pair crossing the largest gap, its difference after one reflection is bounded by C exp(−k L/5)/k. Same-side pairs keep exactly their original Dirichlet kernel, including collision logarithms. Far-port source transfer likewise gives O(exp(−kL/5)) per mode, squared trace-dual norm ≤C sum exp(−2kL/5)/k. The point-source norm may grow like sqrt(L_max) from the low-port resistance, with near-cut high norms ≤C sqrt(1+|log d|). These assumptions require fixed compact caps and a correct source chart. Combining the relative bound and transfer error yields the stated polynomial L_max factor times exponential in L_min, with integrable near-cut logarithms. There is *no* ratio-independent absolute convergence just from the ratio-independent relative operator bound.

For period comparison, the same qualification made in REVIEW-HOSTILE applies: local trinion constants from unit-related coordinate germs and the analytic small-q remainder in Hu–Norton can be compared only with the actual compatible homology basis and stubs. In particular the phase of a real plumbing sign affects the real period log, not its imaginary constant. Playle–Sciuto's Schottky log monomials and local residue primitives verify the shared canonical constants on this theta graph. Cauchy estimates in a strictly smaller fixed plumbing polydisc bound q∂_q acting on the regular remainder; normalized differential Laurent tails are exponentially small from the *far* cap when the near-cap coordinate is kept fixed. This is a valid conditional estimate on the stable three-point charts, not a proof of the marked ghost measure's transformation.

The even n_R chamber compares a product of four boundary orientation factors; flipping each right-side current once changes sign (−1)^n_R, which is positive for even occupancy. This comparison presupposes the already calibrated relative topology sign and a common real chiral lift, not simply scalar Laplacian positivity. For T=L_max and fixed ratio, the O(T²) period-coordinate radial count, O(T⁴) insertion volume, (det Y)^−2=O(T^−4) give a polynomial prefactor. Multiplication by the exponential in the actual Green/period/form difference dominates even exp(C|p|² T) for |p|² sufficiently small. Pairwise collision logs raise integrable powers: a Hölder exponent covering at most six pairs, and also the finite number of near-cut log factors if the cuts are fixed, suffices after shrinking the momentum neighborhood. Thus analytic differentiation under this comparable even-parity integral is justified under the stated lift assumptions; unlike an isolated positive channel estimate this one admits a complex neighborhood. This does not extend to arbitrary disparate lengths because L_min could grow only logarithmically relative to T. And odd n_R does not cancel by this argument.

## 4. Odd physical disk-pair tail with arbitrarily long extra line

At the physical triple open cut the external split is odd (1+3) for two even disk valences, each with three internal rails. This classification requires the complete ordinary abelian source and its graded physical partners, not just an ungraded off-shell cap parity. Assume the completed local massless F4/F6 vertices of degree four and six. With two parallel loop momenta the Gaussian covariance is O(T^−1) for comparable base rails and the determinant gives O(T^−4). A degree-ten polynomial with m Wick contractions leaves external degree 10−2m. Selecting p10 then multiplies by at most T^m from the external exponent. Thus the radial derivative tail with three rails has O(1/R); no numerical sign or absolute normalization assumption is needed for this upper bound.

With the F6 pole resolved into two F4 vertices, a genuine nonbridge extra line has length β and nonzero flow vector v in a cycle basis chosen by contraction of the extra edge. The loop matrix is Y_theta+β vvᵀ. Both eigenvalues of Y_theta are ≥cT; in dimension two its adjugate is likewise ≥cT. Hence det(Y_theta+β vvᵀ)≥c′ T(T+β) for any β≥0. The external momentum exponent coefficients are O(T): delete the nonbridge extra line, route external momenta on a spanning tree of the remaining connected graph, and minimize the energy. In that routing the constant external offset on the extra edge is zero, so the source for the loop means is O(Tp), not O(βp); Y^−1 has norm O(T^−1). The mean shift is therefore O(p), uniformly in β. The 12-degree numerator leaves 12−2m external powers, needs m≥1 and m−1 external Gaussian Taylor factors to reach ten. The tail bound follows exactly from

    T² ⋅ T^−1 ⋅ ∫_0∞ dβ/[T²(T+β)²] = T^−2.

No assumption of β comparable to T is used. A bridge is a physical lower pole and requires subtraction, not this determinant argument. This proves the bound only for complete homogeneous massless sewn polynomial vertices, not for an unmatched inverse-propagator contact retaining wrong stubs or a noncompact coefficient in a short source. A local cap subset is not the physical full cyclic disk amplitude and cannot inherit its protected absence of a lower coefficient by assertion. The WORLD-SHEET-UNIFORM qualification is necessary and sufficient to avoid that error.

## Decision

Both original executable checks pass. I found no arithmetic error in J, the cap graph triangle, the polynomially unequal length integrals, the fixed-cap modal energy, the gap separation, or the arbitrary extra child-length tail. The independent elementary shortest-edge integration and free-boson width check enhance confidence in their normalizations and powers. The conditional physical scope is unchanged: the fixed-cap even scalar chamber is uniformly paired under the standard oriented lift, odd scalar/physical-source pieces have controlled tails only under their explicit completion hypotheses, and compact/subpolynomial/closed hard-source and marked ghost/PCO boundaries remain open. PHYSICAL-FOREST's exact longitudinal compensation is only one physically identified subset. No proof of the full D6F4 number and no additional physical counterterm.

## 31 December 2026 — late delta review: all-ratio odd massless refinement

Re-read the appended WORLD-SHEET-UNIFORM all-ratio argument. Its determinant/routing/multiplicity checks pass. For ordered T≥t2≥t3≥R and U=t2+t3, detY≥TU and TrY≤6T imply λ_min≥U/6. Routing net external momentum between end disks on the shortest rail obviously costs O(U p²). An explicit Cauchy–Schwarz on the weighted projection of that chosen external-edge vector onto the two-loop cycle span gives the shift means O(p), uniformly in T/U. The local p10 bound is then

    ∫_(t2≥t3≥R) dt2 dt3 /(t2 U²)
    ≤ ∫_(2R)^∞ U^−2 dU ∫_(1/2)^1 dv/v = log(2)/(2R)

for one ordered wedge. The unrestricted sum has a fixed finite permutation factor.

Splitting a degree-six disk into two quartic disks with an extra nonbridge edge β means one child has one original rail s and the other has two a,b; conservation forces the same free cycle flow on β,s up to sign. Thus the loop determinant truly equals ab+(s+β)(a+b). The external offsets are not in series in general, so the spanning-tree routing argument is important: if c=s+β is largest and min(s,β)≤U=a+b, use that shorter child edge and one of a,b. If c is not largest, the two edges s,β form a spanning tree of all three vertices, with total length c≤U. Both choices give cost O(U p²). At fixed c the s integration has length ≤2U in the first case (two intervals near 0,c), ≤U in the second. The Jacobian dβ ds=dc ds, and the allowed multiplicity correctly compensates the U^−1 numerator Taylor bound of three degree-four vertices. This proves the nondangerous bound without a hidden length-ratio restriction.

In the genuinely dangerous region β,s>a+b, the two-rail a,b loop is the physical lower annulus subgraph. Completing its Gaussian square gives hard width a+b=U, soft width c+ab/U≥c. At fixed hard lengths the representative's hard p8 Taylor coefficient has the stated U^−2 bound. Provided the *matched* lower source begins at p8 with appropriate uniform residual control and all EOM terms transported, integrating the hard coefficient over a,b gives at most log(c/R), and the long degree-twelve numerator gives 1/c in the p10 derivative. The claimed upper tail ∫_R∞ c^−2(1+log(c/R)) dc=2/R is exact.

Additional qualification: knowing just the leading local p8 Taylor coefficient is not a bound on the entire matched hard source before integrating the remaining long loop. Higher hard orders p^(8+2j) can feed the p10 external Taylor coefficient through that loop's contractions. For a fixed homogeneous higher hard term in the same leading polynomial Gaussian class, its extra U^j is paired with c^−j in the long-loop power counting; U/c<1/2 here, so there is no enhancement for each such term. To sum or replace a full hard amplitude, require an actual uniform remainder/complete exact source transport, not an unsupported series interchange. This fits the addendum's expressly conditional claim and D377's earlier warning that protected full amplitudes are not proof of vanishing coefficients in a truncated hard subregion. I informed its author of this refinement. No arithmetic failure in the all-ratio estimates or extra unconditional physical inference.
