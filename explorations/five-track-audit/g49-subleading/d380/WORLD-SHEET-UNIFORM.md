# D380 — uniform scalar strip sewing in the comparable open theta chamber

31 December 2026 · OpenAI Dot. **Exact relative Dirichlet-to-Neumann/covariance estimate on fixed-cap open plumbing, including arbitrary ratios of strip lengths; uniformly analytic paired finite-momentum contribution in the comparable long-strip chamber (even insertion parity), and an explicit all-child-length bound for the remaining local physical massless disk pair.** This narrows the global matching gap of D376 MATCHING and D377 UNIFORM; it does not resolve the whole compactified real cycle or the D379 enhanced instanton problem.

Inputs: D376 PLANAR/MATCHING/PERIOD-CONE (actual four-vertex chiral tensor and compact common Taylor pairing); D377 MEASURE (D3 determinant from physical open prescription/T-duality and topology weights) and UNIFORM (matched lower-source requirements). Primary sources: Berkovits–Mafra [hep-th/0607187](https://arxiv.org/pdf/hep-th/0607187) §3.2 (the unique four-open d-zero-mode saturation); Tourkine [1901.02432](https://arxiv.org/pdf/1901.02432) (4.1–3), scalar Koba–Nielsen factor and Y_S; Playle–Sciuto [1709.10117](https://arxiv.org/pdf/1709.10117) §§2–3, 5 on fixed local open-strip sewing; Hu–Norton [1706.05366](https://arxiv.org/pdf/1706.05366) Theorem 3.3, Proposition 3.4, Theorem 4.2 and Corollary 4.6 on simultaneous plumbing and Abelian differential/period estimates (original source consulted). No modular target is used.

## 1. Actual conformal open strip: relative quadratic-form inequality

Consider the neighborhood of the fully open theta degeneration: two fixed three-puncture disk caps connected by three open strips of lengths L_e and fixed conformal width W. The caps terminate at fixed local-coordinate cuts, so their scalar Dirichlet-to-Neumann (DtN) quadratic forms are finite-energy nonnegative forms. For the real double the two ribbon rotations at the second cap give the two real topologies. Identify the two abstract cap geometries by reflection of the second cap, together with the same port labels. Each strip then has either the original transverse coordinate at both ends or a reflected transverse coordinate at one end. The fixed-cap assumption matters: the estimate concerns this open plumbing chart, not a claim that arbitrary additional lower-component nodal degeneration lies in a compact family of caps.

Use the physical free Neumann scalar, with action ∫|dX|²/(4πα′). Suppress this common positive action prefactor. For the transverse Neumann eigenfunctions on [0,W],

    ψ_0 = W^−1/2,
    ψ_n = (2/W)^1/2 cos(nπy/W),  k_n=nπ/W (n≥1),

the harmonic extension of endpoint coefficients a_n,b_n is

    u_n(x)=a_n sinh(k_n(L−x))/sinh(k_nL)
           +b_n sinh(k_nx)/sinh(k_nL).

For n=0 replace this by linear interpolation. The actual strip energy of these traces is the sum of |a_0−b_0|²/L and, for n≥1,

    E_n^+ = k_n coth(k_nL)(|a_n|²+|b_n|²)
             − 2 k_n csch(k_nL) Re(a_n* b_n).

This follows by integrating the harmonic energy by parts, using its exact boundary normal derivatives. Transverse reflection y→W−y multiplies ψ_n by (−1)^n and fixes ψ_0. Thus the two identifications differ only by the corresponding signs of the off-diagonal high-mode terms. There is no change of the zero-mode energy, and no phase in the diagonal term. This is an exact scalar result at finite lengths, not a spectral estimate postulated from the low-energy SYM theory.

Define E_0 to be the sum of both actual cap DtN quadratic forms, all the exact constant-mode strip energies, and the diagonal high-mode strip energies k_n coth(k_nL)(|a_n|²+|b_n|²). It is positive semidefinite with a common constant null direction (modulo the usual connected-domain constant). The caps may mix low and high trace modes arbitrarily. Each signed transmission term obeys

    |2 k_n csch(k_nL) Re(a_n* b_n)|
      ≤ sech(k_nL) k_n coth(k_nL)(|a_n|²+|b_n|²).

With ε=sech(π L_min/W), both full quadratic forms therefore satisfy

    (1−ε) E_0 ≤ E_± ≤ (1+ε) E_0.                    (1)

The crucial point is that E_0 contains the cap energies as **positive full forms**, not their individual mixed entries. No bound on an off-diagonal cap entry is required for (1), and it is independent of L_max/L_min. Minimize over all high modes for any fixed low trace: the same multiplicative bounds hold for the two minimized low-mode Schur complements. In particular no absolute inverse bound on a very small low-mode eigenvalue is needed to transport this statement.

Work on the quotient by constants, or fix a reference trace to remove the null direction. Denote the operators of the forms by A_±, A_0. The form inequalities mean that in the A_0 energy completion, A_± are represented by I+H_± with ||H_±||≤ε. The resolvent identity gives

    ||(I+H_+)^−1−(I+H_−)^−1|| ≤ 2ε/(1−ε)^2.

Equivalently, for neutral finite-energy dual loads J,K on the trace space,

    |J(A_+^−1−A_−^−1)K| ≤ 2ε/(1−ε)^2
             · ||J||_(A_0^−1) ||K||_(A_0^−1).                  (2)

This is a relative covariance bound on the true infinitely many transverse modes. It remains valid for caps with arbitrary positive DtN form, even if their own eigenvalues become small. However the bounds on **point-source loads relative to that norm** below require the caps to lie in a fixed compact family; (1) by itself does not provide those additional bounds. Finite-dimensional tests include positive caps genuinely mixing low and high modes with L_max/L_min=250,000; the relative inequalities persist despite the small collective low-mode eigenvalue.

## 2. Insertion points: exact largest-empty-gap comparison and Green function

The naive instruction "flip strip sides at its midpoint" fails if an oscillator-correlated pair of insertions straddles that artificial seam: their local correlation need not be exponentially small. Avoid this issue as follows. On each strip list the longitudinal coordinates of all its insertions, plus 0,L. There are at most four insertions per strip in the problem. Choose the center of the largest empty gap as the artificial seam. The gap g satisfies g≥L/5, all insertions are at least L/10 from this seam, and any pair separated by this seam is longitudinally separated by g. The choice depends only on longitudinal coordinates, not on transverse side, and the map that flips side for every insertion past the seam is an involutive measure-preserving relabeling of the discrete boundary-side assignments at those coordinates. Ties may be fixed arbitrarily; they have measure zero and do not create a derivative of a seam in the ordinary integrated four-vertex correlator. Cap points are reflected together with their cap.

For given terminal trace data, a source at x to the left of the seam has unchanged near-cap high-mode load under this map, and its changed far-cap high-mode load contains only terms odd under reflection. The distance to the far cap is at least L/5. For each n the exact transfer factor satisfies

    sinh(k_n(L−x))/sinh(k_n L)
       ≤ e^(−k_n x)/(1−e^(−2k_nL)).

The analogous estimate holds for right-port transfer. The difference of source loads at the far cap has squared dual high-strip energy norm at most

    C Σ_(n≥1) e^(−2k_n L/5)/k_n
       = O(e^(−2π L/(5W)))                         (3)

for fixed L_min≥L_0>0, since the high diagonal energies are bounded below by k_n. Neutrality or the reference-trace quotient is needed only for the common low-mode part, not for this difference.

The direct within-strip scalar inverse with zero endpoint traces and Neumann side walls has, at n≥1,

    g_n(x,x′)=sinh(k_n x_<) sinh(k_n(L−x_>))/(k_n sinh(k_n L))
             ≤ e^(−k_n |x−x′|)/(2 k_n(1−e^(−2k_nL))).

The zero mode is invariant under reflection. For both insertions on the same side of our auxiliary seam the high-mode product ψ_n(y)ψ_n(y′) is unchanged (both signs flip or neither does). For a split pair the difference is bounded by twice the product with g_n, which by the gap property has a summed exponential bound O(e^(−π L/(5W))). For cap-cap direct inverse contributions, reflect both points inside the fixed cap; the local Dirichlet scalar kernel is exactly unchanged. Cross-piece direct inverses are zero in the cut representation. Consequently all local logarithmic collision singularities are **retained**, rather than approximated by a uniform oscillator bound that fails at collision. This is important for exponentiation in a finite-momentum amplitude.

For completeness, the exact Gaussian decomposition being used is X=X_D+h(u), with X_D vanishing on the cut ends and h(u) the harmonic extension of trace data. Orthogonality follows by integration by parts. Neutral point-source covariance is thus the sum of the local cut-Dirichlet Green terms just treated and the trace-load covariance J(A^−1)K. For smooth neutral sources this is exact; common coincident-point log subtractions extend it to the Koba–Nielsen factor. On a fixed compact cap family, cap trace averages at different ports satisfy a Poincaré/trace estimate |avg_i−avg_j|²≤C E_cap; on a strip the analogous zero-mode estimate has a factor L. A neutral combination of point evaluations can therefore be bounded by differences along a finite graph path of such averages, giving a low-mode dual norm ≤C sqrt(1+L_max). For the high-mode part of an insertion a fixed distance δ from a terminal cut the dual norm is bounded by C_δ since Σ e^(−2k_n δ)/k_n converges. Cap harmonic point-evaluation differences away from the cuts obey the same bound by the local elliptic estimate, using boundary reflection at physical NN arcs. Near an auxiliary terminal cut the bound has at most sqrt(1+|log d|), from that displayed series with d the distance to the cut. One may include this integrable factor or move the auxiliary cut within a fixed bounded conformal collar to stay a fixed distance from the at most four insertion coordinates; this moves no physical sewing interface and leaves a compact family of caps. It is not necessary to move a physical propagator cutoff in doing so.

Under these fixed-cap point-load hypotheses, (2) and (3), applied to differences of the paired loads as well as to their common parts, give

    |δ Green( J,K )| ≤ C (1+L_max) e^(−c L_min)                  (4)

for neutral point-load combinations of bounded coefficients (with integrable terminal-distance log factors if the auxiliary cuts are fixed). More explicitly the terms in (4) are bounded by C ε N_J N_K + C δ_J N_K + C δ_K N_J + C δ_J δ_K, where N are the common A_0-dual norms and δ_J,δ_K satisfy (3) after square root. This shows precisely where L_max can enter; there is **no uniform absolute Green bound independent of L_max** implied by the relative form estimate. For configurations with a cap itself degenerating the constant C in (4) has not been controlled. In particular the result does not claim that a thin closed neck inside a cap is uniformly harmless.

For the physical Koba–Nielsen exponent the four external momenta are conserved. Its quadratic covariance is a neutral combination, and the on-shell k_i²=0 removes scalar self-contraction terms. Thus the above comparison applies directly in each fixed smooth chart; there is no need to invent an independent harmonic zero-mode Green subtraction.

## 3. Period density and insertion forms in this plumbing region

The actual two-loop pure-spinor four-open tensor has precisely the unique d-saturation and holomorphic differential structure of D377, Y_S linear in each of the four boundary differential insertions. No new oscillator determinant from the other fields is to be multiplied onto the scalar measure; D377 gives (det Y)^−2 including the compact T-duality normalization, conditional on the published ordinary open formula. Here it is important to compare that density at the actual, not graph-approximated, period matrices.

The doubled nodal curve at the open theta corner consists of two three-point spheres. The strip lengths give simultaneous plumbing parameters |q_e|=exp(−π L_e/W) up to common fixed local-coordinate scale choices. Reversing the second cap's ribbon rotation can be represented by the real sign changes of the sewing coordinates and an integral homology marking change; the stable complex curve and local-coordinate magnitudes are the same. Hu–Norton Corollary 4.6 gives the log-period matrix term from the intersections N_eh N_ek, the constant from the stable differential paths (fixed three-point spheres with fixed local coordinates), and a holomorphic remainder of order O(max |q_e|). The sign changes of q_e affect the real period shift in the log, but not its imaginary part; the imaginary stable constant is likewise the same when the cap-reflection coordinates are identified. In the anti-invariant open-adapted basis the actual imaginary matrices therefore agree to O(max |q_e|), with common leading graph matrix, not merely the latter. The holomorphic remainder and its L derivatives are of this same exponential order, by Cauchy estimates in the common small plumbing polydisc (a derivative w.r.t. L includes a q_e factor). The ordinary period Jacobian is invertible in this region: its leading log-period coefficients are precisely the three independent theta edge quadratic forms. Thus its difference in the two signed charts is also exponentially small.

The same jump construction (Hu–Norton Proposition 3.4 and its convergence bound) gives normalized differentials with stable simple-pole residues in the strip coordinates, plus uniformly convergent regular tails. Locally on a strip the differential has Laurent form

    ω = r_e dz/z + Σ a_n(q) z^(n−1)dz + Σ b_n(q) q_e^n z^(−n−1)dz

with bounded regular coefficients in fixed cap charts (the exact radius constants may be absorbed into the fixed plumbing stubs). In the cylinder-coordinate frame dz/z the opposite-cap tail is exponentially small in distance to that cap. Behind our largest-gap seam it is at least L/5 away. The near-cap stable part and the cap's own regular terms are the same after its local reflection (the holomorphic differential transforms as −barω under real reflection in the anti-invariant basis, agreeing on the imaginary boundary restrictions). The remaining coefficients differ by O(max |q_e|) under the signed q deformation. Thus the pulled-back boundary coefficient functions in local cylinder/cap frames are uniformly bounded, and their difference is O(exp(−c L_min)) after this local identification. This argument is only for the fixed all-open plumbing neighborhood with stable local caps; it would be invalid to use a fixed compact-family Cauchy constant on a cap approaching a further nodal degeneration.

The comparison of D376's identical imaginary-period cutoff with the common physical plumbing lengths here is consequently harmless at the comparable all-open end: the shift of period coordinates and their Jacobians is exponentially small. This does not justify a global change of variables in thinner corners crossing an unrelated degeneration chart.

## 4. Finite-momentum paired even-parity chamber

The orientation of an integrated boundary differential is reversed when its local side is reflected; each label occurs once in Y_S. With the D376 relative topology sign from ordered cuts, reflecting the second cap and the far side of all three auxiliary seams multiplies the insertion measure/tensor comparison by (−1)^(n_R), where n_R counts the external insertions to the right of those seams or on the second cap. This is the same side convention as the leading ribbon comparison. The local reflection itself preserves the scalar covariance comparison above. We compare the two signed topologies at fixed longitudinal positions and then sum all side assignments, not a single arbitrary oriented ordering.

When n_R is even, the opposite topology weights make the leading contributions cancel, and the difference is bounded by the exponential estimates on period density, forms and scalar Green function in (4). Define the comparable open chamber by L_min≥R and L_max≤κ L_min with fixed κ. Write T=L_max. Both actual period eigenvalues grow proportionally to T. The three-modulus radial volume is O(T² dT), the total four insertion-coordinate volume O(T⁴), and (det Y)^−2=O(T^−4). The scalar covariance of a fixed neutral four-point source is O(T) apart from the retained local collision logs. For sufficiently small complex external momenta, away from collision this bounds the KN exponential by exp(C|p|² T); the difference inherits a factor (1+T)^r exp(−c T) for a fixed r. The local collision factors are of the form d_ij^(−C'|p|²); choose the momentum neighborhood small enough that the product over at most six pairs is integrable (a Hölder bound suffices, including simultaneous collisions). No artificial cutoff through a colliding puncture is needed because the singularities are identical under the local map.

There is therefore a summable majorant of the form

    C |p|^6 (1+T)^m exp(−c T + C|p|² T) dT                       (5)

for this **paired even-insertion-parity chamber**, with its actual compact measure in the stated standard four-open chiral lift. Here |p|^6 is the common K Y_S momentum order, and m is fixed independent of T. Choose a small momentum neighborhood so C|p|²<c/2. All fixed-order analytic derivatives are dominated as well. In this region taking the p10 Taylor coefficient under the paired integral is justified, and no finite endpoint term can originate from the neglected massive transmissions, changes of insertion measures or exact compact-period Jacobian. This is stronger than equality of leading tropical Green functions: the massive and normalized-measure errors have been controlled on the actual scalar conformal plumbing, including arbitrary placements of four labels relative to an auxiliary strip seam.

It is **not** a proof that the same leading cancellation works with n_R odd. Reflection of one core changes the insertion measure sign then, so the relative topology weights instead add. Also (5) is not an absolute estimate for configurations with L_max/L_min unbounded; the explicit (4) exposes the remaining growth. Even within the fixed-cap plumbing region, if L_min is only O(log L_max), an exponential in L_min cannot bound exp(C|p|² L_max) uniformly. Thus we do not interchange the full finite-momentum continuation with the modulus integration in such a disparate region.

## 5. Odd chamber: quantitative massless disk-pair forest, including arbitrary extra child length

At a physical open cut through all three long rails the two end components are disks with three internal cut states each. The ordinary Abelian open disk has orientation-reversal parity (odd total photon/gauge insertions cancel; with fermions use fixed graded external-state order and its supersymmetric completion). With four external photons split across the two end disks, the possible nonzero even-valence pair therefore has external split 1+3 or 3+1: a four-open and a six-open disk, each including its three cut states. Their first massless local vertices are F^4 and F^6 with degree four and six in bosonic momenta, and the six-open disk also has its two-F^4 massless tree pole. The lower four-open disk and its protected absence of D²F^4 were actually checked from the SWY tree amplitude in D376. The assertion here concerns the complete physical disk source in the massless sewn representative, not a single off-shell term whose EOM or fermion/source contacts have been left behind.

One can now check the ultraviolet-in-proper-time tail for this representative without assuming that an extra pole inside the six-point end disk is comparable to the three rail lengths.

**Local pair.** On comparable rail lengths t_i∼T with all t_i≥R, the theta loop matrix has both eigenvalues ≥cT. Consider any homogeneous polynomial degree-ten product of local F^4/F^6 bosonic vertices. After the loop Gaussian, a term with m contractions has external degree 10−2m and is bounded by C T^−m times a degree-(10−2m) external polynomial; the mean loop momenta induced by external momenta stay O(p). The external-momentum Gaussian exponent is homogeneous quadratic with coefficients bounded by CT (route external momenta along a fixed spanning tree, then minimize the quadratic edge energy over loop momenta). At p10 the m-th Taylor term from this exponent contributes at most T^m. The contraction and exponent powers cancel. The integrated tail therefore satisfies

    ∫_(T≥R) T² dT · T^−4 · O(1) = O(1/R).

The estimate is for every such local polynomial numerator separately, not just a chosen channel.

**Six-point tree pole.** Resolve the six-open disk into two leading F^4 vertices joined by one massless internal edge of proper length β. The whole graph has three quartic vertices and four propagators. If the extra edge is a bridge carrying only an external momentum, the one-particle-reducible leg/pole contribution is excluded by the canonical lower-source subtraction (not by this estimate). Otherwise the extra edge carries a nonzero integral loop-flow vector v, and the actual two-loop Gaussian matrix is a positive update

    Y(T,β) = Y_theta + β vv^T.

In the comparable chamber, det Y≥c T² and adj(Y_theta)≥cT I. By the matrix determinant lemma det Y ≥c′ T(T+β). The extra edge is not a bridge, so the external momenta can be routed around it in the remaining graph; minimizing the quadratic edge energy then bounds the momentum exponent coefficients by CT **independently of β**. In the Gaussian mean shifted loop momenta the possibly large β does not invalidate the O(p) bound: choose that routing with zero external offset on the extra edge, then Y^−1 times the remaining O(Tp) source is O(p). The Gaussian covariance remains ≤C/T. A degree-twelve polynomial numerator from the three F^4 vertices has per-term p10 coefficient bounded by C/T: m contractions leave external degree 12−2m, so m≥1 and the needed Taylor power is m−1, giving T^−m T^(m−1)=T^−1. Therefore, without any assumption about β/T,

    ∫_0^∞ dβ (det Y)^−2 ≤ C ∫_0^∞ dβ/[T²(T+β)²] = C/T³,

    |degree-ten tail| ≤ C ∫_(T≥R) T² dT · T^−3 · T^−1 = C/R.    (6)

This remains true if the extra line is much longer than all three comparable rails. It covers the possible massless tree pole of the leading six-open disk source, as well as the local F^6 part. It uses homogeneous local sewn numerators: cancellations of inverse-propagator terms with inherited stubs must be treated in the same common chart, as D377 UNIFORM demonstrates.

The remaining qualification is fundamental: the largest-gap coordinate relabeling used in the scalar comparison is a comparison of insertion integrals, not itself a proof of a *physical* signed BV forest of lower disks. A restricted end-cap subregion can have a nonzero lower Taylor term even when the **full** cyclic disk source has the protected cancellation. To invoke (6) for every odd-parity insertion region requires the exact physical decomposition into completed lower disks and their compensating contact/short-propagator cells with the same cutoff. We have not proved this global marked source identity from the real pure-spinor integrand. The scalar comparison of §4 is unconditional within the standard lifted integrand and stated fixed-plumbing comparable chamber; the use of (6) for all residual odd-chamber contributions is conditional on that source-completion step.

## 6. Disparate and other degeneration boundaries still open

The operator estimate (1–2) itself contains no strip-ratio restriction and is stable under eliminating the high modes. The source comparison (4) and normalized differential period remainder can even be useful in a wedge L_min≥C_0 log(2+L_max): for sufficiently large C_0 the exponentially small errors beat any specified fixed polynomial Taylor weight, including the p10 Koba–Nielsen coefficient. But they do not give the same analytic neighborhood as (5), since exp(C|p|² L_max) can dominate polynomial decay there. If only one or two rails are very long, the cap/local-source completion must combine the relevant surfaces rather than simply treating short rails as exponentially suppressed. Nor does the fixed open-plumbing comparison rule out additional mixed open/closed collars or a cap degenerating in its own right. D377's genuine primitive mixed-loop bound and EOM covariance transport continue to be needed there; the present argument does not repeat them.

Reproduce with check_worldsheet_uniform.py: exact strip modal source/Green bounds, relative energy/inverse and Schur estimates for deliberately coupled positive test caps with extremely disparate strip lengths, exact θ determinant rank-one update and arbitrary child-line β integration, and degree-ten Gaussian numerator powers. The matrix tests are independent checks of the analytic scalar inequalities, not a computation of arbitrary physical cap DtN forms. The new result is a uniform massive/measure comparison and analytic paired-even comparable chamber, with explicit massless odd-representative tail. The full physical D⁶F⁴ coefficient remains a candidate pending the remaining source completion and non-comparable/closed matching. No specialist validation.

## Addendum: exact all-ratio refinement for the odd massless graph

The local F^4–F^6 end-disk graph actually admits a stronger bound than §5. With ordered core lengths t1=T≥t2≥t3≥R and U=t2+t3, the theta determinant is D=T U+t2 t3. Its loop matrix has smallest eigenvalue ≥D/TrY≥U/6, since TrY≤6T. Route the net external momentum transfer between the two end disks along the shortest rail only; its Schwinger cost is ≤C t3 |p|² ≤C U|p|². The projected (minimized) external-momentum Gaussian coefficient is bounded by this cost. The shifted loop-momentum means are also O(p): Cauchy–Schwarz of the Gaussian projection bounds each component by the square root of its loop covariance times the square root of the external routing cost, i.e. C sqrt(U^−1 U)|p|. Thus every numerator contraction contributes at worst U^−1 and the p10 exponent derivatives compensate just as in §5, **without** a comparable-length hypothesis. The determinant obeys D≥T U, hence for a fixed ordering the positive upper bound is

    ∫_(t2≥t3≥R) dt2 dt3 ∫_(T≥t2) dT (T U)^−2
      = ∫ dt2 dt3 [t2 U²]^−1
      ≤ C ∫_(U≥2R) U dU / U³ = O(1/R).

There is no logarithmic loss from the projective corner. This controls the local odd sewn massless representative at all ratios.

For the pole inside the six-point end disk, split that disk into two four-open disks joined by β. A nonbridge split has one child A incident to exactly one of the three original rails s, and the other child B incident to the remaining two rails a,b, which run in parallel to the opposite end disk C. The edge β joins A to B. If all three core rails are incident to one child the new edge is an external-only bridge, excluded by the leg/pole prescription. The graph quadratic form for a nonbridge split combines β+s into a series rail c. Its determinant is exactly
    
    D = ab + (s+β)(a+b) = ab+c(a+b).

Let T,U be largest and sum of smaller of (a,b,c). Then D≥T U, Cov≤C/U. A spanning-tree routing for external legs at A,B,C uses the two shortest edges among β,s,min(a,b), giving a cost bounded by their sum times C|p|².

Divide into two regions:

* **Nondangerous:** min(β,s)≤a+b, or c is not the largest of (a,b,c). In either case the routing cost ≤C U|p|²: if c is largest one can use min(s,β) and min(a,b); otherwise β+s=c≤U and choose those two. Gaussian shifted means are again O(p) by projection Cauchy. At p10 a degree-twelve numerator thus gives U^−1. At fixed a,b,c the integral over s (β=c−s,s≥R) has interval length at most 2U: if c is largest, min(β,s)≤a+b=U restricts s to two end intervals of lengths ≤U each; otherwise c≤U. This multiplicity cancels U^−1. We are left with at worst the exact local theta integral detY^−2 over (a,b,c)≥R just bounded by O(1/R). Consequently this entire region of the extra pole needs no comparable-length assumption.

* **Dangerous:** c is largest and both β,s≫a+b. Here A is an isolated quartic connected by two long propagators to a short two-parallel-open-line one-loop four-point subgraph B,C. The effective exponent cost can be proportional to min(β,s), not U. This is precisely the known necessary lower-annulus source matching. To quantify the condition, complete the hard loop square in the two-short-line Gaussian, whose inverse width is a+b and whose effective contribution to the long width is ab/(a+b). The long width is c+ab/(a+b)≥c. If the completed physical short subgraph has its local p4 and p6 pieces removed (the nonrenormalized F4 and absent D²F4 inputs) and associated off-shell EOM companions matched, its residual begins at p8. In the leading F4×F4 representative the corresponding hard-loop Taylor moments are bounded by C(a+b)^−2: a numerator contraction costs (a+b)^−1 and its matching exponential derivative supplies the same power, while the uncontracted hard Gaussian is (a+b)^−2. Integration of those short coefficients over a,b≥R, a+b≤C c is at most C log(c/R), since the cross-section at a+b=u is ≤u. The external quadratic exponent for the long bubble is O(c p²), and the remaining product of that p8 source and local F4 is degree twelve. The long loop p10 coefficient then has the extra c^−1 as in §5. With ds dβ width ≤c dc and the long Gaussian c^−2, the integrated matched dangerous contribution is bounded by

      C ∫_(c≥R) dc c^−2 [1+log(c/R)] = O(1/R).

  This last bound assumes that the hard-loop Taylor coefficients entering the matched graph are indeed the **complete** protected lower annulus and all EOM transports. It does not claim the truncated hard subregion itself has those zeros. If an off-shell p4 or p6 term is incorrectly retained, the power estimate fails, in agreement with D377 UNIFORM's explicit stub artifact. The estimate specifies exactly which disparity is dangerous and how the physical lower-subvertex cancellation cures it.

Thus the massless odd end-disk pair and its pole have an all-ratio bound under the appropriate actual matched-source conditions. Only the indicated short parallel bubble requires the already identified annulus completion. This does not extend the massive point-insertion comparison to the disparate finite-momentum chamber (whose limit still needs the global physical decomposition), but avoids an additional unquantified massless all-ratio assumption for this particular sewn graph.
