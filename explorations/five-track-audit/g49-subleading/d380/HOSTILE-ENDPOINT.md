# D380 — canonical period cutoffs and an escaping finite-momentum endpoint

31 December 2026 · Independent Dot hostile test. This addresses whether D376's exact compact-mode paired Taylor integral gives the physical ordinary Euler −1 coefficient of K stu, not the enhanced instanton work. No specialist review. The canonical plumbing result is an actual geometric result; the escaping Laplace family below is a countermodel to a proposed inference, **not an actual string amplitude**.

## 1. Primary period geometry eliminates a rigid radial shift in the deep theta cone

D376 PERIOD-CONE and MATCHING compute the positive paired Taylor density on the period cone in a common ordered period cutoff. D377 CROSSCHECK exposes a separate finite canceled-propagator contact if that covariance partition is not matched. Here the question is whether converting period cutoffs to actual open plumbing lengths could itself produce another finite constant.

The actual open pants plumbing of Playle–Sciuto, [arXiv:1709.10117](https://arxiv.org/pdf/1709.10117), §2 (2.3, 2.8–10), uses the cyclic Möbius chart and transition zw=−p, with p positive. Their Appendix A.2 (A.30–36) computes off-diagonal logs of unit-coefficient pinching monomials (with possible phase), and diagonal log multipliers equal to the sum of log p along the associated loop. These are stronger than just the leading large logarithm: no finite real log amplitude occurs in those canonical coordinates. To ensure the bound covers unequal rates of degeneration, use Hu–Norton, [arXiv:1706.05366](https://arxiv.org/pdf/1706.05366), Corollary 4.6 (4.11), the multi-node variational period expansion with regular remainder O(|p|), where |p| is the maximum norm. The theorem is on the smooth double. It does not assert anything about the chiral measure, Green functions with simultaneous marked points, or ghost contact terms.

Here is a direct verification of the finite constant in the particular theta degeneration. Its stable double has two three-punctured spheres, with nodes 0,1,∞ on each sphere. Any limiting normalized regular differential on such a sphere has residues r0,r1,r∞ summing to zero. Apart from the conventional overall 1/(2πi), its primitive is

    F(z) = r0 log z + r1 log(z−1),   r∞ = −r0−r1.

The regularized real part of the primitive at each of 0,1,∞, after subtracting the corresponding residue times log absolute local coordinate, is zero. At 0 the remaining log|−1| vanishes, at 1 the remaining log|1| vanishes, and at ∞ use log(z−1)=log z+log(1−1/z). The canonical cyclic local charts differ from z, z−1, 1/z by local derivatives of modulus one. Consequently these constants are unchanged. A path through a trinion between any two necks has zero finite real log offset in the limiting period, after the residue neck logs have been removed. Reversing a trinion rotates or reverses the order of its three real punctures; the corresponding normalized coordinate choices still have unit derivative modulus. Phases can change Re Ω, not Im Ω. This gives the same zero real log offset for either theta ribbon topology and agrees with the independent Schottky monomials in Playle–Sciuto.

With compatible loop basis and sign of shared edge, physical open lengths L_i=−log(p_i)/(2π) in dimensionless units and the three period lengths t_i obey

    Y = Σ_i c_i c_i^T L_i + O(max p_i),
    (c1,c2,c3)=((1,0),(0,1),(1,1)),
    t1=Y11−Y12,  t2=Y22−Y12,  t3=Y12.

Thus |t_i−L_i| ≤ C exp(−2π min L_i), uniformly in the deep plumbing polydisk. This excludes the rigid topology-dependent shift δ which would change the individual linearly divergent radial finite part by δ times the projective integral. It is a statement about *canonical* trinion local coordinates (a fixed nonunit stub rescales p and changes the finite constant, requiring common transport). It is not a claim that the period cone globally agrees with the string-field proper lengths. Outside the all-neck-small polydisk, complementary finite cells and their marked source maps must be treated separately.

## 2. Exact shell bound: short/long shape corners do not enlarge a bounded period shift

Let D=t1t2+t2t3+t3t1, λ=Σt_i. Coarea uses d²t=dt1 dt2 at fixed λ, with no extra factor because dt1 dt2 dt3=dλ dt1 dt2. Both the raw planar density 1/D and the raw handle density supported D≥1/4, 1/D−1/(2D²)+1/(16D³), are bounded in magnitude by 1/D. The latter equals D^-1(1−1/(4D))². For C>0 and a>0, the absolute shell bound is

    J_a(R) = ∫_(Σt=R) exp(−a min t_i)/D d²t
             = O((1+log R)/R).

Proof: choose one of three edges to be the minimum x∈[0,R/3]. The others are v and R−x−v, and by exchange take v≤(R−x)/2. Then

    D = v(R−x−v)+x(R−x)
      ≥ (R−x)(v/2+x) ≥ (R/3)(v+x).

Extending the v integration down to zero gives

    J_a(R) ≤ (18/R) ∫_0^(R/3) e^(−a x)
                    log(1+R/(2x)) dx.

For R≥1, log(1+R/(2x)) ≤ log R+log(1+1/(2x)), and both weighted x integrals converge (at zero merely a log). A bounded shell displacement with magnitude ≤C exp(−a min t) therefore has vanishing integrated effect, because its thickness has this bound up to a fixed exponential factor on neighboring shells. To see the coordinate issue, parametrize the shell by a fixed shape w=t/λ. Over |λ−R|≤C, the minimum changes by at most C; the radial density is homogeneous degree zero after the Jacobian λ². Integrate the thickness against the shape measure 1/S, S=D/λ², recovering the displayed bound. There is also an exact nonlinear version for unbounded logarithmic excursions from short edges. Suppose the **actual cutoff disagreement set**, expressed in the period cone, satisfies |λ−R|≤W(x) where x=min t_i, W(x)≤C(1+|log x|^m) for 0<x≤1 (m>0), and W(x)≤C exp(−a x) for x≥1. This is an assumption on the matched charts, not an actual source theorem. Integrating v first as above gives the upper bound

    C′ ∫₀∞ dx ∫_(λ≥3x, |λ−R|≤W(x)) dλ λ^−1 log(1+λ/x).

On W≤R/2, λ is comparable to R and its interval has length at most 2W. The bound is O(log R/R) because both W and W|log x| are integrable. For sufficiently large R, W>R/2 implies x<exp(−c R^(1/m)) by the assumed logarithmic bound. The λ integral is then bounded by a constant times 1+log²((R+W)/x), since its lower limit is 3x. Set x=e^(−u): the residual integral has weight e^−u and u≥cR^(1/m); log(R+W)≤C″(1+log R+log(1+u)) so it is exponentially small in R^(1/m) up to polynomial factors. This proves the same O((1+log R)/R) bound for the exact disagreement set even when individual shifts may be much larger than R near an exponentially tiny short edge. It does not grant a global string plumbing bound: the necessary support assumption itself has to be established in the matching charts.

More generally any fixed bounded shift on a complement min t≤L gives O((1+log R)/R) by replacing the exponential by 1_(x≤L). Thus even a topology-dependent O(1) shift precisely where one neck stays short does not generate the constant from the deep simultaneous-large common power divergence. A constant that persists at nonzero-measure *balanced* shapes can generate it. Actual canonical plumbing excludes that constant in §1. This strengthens D376's radial tail estimate by narrowing the regulator ambiguity: geometry alone, with these stubs matched, is not a source of a missing finite radial constant. A finite local contact or a finite-momentum boundary layer remains distinct.

## 3. A nonuniform Laplace countermodel invisible to the compact Taylor term and lower cuts

After extracting K and a common order-p² factor z along a momentum ray, consider the scale of a **residual** radial integrand λ^-2 Φ₀(zλ)dλ. This scale is chosen because its fixed z² Taylor coefficient is degree zero in λ, precisely the radial scale of each D376 compact Taylor density. It is NOT derived from the unprojected Schwinger graph: the Gaussian gives λ^-4 and the periods λ², but the four integrated boundary differentials can supply extra positive powers of λ before abelian/forest cancellation. Those larger terms require their own finite-momentum cancellation. Even supposing the leading terms cancel, a possible residual critical density is λ^-3 Φ₁(zλ). Its z² Taylor coefficient vanishes if Φ₁ starts at x³, but its integrated contribution need not vanish as z→0.

A sharp explicit test is

    Φ(x) = e^(−x)(1−e^(−x))³
         = e^(−x)−3e^(−2x)+3e^(−3x)−e^(−4x),
    A_escape(z)/K = z ∫_L^∞ dλ λ^−3 Φ(zλ),  L>0.

This is an ordinary finite signed sum of Schwinger exponentials with positive exponents along Re z>0, no oscillatory regulator or arbitrary z-dependent hard coefficient. Multiplying by any smooth normalized shape weight supported away from simplex corners makes it a model on the actual theta cone. The four coefficients c_a have ∑ c_a a^j=0 for j=0,1,2, so every fixed-modulus Taylor coefficient through z³ of A_escape is exactly zero. In particular it leaves the compact D376 determinant moment unchanged. At nonzero z>0, however,

    A_escape(z)/K = z³ (I − ∫_0^(zL) Φ(x)/x³ dx),
    I = ∫_0^∞ Φ(x)/x³ dx
      = −1/2 ∑_(a=1)^4 c_a a² log a
      = (44 log 2−27 log 3)/2 > 0.

Two integrations by parts have no endpoint terms because Φ=O(x³) at zero and exponential at infinity. The surviving Frullani integrals converge after combining ∑c_a a²=0. The lower integral is entire in z since Φ(x)/x³ is entire with removable singularity at zero, so this expression analytically continues the full result, with no logarithmic threshold and no cut at the target order. This is a local analytic degree-three shift with origin exclusively at λ∼1/z, not an ordinary fixed Taylor coefficient. It respects crossing after adding its copies in s,t,u (analytically continue each channel before imposing s+t+u=0): the induced shift is proportional to s³+t³+u³=3stu. Individual channels need not all lie on the same positive Euclidean ray for this analytic continuation. The finite signed Laplace combination is **not** derived from actual string puncture/source diagrams, and does not satisfy the complete D377 on-shell matched EFT degree-twelve bound. It demonstrates why that bound must be proved for the full completion, not inferred from leading tropical cancellation, the compact moment, or absence of a p¹⁰ logarithm alone.

## 4. Precise next closure condition

Suppose after combining real topologies and all puncture allocations, and after subtracting actual unchanged/matched factorized lower regions, the balanced theta cone has radial density (outside K z)

    λ^−2 Φ₀(zλ,w) + λ^−3 Φ₁(zλ,w) + R(λ,z,w)

in dimensionless scale and shape w. Assume the remainder after division by z² has an integrable λ,w majorant; one sufficient class is |R|≤ C(w) λ^−3−ε G(zλ), with G(x)/x² bounded on the chosen positive ray, ε>0, and C integrable. Then its z² derivative can be integrated by dominated convergence. Assume the leading term cancels as a finite-momentum function, not just its x² coefficient. For the subleading term, subtract the actual Taylor pieces and assume the remaining signed shape-integrated Φ₁ is O(x³) near zero and its x^-3 integral is convergent at infinity. The exact extra coefficient of K z³ is

    Δ = ∫ d²w ∫_0^∞ dx Φ₁(x,w)/x³,

with all coefficient normalizations included consistently. (For a single sharp balanced-shape region this follows immediately by x=zλ; for general shape domain impose an integrable common bound.) The vanishing fixed Taylor coefficient only implies Φ₁''(0)=0 after the combined subtraction. No logarithmic threshold only constrains the coefficient of x² at the small-x endpoint. Neither enforces Δ=0, as §3 proves.

A physical exclusion of the escaping term can arise in two ways: derive pointwise Φ₁=0 from the actual U(1) sewn chiral/ghost sum, or derive Δ=0 from a nontrivial integrated identity; alternatively prove a bound on the full matched integrand that has no degree-ten λ^-3 remainder. The D377 all-soft degree-twelve condition would put the first nonzero term at least one inverse radial power further down. This requires matching the hard local source and all collapsed channels before applying degree counting; the split-contact artifact in D377 is a concrete warning. The canonical period-map proof here removes a suspected independent cutoff constant but cannot enforce that dynamical cancellation. In particular, Playle–Sciuto's asymptotic Green leading term and Hu–Norton's period expansion do not calculate the necessary first subleading *marked* real supersymmetric open integrand.

Thus the conditional coefficient +16π^5/3 remains compatible with this sharper criterion, but not established physically. No extra actual amplitude coefficient is found. This construction isolates a testable missing Mellin moment on the all-long region and a separate uniform source test on mixed short/long faces. Reproduce with check_hostile_endpoint.py.
