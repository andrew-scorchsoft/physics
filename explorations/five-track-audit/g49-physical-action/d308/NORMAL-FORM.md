# D308 complementary finite-level normal-form and tail criteria

31 December 2026. This uses the real Euclidean H1 absolute-integrability/dyadic estimate (B1, especially B1c) in `explorations/five-track-audit/g49-all-k/PROOF.md` and the separation-regulator result in `g49-physical-action/d307/ALL-K-REGULATOR.md`. It is a mathematical test of what is sufficient or insufficient to push a **chosen** real leading cycle through heavy-field elimination. It is not a proof of the physical OSFT integration cycle, not a counterexample within H1 or string theory, and does not address D315's half-order source matching. A physical proof would make the corrected leading all-charge coefficient independent of an assumed real-cycle prescription.

## 1. Exact analytic countermodel: an intermediate valley contributes at leading order

Let g>0, choose two real light coordinates X,Y, a real heavy coordinate Z, and four light odd variables. Set

    S(X,Y,Z) = X²Y² + Y⁴ + X⁸ + (1+X²)(Z−X²)²/2.

This is analytic, nonnegative and coercive; its only real critical point is the origin. Indeed the Z equation forces Z=X², then the Y equation forces Y=0 and the X equation forces X=0. The heavy Hessian S_ZZ=1+X²≥1, so there is a uniform real heavy Gaussian. Define the antisymmetric four-by-four odd pencil, upper triangular nonzero entries

    M12=M34=Y,    M13=X²,    M24=−X².

With the conventional oriented Berezin integral giving Pf(M), the Pfaffian is exactly Y²+X⁴. This is a polynomial toy odd action; it is not asserted to be the H1 odd pencil. A constant massive odd pair can multiply it by one. Use the normalized integral

    I_g = g⁻¹(2πg)^(-1/2) ∫_{R³} Pf(M) exp(−S/g) dX dY dZ.

Gaussian integration is exact. It gives J(X)=(1+X²)^(-1/2), with 0<J≤1. In the ordinary light scaling X=g^(1/4)x, Y=g^(1/4)y the normalized integrand is

    (y² + g^(1/2)x⁴) exp[−x²y²−y⁴−g x⁸] (1+g^(1/2)x²)^(-1/2).

It converges uniformly on each compact set to y² exp(−x²y²−y⁴). Its first term converges in L¹ by domination by this very limit, whose integral is

    √π ∫_{R}|y| exp(−y⁴)dy = π/2.

The second term vanishes pointwise but **does not converge to zero in L¹**. In fact use the anisotropic scaling X=g^(1/8)u and Y=g^(3/8)v (equivalently x=g^(-1/8)u, y=g^(1/8)v). The Jacobian in the scaled variables is one, and the correction's normalized integral becomes

    ∫_{R²} u⁴ exp[−u²v²−g^(1/2)v⁴−u⁸] (1+g^(1/4)u²)^(-1/2) du dv.

Its absolute majorant u⁴ exp(−u²v²−u⁸) is integrable: the v Gaussian gives √π/|u| for nonzero u. Dominated convergence gives

    √π ∫_{R}|u|³ exp(−u⁸)du = π/4.

Thus lim I_g=3π/4 rather than π/2. All action terms are positive, the physical integration plane is literally the unique real one under consideration, the real critical point is unique, and heavy elimination is regular. This is a failure of **weighted uniform integrability of the odd/source remainder**, not of compact normal-form convergence, positivity, analyticity, Gaussian elimination, or a change of integration cycles. The escaped contribution comes from a region approaching the origin in original coordinates but escaping the ordinary scaled chart. Exponentially excluding configurations outside a fixed physical neighbourhood would not catch it. Nor is absolute convergence of the limiting Pfaffian integral alone sufficient.

The general variant with X^(2m), m>2, replacing X⁸ and correction X^(2r), integer r≥2, replacing X⁴ has new integrated contribution asymptotic

    g^(r/m−1/2) √π Γ(r/m)/m.

Here use X=g^(1/(2m))u and Y=g^(1/2−1/(2m))v, so x²y² type action remains u²v² and the Y⁴ term enters as g^(1−2/m)v⁴. The insertion scales as g^(r/m), the light Jacobian g^(1/2); the same DCT proves the constant, including the Gaussian determinant. At r=m/2 (when integral r exists), this is an additional leading constant π/m; at r<m/2 it even dominates the prescribed leading power. At r>m/2 the correction vanishes. This model isolates the relevant power-counting threshold and is not a physical string vertex or new string amplitude.

### Independent regulator example

For h>0 consider the actual scalar Pfaffian-like numerator y²+h x², action x²y²+y⁴+h(x²+y²). The first numerator term again tends by DCT to π/2. For the second set x=h^(-1/2)u, y=h^(1/2)v. Its integral tends by DCT to

    ∫u² exp(−u²v²−u²)du dv = √π ∫|u|exp(−u²)du = √π.

Thus the leading limit is π/2+√π. This is an unbounded h-dependent numerator correction. D307 assumes bounded constant (in original normalized coordinates) antisymmetric regulator masses of order h; a coefficient proportional to x² does not obey that assumption. This does not contradict D307.

## 2. Sufficient finite-level estimates using the actual H1 row weights

Assume the physical integration-sector multiplier/orientation and the real gauge-fixed light chart have been independently established, after removing universal collective coordinates in one convention. On a chosen finite regulator/level with fixed k let X=g^(1/4)x and suppose the heavy normal coordinates U are about their X-dependent stationary section Y_*(X). Suppose that section is real, the relevant heavy integration contour is real in these coordinates, and the heavy Hessian is positive on the whole contributing normal slice with a uniform smallest eigenvalue λ>0. A parameter-dependent local Gaussian normal form follows directly: double Taylor integration gives S(X,Y_*+U)−S_eff(X)=U^T K(X,U)U/2, where K=2∫₀¹(1−t)S_YY(X,Y_*+tU)dt is symmetric positive. The map U→K^(1/2)U is locally invertible at U=0 by its positive definite derivative. In a star-shaped heavy tube, with U=√g z, we already have the integrable bound exp(−λ|z|²/2), whether or not we use the exact normal map. Contour orientation, any heavy outside-tube contribution, integration of retained massless modes and gauge/ghost Jacobians must be dealt with separately. This does not infer a suitable Hessian or real chart from local BRST algebra.

Write the normalized effective light integrand after heavy elimination on a growing scaled domain Ω_g as the common weight exp(−S_eff/g) times

    a_∅(g,x) Pf M(x) + Σ_{I≠∅} a_I(g,x) Pf M(x)_{I^c}.

This notation includes general polynomial interactions and source terms: expand the additional Grassmann factor in monomials indexed by I, then do the leading Berezin Gaussian integral. Signs can be included in a_I; the bounds use absolute values. A correction multiplying the full Pfaffian can also be treated as an error with I=∅. Finite k gives finitely many retained odd variables. The domain Ω_g may include a bounded physical X chart with a sharp or smooth cutoff whose complement is estimated separately.

**Conditional proposition.** Assume the following explicit estimates; then the normalized contribution from Ω_g tends to the prescribed corrected H1 real integral, not merely an iterated local-cutoff limit.

1. Coercivity in the *quartic valley geometry*: S_eff(g^(1/4)x)/g ≥ c V(x)−C on Ω_g for fixed c>0, C<∞; if the contour is complex use an appropriate real-part bound. On each compact scaled set it converges to V and a_∅ converges to one in the known normalization, and Ω_g eventually contains that set. The bound is relative to the corrected action after the heavy section is eliminated, not to an uncompleted action before integrating its heavy tadpoles.
2. Use the B1 dyadic gauges with a finite tree type count at fixed k, node scales s_v=2^j≥1. On each shell the ordinary signed Pfaffian's absolute row-weight bound against bosonic measure and exp(−cV) has net exponent −α_v<0. The near/far value is α_v=8(p+q−1)+6q and pure far α_v=14(q−1). An allowed polynomial in rescaled transverse and fundamental variables can multiply the estimate and is integrable under a fraction of the Gaussian/quartic suppression. Assume a_∅ is uniformly bounded by such a polynomial. Thus it obeys the same summable majorant, and converges in the corresponding L¹ sense to the H1 density by DCT. This assumes the B1 quantitative estimates, including their weight allocation for Pfaffian minors; it does not establish them anew.
3. For any error term a_I, suppose after integrating heavy coordinates, the modulus of the coefficient is bounded by a uniform transverse polynomial times A_g g^β ∏_v s_v^(γ_v), β>0. Let d_v count deleted low-weight odd rows at the v node, each carrying inverse weight s_v^(3/2); other rows have inverse weight ≤1. Define ν_v=γ_v+3d_v/2−α_v. If Ω_g bounds s_v≤C g^(-κ_v), then the L¹ bound for this error is (up to constants and a finite power of |log g|)

    A_g g^[ β − Σ_v κ_v max(ν_v,0) ].

In particular each term tends to zero if β > Σ κ_v max(ν_v,0) and A_g is bounded. A fixed physical light chart permits κ_v=1/4; a chart shrinking with g yields other κ_v. With positive extra damping exp[−c_h h(g)Σs_v²] and h(g)=g^η, η>0, take κ_v replaced by min(κ_v,η/2), or by η/2 when no chart cap is used. The argument needs a positive uniform c_h and damping controlling all escaping scales. Where ν_v=0, the estimate includes at most one factor of (1+|log g|) per node. A zero margin is **not** enough to prove vanishing; the explicit countermodels make this failure concrete. If A_g is unbounded, require A_g g^margin (1+|log g|)^N→0 instead.
4. Anything outside the proven Ω_g contribution, including other real branches or complex saddle cycles, must be separately shown negligible or absent. A strict positive action gap on that entire complement together with a finite normalized reference integral at g_0>0 and at most polynomial overall normalization would suffice: factor exp[−(1/g−1/g_0)Δ] out of the absolute integral there. The physical problem may have noncompact valleys or other saddle components at the same action, so no such gap is assumed here.

Proof: finite number of tree types; apply B1 row-weight factorization to each complementary Pfaffian minor. Bounding any nesting constraints on scales by independent sums only enlarges the upper bound. At each node ∑_{s=2^j≤Cg^-κ}s^ν is O(1) for ν<0, O(1+|log g|) for ν=0, O(g^-κν) for ν>0. Gaussian damping similarly extends the sum to infinity and replaces κ by η/2, by splitting at g^-η/2. Products yield the stated inequality. The leading term is dominated by a fixed summable row-weight majorant; the sign of Pf M is irrelevant. Finiteness of retained Grassmann dimension and tree types gives total L¹ convergence when every error has positive margin. Assumption 4 then supplies the full sector coefficient. This is a **sufficient mathematical test conditional on actual effective action/source estimates**, not their verification for physical OSFT.

An easier but stronger row-wise sufficient condition is that any perturbing odd monomial coefficient already carries the product of the leading row weights of all its odd indices, times an overall small g^ε and a bounded rescaled transverse polynomial. Then deleting those rows introduces no uncancelled inverse-weight loss, and even no scale cap is needed. The condition must apply to actual effective source and measure contributions, not merely to bare kinetic terms. In D307 bounded mass example, assigning h^(1/2) per deleted row (take h=g) and κ=1/2 gives the same positive margins α/2−d/4≥2(p+q−1)+q or ≥3(q−1). This recovers the bounded mass result without extending it to field-dependent unbounded errors.

## 3. Removing finite-level truncation: normalized determinant must be uniform

At each finite level L, with H_L(X)>0 real heavy Hessian and H_L(0)>0 used to normalize its Gaussian, the normalized heavy determinant is exp[−(1/2)Tr log(H_L(0)^(-1/2) H_L(X) H_L(0)^(-1/2))]. Actual BV cancellations may give a combined superdeterminant instead, which must include the ghost and heavy odd orientations. A sufficient determinant condition on compact x sets is uniform convergence of the normalized trace-log to zero (or to an explicitly fixed intended limit); one global sufficient bound on the absolute normalization is a uniform trace-log absolute bound. In the positive bosonic case, if spectrum of the normalized matrix lies above c>0, the bound |Tr log H| ≤ max(1,1/c) ||H−I||_1 follows from the scalar mean-value theorem on its eigenvalues. Small operator norm of H−I without a bound on its trace norm or cancellations in the combined supertrace is inadequate. Outside the core, the quantitative bound is needed in the same dyadic estimates, not just at the fixed compact points.

Exact counterexample to interchanging weak-coupling and level limits: one light X quartic, L independent heavy bosons with action (1+X²)∑Z_i²/2 and normalized Gaussian measure (2πg)^(-L/2). With normalization g^-1/4 in X, the scaled integral is

    ∫_{R} exp(−x⁴) (1+√g x²)^(-L/2) dx.

At every fixed L it tends to Γ(1/4)/2. On the path L=floor(c g^-1/2), c>0, the limit is ∫ exp(−x⁴−c x²/2)dx, a strictly smaller number (DCT in both cases). Each heavy eigenvalue remains ≥1, even though the growing determinant changes the leading coefficient. This is not a claim that any physical string truncation behaves this way. It shows that a uniform heavy gap or modewise analytic convergence alone is not enough to justify cutoff removal. A supersymmetric cancellation of determinants, if physically valid in the chosen BV chart, has to provide the combined uniform control rather than simply count field numbers.

For a chosen diagonal L=L(g), the preceding proposition still suffices if its constants and finite coefficient errors remain controlled on that path, the compact normalized density converges along it, and the sum of all error bounds goes to zero. To exchange limits freely requires genuine uniformity in L/removal of all physical cutoffs and control of heavy modes approaching zero in the noncompact D3/closed sectors; these are not proved by this construction.

## 4. Reproduction and decision

Companion `check_d308_normal.py` uses independent one-dimensional nested quadrature after the ordinary and anisotropic scalings, both with and without the coupled heavy determinant, plus a separate exact Gaussian determinant toy. It verifies the toy Pfaffian determinant identity symbolically and reproduces the unbounded regulator example. Values for g=10^-4, 10^-8, 10^-16 and 10^-28 approach the two constants. At 10^-28 the base is 1.5707962182 and the escaped term 0.7853981634, sum 2.3561943816, close to 3π/4=2.3561944902. With the coupled heavy determinant at the same g the sum is 2.3561943544; the unbounded-h insertion fixture gives 1.7724538509 as h→0, in agreement with √π. At c=1, the heavy-mode diagonal path yields 1.5548178021 versus fixed-level 1.8128049541. It checks finite examples of D307's deletion margins; the analytic proof does not rely on quadrature.

**PROVED:** the exact finite-dimensional obstructions above, and the conditional shell/tightness criterion under the stated B1-type bounds. **OPEN:** whether the physical D3/D(-1) effective real BV action and source density obey the bounds, whether the actual physical integration cycle is that real chart once with no other relevant cycles, and whether regulators can be removed uniformly in level. The next useful physical check is to calculate the allowed higher-order odd interactions (including heavy-generated higher odd monomials and source/BV Jacobian terms) in the commuting block hierarchy, and compare their g-degrees and dyadic growth to the explicit positive margin. A calculation only at generic noncommuting points or at fixed scaled coordinates misses the failure class exposed above. A physical proof of these bounds and global sector weights could close D308; weaker local analyticity or classical BPS reality cannot. No human specialist review, and no researcher outreach.
