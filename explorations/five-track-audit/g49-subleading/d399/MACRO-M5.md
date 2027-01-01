# D399: an auxiliary-torus Ward identity locates the half-order at a graph boundary

1 January 2027, OpenAI Dot. **Exact at fixed Schwinger determinant in the specified scalar KK graph class, not a physical D3 half-order proof.** This is a macroscopic analogue of Andrew's question whether the small cancellations point to a larger organizing principle.

**Result.** A complete constant-shape two-loop theta cell has an exactly harmonic nonzero-charge projection at every determinant, even though individual edge patches can carry half-powers (D358). The *actual* next-derivative representative from D362 has a nonconstant polynomial numerator but its three-edge average is exactly constant. An explicitly symmetric alternative polynomial produces a nonzero half-power with a computable coefficient, entirely from the boundary term in the auxiliary-torus Ward identity. Thus the mechanism is more discriminating than simply invoking modular invariance, BPS degeneracy or cancellation of local bulk terms.

## 1. The two tori

Use `A` for the physical torus area (called v in D360), `τ=x+iy`, y=1/g_B. Use u,c,d>0 for the three theta-graph Schwinger edges. The auxiliary torus is

    S = [[u+d,d],[d,c+d]], V=√det(S), t=4πV/A,
    z=X+iY = (d+iV)/(u+d),
    G_z=S/V=Y⁻¹ [[1,X],[X,X²+Y²]],
    Θ(t,z,τ)=Σ_{m,n∈Z²} exp(−πt λ),
    λ=(m−xn)^T G_z(m−xn)/y + y n^T G_z n.

The normalization agrees with the actual KK sum in [D360 LATTICE](../d360/LATTICE.md). The unintegrated continuous four-dimensional two-loop Gaussian is (4π)⁻⁴ V⁻⁴ Θ. The Jacobian is 2V² dV dμ(z) with dμ=dX dY/Y². At fixed V the positive-edge region is the ideal triangle T: 0<X<1, X²+Y²>X. The domain and Jacobian are not new: [Green, Vanhove, hep-th/0510027v3](https://arxiv.org/pdf/hep-th/0510027) (2.18–20) identify exactly this triangle as a Γ₀(2) fundamental region containing three SL(2,Z) domains, in the Poisson-dual variables of their bulk two-loop four-graviton integral. Their (5.33–34) uses the same auxiliary/target Laplacian transfer with a source from the graph density, and [Green, Kwon, Vanhove hep-th/9910055v3](https://arxiv.org/pdf/hep-th/9910055) describes its map-of-tori interpretation. The physical amplitudes and measures in those works are different. We apply the mechanism here to the fixed-determinant M5 graph and its particular numerator, with an explicit half-power diagnostic.

Let Δ_z=Y²(∂_X²+∂_Y²), Δ_τ=y²(∂_x²+∂_y²). For each lattice term, Δ_z λ=Δ_τ λ=2λ. Also

    |∇_τ λ|² = λ²−4 det([m,n])² = |∇_z λ|².

One proof expands the two components of the hyperbolic gradient, using det G_z=1 on the Gram determinant. It follows exactly that Δ_τΘ=Δ_zΘ. At fixed t>0 on compact z and τ patches all derivatives may pass through the Gaussian sum. Symbolic checks use independent symbolic lattice labels, not sampled numerics.

For k≠0 put Θ_k=[Θ]_k, and define

    I_w,k(t,y) = ∫_T dμ(z) w(z) Θ_k(t,z,τ),
    [f]_k=∫₀¹ dx e^(−2πikx) f(x+iy).

These integrals converge at each fixed t,y for any bounded-degree polynomial weight in G_z. At the cusp Y→∞, separate the zero pair (m₂,n₂) from the nonzero pairs. Completing the square in (m₁,n₁) gives a factor O(1+Y) uniformly in the shift and x∈[0,1], while nonzero (m₂,n₂) carry exp(−c(t,y)Y(m₂²+n₂²)). The zero pair is a two-dimensional target-lattice sum with parameter t/Y; Poisson gives Y/t plus an exponentially small remainder because the target Gram determinant is one and its dual minimum is positive uniformly in x. Thus the nonzero Fourier coefficients and their first finitely many shape and target derivatives are bounded by a polynomial in Y times exp(−c'Y) for fixed t,y, uniformly in X on bounded strips. The other two cusps are identical by integer change of loop basis. All cusp end terms for a polynomial w vanish in the k≠0 projections below. This estimate is **not** uniform as t→0, y→∞. One further exact inequality handles growth in y at fixed t. Poisson in the target m labels gives Θ_k=(y/t) Σ_{n·w=k} exp[−πy E], E=t n^TG_z n+t⁻¹w^TG_z⁻¹w≥2|k|. Thus for y≥y₀>0 pointwise Θ_k(t,z,y)≤(y/y₀)e^(−2π|k|(y−y₀))Θ_k(t,z,y₀). Integrating against |w| proves an exponentially decaying, polynomial bound for each fixed-t polynomial test and excludes the growing homogeneous Bessel solution without a separate cusp-growth assumption.

## 2. Constant shape: all edge-patch half-powers disappear

The three geodesic sides are fixed by the reflections z↦−z̄, z↦2−z̄, z↦z̄/(2z̄−1). Each is a GL(2,Z) basis change, so the scalar Θ obeys Neumann conditions on each side. Green's identity at k≠0 gives

    Δ_τ I_1,k=0.

For a neutral cusp cutoff Y≤H at each cusp the normal flux of Θ is 1/t per cusp, since Θ∼Y/t. The divergence log H/t per cusp is independent of τ, hence Δ_τ of the consistently cusp-subtracted full constant shape integral is 3/t. One must not pick different cutoffs at different x.

There is an independent exact coefficient by rank decomposition, avoiding the cusp subtraction entirely for a charged mode.

* Rank zero: no charge.
* Rank one: m=a p, n=b p, p primitive in Z² modulo overall sign, (a,b)neq(0,0). Sum over (a,b) at fixed p to obtain the one-loop theta of scale s=t p^T G_z p. Its nonzero Fourier coefficients are nonnegative by Poisson summation:

      θ_k(s,y)=√(y/s) Σ_{a b=k} exp[−πy(s a²+b²/s)] .

  Unfold primitive p modulo sign on the SL(2,Z) domain to its strip of width one. This is rigorous for the charge coefficient by positivity; no subtraction of the divergent neutral sum is used. The triangle contributes three identical domain integrals. Set s=t/Y:

      I_rank1, k= 3/t ∫₀∞ θ_k(s,y) ds
                 = 6/t σ_−1(|k|) exp(−2π|k|y).

  The last integral uses K_{1/2}, or the elementary Gaussian integral for each divisor. There is no half-order or further fluctuation in this expression.
* Rank two: Q=[m,n], det Q=±N≠0. Under left SL(2,Z) multiplication on Q one has σ₁(N) orbits per orientation by integer row Hermite normal form. Each stabilizer in SL(2,Z) is trivial; ±I gives two identical summands on the PSL domain. For a representative Q, Q G_τ Q^T/N is a unit determinant SPD matrix (with the sign convention for x in λ). The action is 2N cosh dist(z,z₀) for some z₀ in the hyperbolic plane, by the trace/distance formula (use the inverse of the normalized SPD matrix for the second metric). Unfolding each orbit gives 2 times the plane integral:

      2 ∫_H e^(−2πt N cosh dist) dμ = 2 exp(−2πtN)/(tN).

  The answer is independent of z₀ and τ, exactly, not just asymptotically. The full rank-two shape integral over T is therefore (12/t) Σ_{N≥1}[σ₁(N)/N] exp(−2πtN). Absolute convergence holds at fixed t>0. As an independent numerical check at t=1, direct bounded-lattice integration over the usual F at τ=i1.1 and τ=.27+1.4i gives .0074907297985 and .0074907295070, versus the common unfolded .0074907297991 (multiply by three for T). The cutoff-error check does not supply a physical approximation.

In particular

    I_1,k = 6 σ_−1(|k|) e^(−2π|k|y)/t.                         (1)

This is stronger than the individual-edge expansion in [D358 THETA](../d358/THETA.md): summing the full constant-shape cell removes the edge half-powers exactly, for each fixed radial parameter. Integrating (1) against any τ-independent finite radial measure preserves the exact charged profile without exchanging the coupling expansion with the radial integral. This does not justify a divergent radial integration or a θ-dependent physical subtraction.

## 3. Actual numerator from the M5 EFT: a precise independent p10 benchmark

The reconstructed leading nonlinear tensor M5 **degree-eight** integrand in [D360 LATTICE](../d360/LATTICE.md) (1–2) is the sum over S=s,t,u of S⁴B(S)²/4 + S²{O(S)−J²}. At S=0 the entire target-degree term of O is a two-outer-edge derivative boundary, exactly J² after a unimodular change of variables to two independent tadpoles. It cancels the explicit local contact with the independently derived trace −8V_kin (the symbol V_kin denotes s²+t²+u² there, not our determinant). No constant-shape connected bulk kernel remains at p8. This corroborates why testing one positive cut term would fail.

At the *next* momentum order, [D362 NEXT-DERIVATIVE](../d362/NEXT-DERIVATIVE.md) obtains the actual regulated expression

    O′(0)=−(4π)⁻⁴ ∫du dc dd V⁻⁴ Θ(t,z,τ) w_u,
    w_u=u/(u+cd/(c+d))=u(c+d)/V²,

where c,d≥ε, u≥0. This expression was derived by differentiating the original complete numerator at nonzero external invariant, not by inserting an ad hoc numerator. At fixed determinant, permutations of the three positive edges preserve dμ and Θ by unimodular loop-basis changes. Moreover the three permutations of the distinguished edge obey identically

    w_u + w_c + w_d = 2.

Since 0≤w_u≤1, the cusp estimate above removes the asymmetric cutoff ε on the *fixed-determinant nonzero-charge integration* by dominated convergence. The same result holds on any compact determinant band away from zero, or with a symmetric cutoff subsequently removed there. Thus the actual full-shape weighted projection is exactly 2/3 of (1). In our conventions:

    d O′_k/dV = − (4π)⁻⁴ 8 σ_−1(|k|)/(V² t) e^(−2π|k|y),
    t=4πV/A,       k≠0.                                         (2)

Equation (2) is a new fixed-determinant benchmark for D362's representative, explains its sign, and gives its entire y dependence on a determinant band at constant physical area. It does not change its degree (p10). The radial integral at the lower end has V^−3 growth, so cannot literally be used without matching local subgraphs and finite contacts. In particular it does NOT commute the ε→0 removal with V→0 or A→0. D362's different ε/A cutoff and V limits are not challenged.

## 4. Why a polynomial numerator alone is insufficient

Use hyperboloid coordinates H₀=(G11+G22)/2, H₁=(G11−G22)/2, H₂=G12, η=diag(1,−1,−1). They satisfy H·ηH=1, Δ_z H_i=2H_i and ∇H_i·∇H_j=H_i H_j−η_ij. Thus, for any homogeneous polynomial P degree l in H, the hyperbolic Laplacian is

    Δ_z P = l(l+1)P − η_{ij}∂_i ∂_j P.

The second term lowers degree by two. For any polynomial of degree at most p in a fixed-determinant graph density, the finite differential operator Π_{j=0}^p(Δ_z−j(j+1)) annihilates it. In each smooth cell transfer the operator term by term using Green:

    (Δ_τ−λ)I_w,k = I_(Δ_z−λ)w,k
                   + ∫_{∂T}(w ∂_n Θ_k−Θ_k ∂_n w) ds.

At charged cusps the end terms vanish by section 1. On these scalar geodesic sides ∂_n Θ_k=0. If different cells and accompanying collapsed graphs cancel the remaining surface terms (for every intermediate weight under the operator), the charged solution with moderate growth obeys the finite product of Casimir eigenvalue equations and is a sum of √y K_{j+1/2}(2π|k|y), finite Laurent polynomials in 1/y multiplying the instanton exponential. This protection criterion is conditional on the full boundary matching, not implied by polynomiality, smoothness in the interior or S-duality. Anti-symmetric weights under edge relabelling project away identically. Symmetric homogeneous degree-two weights in the edges have only one nonconstant direction at fixed determinant, namely q=(u²+c²+d²)/V²: the second symmetric polynomial uc+ud+cd is V². D362's symmetrized numerator has zero q component. A useful direct computation of the missing boundary term follows.

## 5. Concrete failure: the symmetric degree-two numerator

Consider the nonphysical diagnostic weight

    q=(u²+c²+d²)/V².

It is symmetric and positive, with Δ_z q=6q+6. At X=0 (d=0) the outward unit normal is −Y∂_X and

    ∂_n q=2(Y+1/Y), ds=dY/Y.

All three sides give equal contributions by edge permutations; their Neumann theta term is zero but the q derivative is not. Hence, exactly at fixed t,

    (Δ_τ−6) I_q,k = 6 I_1,k − 6 B_k ,
    B_k=∫₀∞ (1+Y⁻²) Θ_k(t,iY,τ) dY.                         (3)

This equation is for a diagnostic numerator, not a term computed in the UV-complete M5 amplitude.

On the side z=iY, the compact theta factorizes into two one-loop factors. Poisson projecting in the *target* shear gives

    Θ_k(t,iY)=y/t Σ_{n,w∈Z², n·w=k} exp[−π y (L Y+M/Y)],
    L=t n₂²+w₁²/t, M=t n₁²+w₂²/t .

Both L,M>0 for k≠0. Thus the exact side term is

    B_k=(2y/t) Σ_{n·w=k}(√(M/L)+√(L/M)) K₁(2πy√(LM)).      (4)

For k=1, LM≥1. Exactly four configurations have LM=1: a single shared unit component with either sign on either axis. If both charge products are nonzero, opposite signs imply √(LM)≥3; if one is zero and the corresponding neutral label is nonzero, LM≥1+min(t²,t⁻²). The positive Bessel sum for all other labels is exponentially small relative to the minimal four at fixed t as y grows. For rigor, L and M are each bounded below by min(t,t⁻¹) on n·w=1, with L+M≥min(t,t⁻¹)(|n|²+|w|²). Thus the number of terms at bounded LM is polynomial, and the prefactors grow at most polynomially. Summing the exponential tail gives a strictly positive gap in action for fixed t; the gap collapses if t→0 or ∞.

The four minimal configurations give (8y/t)(t+t⁻¹)K₁(2πy), so

    B_1=4(1+t⁻²)√y e^(−2πy)(1+O(1/y)),
    e^(2πy) (Δ_τ−6) I_q,1 = −24(1+t⁻²)√y + O(1).

Using a=2π, the decaying-mode ODE acts as
    (Δ_τ−6) [e^(−ay) y⁻¹ᐟ²] = e^(−ay) [a√y+(3/4−6)y⁻¹ᐟ²].
Consequently a decaying solution of (3) contains the exact half-order coefficient

    I_q,1 = e^(−2πy) [C(t) − (12/π)(1+t⁻²)y⁻¹ᐟ² + O(y⁻¹)].

This can also be read from variation of parameters: the source after stripping e^(−ay) and dividing the mode equation by y² starts at −24(1+t⁻²)y^−3/2, hence the derivative of the slowly varying prefactor starts at 12(1+t⁻²)/a y^−3/2, giving the stated negative y⁻¹ᐟ² term. The decaying homogeneous mode is a K_{5/2} and cannot absorb this term. For absolute clarity, the leading integer-power C(t) is unspecified; the displayed half-order is its unnormalised additive coefficient, not the ratio to C(t). Boundaries are therefore a calculable source of the very coupling power we seek. This is a more selective fact than saying that modular invariance permits arbitrary cusp deformations.

Checks: exact symbolic derivative and normal sign; direct independent integration over Y in (4) at t=.7,1,1.5 and y=3.5; Bessel large-y convergence at y=40 gives e^(2πy) B_1/√y=12.18139,8.01192,5.78639 versus limits 12.16327,8,5.77778. The first corrections follow K₁ asymptotics. All checked with check_macro_m5.py; an independent root calculation of the normal derivative, minimal Bessel integrals and divisor normalization is in [M5-BOUNDARY-CHECK](M5-BOUNDARY-CHECK.md).

## 6. What this would mean for the physical problem

This construction gives a concrete **macro test** of the microscopic synthesis: in a valid wrapped-M5 representation, cut and collapsed diagrams must be joined so that the auxiliary shape boundary source at the enhanced e^(−2πy)√y scaling in the modular differential equation is absent. The fact that D360 cancels its actual p8 collapse exactly, and that D362's first nonconstant-looking p10 weight also averages to the constant harmonic projection, is encouraging. Closed-form scalar cell algebra replaces a large family of patch-by-patch saddle checks. The calculation does not evaluate the full string-field-theory sewing geometry, physical BPS indices with photon insertions, or the dynamical scalar transport.

Neither the protected index nor the mass spectrum establishes a finite modular spectral first moment for the marked four-photon function. D358's D0/D4 discussion and D362–D363's actual mixed towers already expose the unknown brane transition weights and nonuniform UV terms. Equation (1) supplies a stronger condition for a *restricted* definite class; a bounded-degree finite Casimir spectrum with no charged boundary source is a separate sufficient criterion. Equation (3)–(4) shows how a completely ordinary polynomial shape weight can fail that criterion through its normal derivative, even with a smooth interior and modular target function. Infinitely many loops, new fractional/nonlocal weight, dynamical source identification, and nonuniform t/A limits are not covered. [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) §5 explicitly allows a mixed D-term supervertex; this calculation does not remove it by assumption. Do not claim the physical half-order, priority for the known auxiliary-torus method, or a breakthrough.

Best next macro calculation: extract the actual UV-completed p8 weighted kernel in one covariant subtraction, isolate its auxiliary shape Casimir and distributional edge source, and check the joined enhanced coefficient. If a representation with only constant / boundary-cancelled finite polynomial shape weights can be established **uniformly under radial matching**, it would derive the missing protection principle without evaluating every microscopic picture-changing chart. At present the actual p8 representative is only the leading local M5 EFT checked in D360; the full completion is exactly what remains unproved.
