# D308 — a finite-u tachyon chart obstruction in the one-D3 system

## Decision and purpose

**PROVED as finite-dimensional topology and estimates, not a physical OSFT contour theorem.** For one D3 and arbitrary positive D(-1) charge k, the rectangular real tachyon profile used by Asakawa–Matsuura–Ohta (AMO) cannot have full column rank everywhere on ordinary commutative R⁴, even **without** imposing ADHM equations. Hence its polar unitary diagonalisation cannot serve as a single uniformly gapped global condensation chart. The raw tachyon ansatz remains perfectly real and affine; the failure is in eliminating the paired Chan–Paton block. This is the standard ABS/K-theory charge obstruction in an explicit off-ADHM form, not a claimed new topology theorem. It strengthens the D308 decision criterion: a finite-level proof using this chart would have to keep defect modes and patch the normal/BV fields, not assume a uniformly massive paired block. It does not determine the multiplicity of a true string-field saddle or imply an additional physical integration cycle.

## Primary-source placement

- AMO, *Construction of Instantons via Tachyon Condensation*, [hep-th/0604104v3](https://arxiv.org/pdf/hep-th/0604104), §§2.2–3, equation (4.3), (4.7)–(4.18) and §§4.4–4.5. Their polar construction assumes strict positivity of T†T. Section 4.4 exhibits rank failure for H=0 and commuting positions; section 4.5 extends the equivalence beyond the ADHM condition only with strict positivity retained. The NSNS disk action and RR boundary state discussion around (2.26)–(2.29) distinguish finite-u defects from their u→∞ limits. Thus the construction is not a quantum BV coordinate theorem.
- Hashimoto–Terashima, *ADHM is Tachyon Condensation*, [hep-th/0511297v2](https://arxiv.org/pdf/hep-th/0511297), §§3.1–3.3 and footnote in §1, show classical boundary-state equivalence without requiring the ADHM moment-map equation under additional asymptotic and nondegeneracy assumptions. They explicitly identify the nondegeneracy requirement in §3.1; it is not a claim of global nonsingular one-brane off-shell coordinates or a full quantum measure.
- Witten, *D-Branes and K-Theory*, [hep-th/9810188v2](https://arxiv.org/pdf/hep-th/9810188), §§3–4, especially the Chern classes of K-classes, compact support and tachyon bundle construction (4.3)–(4.4), is the general known ancestry for the charge/finite-rank obstruction. An ordinary rank-one bundle on compactified R⁴=S⁴ has trivial c₁ and c₂, so cannot represent a nonzero compactly supported second Chern character. The calculation below makes this obstruction directly in AMO's finite rectangular matrices, independently of self-duality and without using an on-shell ADHM theorem.
- Furuuchi, *Instantons on Noncommutative R⁴ and Projection Operators*, [hep-th/9912047v4](https://arxiv.org/pdf/hep-th/9912047), §3 (3.1)–(3.9), demonstrates why a nonzero ADHM FI deformation paired with noncommutative coordinates changes the argument: the coordinate algebra acts on an infinite Fock space, and projected zero-mode normalisation differs from ordinary pointwise frames. A finite matrix shift of the moment map alone does not evade the proof on ordinary R⁴. This is not an exclusion of noncommutative U(1) instantons or the reduced real-cycle FI-regulated integral.
- Vošmera [1910.00538v3](https://arxiv.org/pdf/1910.00538), §5.1, establishes a local ADHM marginal deformation criterion through third order. Such a local classical property does not give a global chart, field-space homology or OSFT massive complement.

Targeted searches for the exact off-ADHM rank assertion in tachyon/ADHM and K-theory literature found these closely related constructions, not an explicit stronger global quantum contour argument. Because the topology itself is standard, label the theorem **known mechanism, explicit D308 application**, not a discovery claim.

## 1. Raw real chart versus polar chart

Let k≥1, N=1 initially, u>0 and x∈R⁴. In AMO (4.3), with σ₀=1₂ and σᵢ=−iτᵢ for Pauli matrices τᵢ, set

    Δ(x) = [ H ; Σ_μ (Φ_μ−x_μ I_k) ⊗ σ_μ ],    T(x)=u Δ(x),

where H is N×2k complex and Φ_μ are four Hermitian k×k matrices. The coordinate convention is Euclidean. Write Δ(x)=Δ(0)−[0;I_k⊗(x·σ)]. Since (x·σ)†(x·σ)=|x|²1₂, the latter stacked matrix has every singular value |x|. Thus

    σ_min Δ(x) ≥ |x|−||Δ(0)||_op.

This shows all possible rank failures are inside the closed ball of radius ||Δ(0)||_op, and the lower square block B(x)=Σ(Φ_μ−x_μ I_k)⊗σ_μ is invertible for |x|>||B(0)||_op.

At fixed x, the affine map of raw coefficients has constant positive tangent norm:

    ||δT||²_F = u² (||δH||²_F + 2 Σ_μ ||δΦ_μ||²_F),

from tr(σ_μ†σ_ν)=2δ_μν. With Frobenius-orthonormal real coordinates on each Hermitian and complex coefficient space, dimension d=4k²+4Nk and the induced Euclidean volume factor is u^d 2^(2k²). This is merely the flat finite ansatz metric, **not** the string-field measure, BV Berezinian, or determinant over all eliminated fields. The ansatz does not encode all independent transverse D(-1) scalars, fermions, ghosts or massive string modes.

The U(k) action on these coefficients is Φ→G Φ G† and H→H(G†⊗1₂); Δ transforms by the corresponding left block unitary and right G†⊗1₂. Infinitesimally, for A anti-Hermitian, the orbit norm in this metric is

    u² [||H(A⊗1₂)||²_F + 2Σ_μ ||[A,Φ_μ]||²_F].

Its kernel is precisely the Lie algebra stabiliser of this U(k) action. For H=0 and commuting diagonal Φ, a U(1)^k stabiliser survives (U(m) factors for m coincident eigenvalues). At Φ_μ proportional to 1_k and H=0, the entire U(k) stabilises. Thus the action is not free on those loci, independent of the separate polar gap obstruction. This does not exclude a prequotient equivariant integral, as used in D307.

## 2. Exact all-charge off-ADHM rank obstruction

**Proposition.** For N=1, k>0 and arbitrary H, Φ as above, there is x₀∈R⁴ with rank Δ(x₀)<2k. The claim holds for every finite positive u and does not require the real or complex ADHM equations.

**Proof.** Suppose instead Δ has full column rank. Form its polar isometry W=Δ(Δ†Δ)^(-1/2), smooth since eigenvalues are strictly positive, and take a smooth unit vector V spanning the rank-one orthogonal complement over the closed ball B_R. Such a V exists because the ball is contractible. The concatenation U=(V,W) is a U(2k+1)-valued map extending through B_R.

Take R>||Δ(0)||_op. On S_R³, use Δ_t=tΔ(0)−[0;I_k⊗(x·σ)] for 0≤t≤1. For every t this has σ_min≥R−t||Δ(0)||_op>0. Its square lower block B_t is invertible too. The canonical normalised kernel section is

    V_t = [1; −(B_t†)^(-1)tH†] / sqrt(1+||(B_t†)^(-1)tH†||²).

Indeed Δ_t†V_t=0. This varies smoothly and has strictly positive real top component. Define U_t=(V_t, Δ_t(Δ_t†Δ_t)^(-1/2)). At t=1 the actual boundary kernel vector V differs from V_1 by a smooth U(1)-valued function on S³. This function is null-homotopic (it admits a real continuous phase lift on simply connected S³), so the actual boundary U is homotopic to U_1. At t=0,

    U_0(x) = diag(1, I_k⊗(−xhat·σ)),

where xhat=x/R. This is k copies of the fundamental SU(2) map from S³ to SU(2).

For completeness the integer obstruction can be checked by a differential form, with no assumption of an ADHM solution: for a unitary map Q the 3-form tr((Q⁻¹dQ)^3) is closed by the Maurer–Cartan identity and graded cyclicity (tr((Q⁻¹dQ)^4)=0). Its normalised boundary integral (24π²)^(-1)∫tr((Q⁻¹dQ)^3) is homotopy-invariant by Stokes. A map extending through B_R therefore has zero integral. In the chosen Pauli convention, σ_i σ_j=−δ_ij+ε_ijl σ_l, so alternating tr(σ_iσ_jσ_l)=−12 on the oriented orthonormal tangent frame at the identity. For xhat·σ this gives −12 times the unit S³ volume form (volume 2π²); multiplication by constant −1 does not affect the Maurer–Cartan form. The integral for U_0 is consequently −k (opposite orientation would give +k), nonzero. Contradiction. ∎

The argument also applies to smooth finite rectangular deformations with the same exterior homotopy and invertible lower block, e.g. compactly supported perturbations. It is a clutching obstruction and uses no action or BPS equation. When N≥2, kernel-frame transitions can themselves have nonzero winding, so this particular proof no longer forbids globally full column rank; the known smooth non-Abelian instantons are not contradicted. It is therefore stronger in *scope* than the usual no smooth Abelian self-dual instantons argument but not a new topological mechanism.

## 3. Quantitative near-defect failure of the uniform polar block

For any singular point x₀ above, choose unit v∈ker Δ(x₀). Then, exactly,

    ||Δ(x₀+y)v||² = ||(I_k⊗(y·σ))v||² = |y|².

Thus σ_min(T(x₀+y)) ≤ u|y|, so wherever λ=(T†T)^(1/2) is invertible its inverse norm is at least 1/(u|y|). This checks failure of a uniform lower gap at every finite u; simply taking u large cannot restore uniformity near the point. For a>0,

    tr exp(−a T(x₀+y)†T(x₀+y)) ≥ exp(−a u² |y|²),

and consequently the integral over R⁴ is at least π²/(a² u⁴), since the right side is a four-dimensional Gaussian. In the disk tachyon potential of AMO the exponential coefficient depends on their normalisation; the statement holds for any positive coefficient. A core of radius order 1/u is not exponentially suppressed uniformly. This is compatible with the known tachyon-defect mechanism where derivative factors can compensate the core volume; it is **not** a proof of a finite additional physical path-integral weight. The eigenvalue of T†T is not automatically the OSFT heavy kinetic operator.

The map W itself is independent of u: W=T(T†T)^(-1/2)=Δ(Δ†Δ)^(-1/2). Thus increasing u does not improve smooth polar coordinate extension. At singular points the normalised fixed-rank kernel frame generally cannot be globally defined, by the preceding proof; attempting to retain a globally valid single-brane polar frame necessarily fails, even though alternative patches that keep defect modes can still be valid.

An explicit family without any moment-map assumption shows the local bound. If Φ_μ are simultaneously diagonal with distinct positions φ_j∈R⁴, the lower block at x=φ_j kills the 2-dimensional j-th quaternion column. A single row H intersects it in at least a one-dimensional kernel; for nonzero H on that pair the kernel dimension is exactly one. If m eigenpositions coincide, the lower kernel dimension is 2m and the full rectangular kernel dimension is ≥2m−1. H=0 gives exactly 2m. These fixtures directly expose the defect even with an arbitrary nonzero off-shell mixed row H.

## 4. Reproduction and limits

Run `python d308_check_tachyon.py` (provided with this note). Exact Sympy checks: Pauli trace/isometry, oriented three-form numerator −12, ranks at all distinct positions for k=3,5,7, kernel-vector slope exactly 1, triple-coincidence k=4 nullities 5 and 6. Noncommuting numeric fixtures (k=3,5, two sets of 60 exterior homotopy checks) verify the singular-value bound and raw chart Frobenius identity; these are diagnostic finite checks, not substitutes for the topology proof.

**Implication for D308.** A proof of the complete physical leading divisor-sum must work with real defect-retaining coordinates (or a different global OSFT construction), specify their BV measure and compare transition terms. The simple AMO polar all-pairs-eliminated chart fails before one discusses quantum convergence. A remaining conditional route is the chosen ten-dimensional saddle's local real-cycle coefficient derived in D307 together with uniform full-cycle estimates and field-space homology. The finite-u rank defect says nothing by itself about those estimates for the full string field action with the proper retained light fields; in particular it does not say that the corrected leading integral is physically wrong, that some additional thimble contributes, or that the reduced matrix integral's unit multiplier is proved.

No specialist review has occurred.

## 5. Generic simple defects, signed count, and charge-dependent core bound

This strengthens the point-defect obstruction with an actual genericity theorem in the original constrained finite coefficient space, not a physical claim about OSFT.

**Proposition.** In the real finite-dimensional coefficient space of arbitrary H (one complex row), four Hermitian Φ, with k>0 fixed, almost every coefficient vector yields finitely many isolated rank-drop points, each of rank 2k−1, with a transverse four-real-dimensional normal map. The number of such points is at least k. For any such fixed profile and a>0,

    liminf_(u→∞) u⁴ ∫_{R⁴} tr exp(−a T†T) d⁴x ≥ k π²/a².

**Genericity proof.** Put m=2k and p=4k²+4k. Introduce the compact projective variable [v]∈CP^(m−1), and consider the incidence section Δ(x)|_{Cv} of Hom(L,C^(m+1)), where L is the tautological line. At every nonzero representative v, the derivative of this section with respect to the p real profile parameters alone is onto C^(m+1) as a real vector space. In fact H variation gives arbitrary complex top component. For the lower components, write v=(v_a) in k two-component blocks. If ψ=(ψ_a) is real-orthogonal to all Σ δΦ_μ⊗σ_μ applied to v (with δΦ_μ Hermitian), then at each a with v_a≠0 take diagonal δΦ supported at a. The four vectors σ_μ v_a form a real basis of C² because their real Gram matrix is ||v_a||² I₄. Hence ψ_a=0. For any b with v_b=0, take an off-diagonal real symmetric δΦ supported at (a,b), where v_a≠0. Its nonzero output lies in the b-th block and ranges over the same basis, so ψ_b=0. This proves surjectivity.

The incidence zero set is a smooth real manifold of dimension

    p + 4 + 2(m−1) − 2(m+1) = p.

Project it to the p-dimensional coefficient space. Over compact parameter sets, the exterior bound confines all x uniformly because ||Δ(0)||_op is bounded, and projective space is compact. The zero set is closed as a section's zero locus, so this projection is proper. Its critical values form a closed set (proper maps are closed), and by Sard's theorem have measure zero. Thus the regular value set is open and of full measure. The fiber is then a smooth zero-dimensional set. It is compact, because projective space is compact and the exterior singular-value bound confines x to a closed ball. A compact zero-dimensional manifold is finite. A kernel of dimension greater than one would give a positive-dimensional projective subspace in the fiber, so every defect at a regular value has kernel dimension one. The derivative in (x,[v]) must be an isomorphism from a real 2(m+1)-dimensional space to the section fiber: injectivity follows from regularity of projection and dimension equality gives surjectivity. Variations of [v] at a one-dimensional kernel generate the image of Δ; projecting to its complex 2-dimensional cokernel shows that the derivative in x alone to that normal quotient is an invertible real map. This is precisely simple transverse rank failure, with no assumption of independent unconstrained matrix entries and no need for an ADHM moment-map solution. This genericity statement is with respect to Lebesgue measure in the full off-shell coefficient space, not an assertion about probability density in the physical path integral or about exact-zero-FI ADHM solutions, which may form an exceptional subvariety. ∎

**Signed count.** Surround the finite rank failures of a regular profile with disjoint small closed balls; remove their interiors from a sufficiently large enclosing ball. On the remaining region there is a smooth unit kernel vector V because complex line bundles are classified by H² (which vanishes here, the region having the homotopy type of a wedge of S³ spheres). Thus U=(V,W) is a smooth unitary frame there. Stokes for the closed three-form in §2 gives exterior winding −k equal to the sum of the windings on the small spheres with outward-from-defect orientation.

At a simple defect, by choosing constant unitary bases at its centre and performing smooth invertible row and column eliminations with a nonzero (m−1)-square pivot, Δ reduces on the ball to an (m−1)-dimensional identity block and a single remaining column d(x)∈C². The transformations can be deformed through invertible matrices on the ball to constant transformations and then the identity; the polar frame on the boundary therefore keeps its winding (a kernel-frame choice contributes only a U(1) null homotopy). Transverse rank failure means d(x₀)=0 and the map Dd(x₀):R⁴→C² is a real linear isomorphism. On a sufficiently small sphere d/|d| has degree ±1. For the canonical unit column z=(z₁,z₂)=d/|d|, the frame

    [ [conj(z₂), z₁], [−conj(z₁), z₂] ]

is an SU(2) matrix and depends diffeomorphically on the unit vector z∈S³. The identity block and constant basis permutations do not change the winding magnitude. Thus each simple defect carries winding ±1. Their sum is −k, forcing at least k points irrespective of individual signs. The separated commuting examples of §3 with every H_j nonzero actually have exactly k simple defects: at x=φ_j the cokernel is the lower j-th pair, so x variation applied to the one-dimensional kernel is the map y↦−(y·σ)v_j, real-invertible by the Gram identity. No rank loss occurs elsewhere since the lower block is invertible. Hence the bound on count is sharp.

**Core bound.** For each of r≥k distinct defect points x_j choose fixed pairwise disjoint balls B_δ(x_j). By the exact kernel estimate in §3 each ball contributes at least ∫_{|y|<δ} exp(−a u²|y|²) d⁴y to the positive heat-trace integral. Multiplying by u⁴ and taking u→∞ gives π²/a² per ball by monotone convergence after rescaling. Summing establishes the claimed liminf ≥r π²/a²≥kπ²/a². This bounds an explicit matrix heat trace appearing in a finite tachyon's potential, not an integrated quantum OSFT contribution. There is no inference about sign or multiplicity of physical instanton thimbles.

The extension was checked in the script with exact Jacobian ranks for k=3,5 on sparse and dense v, and an exact symbolic Pauli tangent Gram identity. A separate OpenAI Dot referee checked the incidence dimensions, parameter derivative, proper projection, Sard regularity, local Schur-complement degree, global sum, fixed disjoint-ball Gaussian lower bound and the exterior-rank homotopy. The check upholds the stated off-ADHM finite-profile scope; no human specialist has reviewed it. The signed defect count is standard topology/transversality; the explicit parameter derivative and charge-dependent core bound give a concrete D308 consequence of the AMO ansatz.
