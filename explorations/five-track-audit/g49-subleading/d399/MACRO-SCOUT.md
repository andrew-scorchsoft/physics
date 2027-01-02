# D399 · A two-geometry calibrated probe and its index obstruction

> **Later (2 January 2027).** The Hilbert-point obstruction below used the tangent-bundle Euler count for a product of curves. With a rank-two normal bundle the count is different and vanishes, as the disk operator does. See [D431](../d431/NOTE.md) §3.1. The original text is unchanged.

1 January 2027. OpenAI Dot scout (independent algebra, no specialist review). **A promising macroscopic discriminator, not a proof that the half-order vanishes.** The geometry calculation below is exact. Its use to extract the flat-space local string coefficient is conditional on matching a source-labelled finite-coupling partition or amplitude. A raw topological index fails that calibration.

## Why look here

Andrew asked whether the microscopic cancellations might be consequences of one larger organizing principle. D397's actual constant-flux matter zero and D390's live [REVIEW-THETA-DRESS](https://github.com/andrew-scorchsoft/physics/blob/claude/eloquent-noether-cvdjai/explorations/five-track-audit/g49-subleading/d390/REVIEW-THETA-DRESS.md) pointwise dressed-current identity suggest that a symmetry-completed amplitude is the right object, rather than each diagram. D390 [BI-LAMBDA](https://github.com/andrew-scorchsoft/physics/blob/claude/eloquent-noether-cvdjai/explorations/five-track-audit/g49-subleading/d390/BI-LAMBDA.md) additionally finds common maps with two lifted fermions, but not the pure D(-1) measure or complete dressed mixed sewing. A macroscopically protected observable with the same scattering coefficient would bypass most of the detailed cells. Do not infer such equality from these checks.

[D395's warped BPS probe](../d395/LITERATURE.md) already found the quartic extrinsic-curvature/F5 degeneracy on parallel D3 backgrounds: an independent F5 term can hide the effect of the four-open coefficient. Can we instead use genuinely curved, calibrated D3 embeddings in *flat* ambient space, so all background flux and curvature terms vanish? This is also distinct from the earlier [D361](../d361/README.md) positivity counterexamples and [D379](../d379/README.md) Goldstone argument.

## 1. Exact extrinsic geometry

[Compagnin and Schachner 2612.31208v1](https://arxiv.org/pdf/2612.31208v1) Eq. (3.21), last line, gives the pure second-fundamental-form part of the disk-order operator whose scalar, photon and mixed amplitudes agree with (3.22)–(3.24). Section 5.2 explicitly leaves its modular completion undetermined. Divide out their factor 512. Let A_a be real symmetric shape matrices in an orthonormal frame of a **Euclidean** four-manifold immersed in flat ambient space, and take a minimal embedding, tr(A_a)=0. The coefficient multiplies, in this convention,

    C = 4(G−T),
    G = Σ_ab (tr A_a A_b)^2,
    S = Σ_a A_a^2,
    T = tr S^2.

Let H = Σ_ab tr(A_a A_b A_a A_b). From the Gauss and Ricci equations,

    R_ijkl = Σ_a (A_a,ik A_a,jl − A_a,il A_a,jk),
    Ric = −S,
    |R_T|² = 2(G−H),
    |R_N|² = Σ_ab ||[A_a,A_b]||² = 2(T−H),
    |Ric|² = T.

The square of the normal-index contraction of the second fundamental form is G (trace term in it vanishes for this minimal embedding). Consequently C equals the pure-flat-ambient minimal restriction of the [Bachas, Bain and Green (BBG) hep-th/9903210v2](https://arxiv.org/pdf/hep-th/9903210v2) Eq. (2.14) curvature combination, namely |R_T|² − 2|Ric|² − |R_N|² + 2G. That consistency is **tree-level**, not a reason to transfer the known R² modular coefficient to D⁴F⁴. The newer source explicitly distinguishes them.

For a complex surface holomorphically immersed in flat Kähler space, shape matrices come in normal pairs A, JA (up to a common sign choice), with AJ=−JA, J²=−1 and tr A=0. Since A B commutes with J, pairing A with JA changes the sign of tr(A B A B). Thus **H=0** exactly, for arbitrary number of normal pairs. Define the intrinsic Euler contraction E and a Kähler Ricci contraction P:

    E = |R_T|² − 4|Ric|² + Rsc²,
    P = Rsc² − 2|Ric|².

We obtain the identity

    C = 2(E−P).

On the complex orientation of a Kähler surface, c₂(T) has density E/(32π²). With Ricci eigenvalues λ₁,λ₂ in complex tangent directions (each duplicated over the real tangent space), P=8λ₁λ₂; the density of c₁(T)² is P/(16π²), by the Ricci-form formula c₁=[ρ/(2π)]. Hence C dvol = −32π² p₁(T) as Chern–Weil densities in that orientation. In trivial flat ambient tangent bundle the cohomology classes satisfy p₁(T)+p₁(N)=0, by Whitney sum. This is not a claim about the pointwise normal Chern–Weil form equalling minus the tangent form in an arbitrary connection. It indicates a concrete relationship of the BPS restriction of the four-open operator to the Pontryagin combination sourcing curvature-induced D(-1) charge, rather than to its full generic photon response.

### Killer test: one curved BPS divisor is not enough

For a holomorphic hypersurface in flat complex three-space, Takagi diagonalize its complex symmetric second fundamental form at a point. For diagonal principal values a,b the two real orthonormal shape matrices are

    A = diag(a,−a,b,−b),
    B = JA,   J = diag(J₂,J₂),   J₂ = ((0,−1),(1,0)).

The exact result is

    C = E = 64 a² b²,   P = 32 a² b².

The contraction is in general nonzero, and there is no ambient curvature or F5. Nevertheless adding a local constant-at-fixed-τ intrinsic Euler term with coefficient −f(τ) cancels a change +f(τ)C *pointwise on this family*. The Euler term integrates to a topological invariant and does not change flat-space local four-open scattering at fixed τ. Thus no-force or central-charge comparison on hypersurfaces alone has a degeneracy just as serious as the earlier F5 degeneracy (it is a bosonic degeneracy, not an independently constructed full supersymmetric counterterm). If τ fluctuates, the Euler term is not a total derivative in the source amplitude.

BBG themselves (§2, Eqs. (2.9)–(2.14)) fix the previously ambiguous curvature coupling at disk level by a K3-wrapped D4 / heterotic BPS mass test. Sections 3.1 and 5 sharply limit their nonperturbative argument to trivial normal bundle. It cannot be silently used to fix the required intrinsic Euler response at all τ in a nontrivially embedded D3. In particular their curvature-induced D0 mass fixes the tree coefficient; the dependence of a compact Euclidean worldvolume effective action on virtual particles wrapping the T-dual circle is not the same as an infinite-time BPS mass.

## 2. A second calibrated geometry removes the Euler ambiguity in this basis

Take a product of two holomorphic curves C₁×C₂ in two flat complex two-tori, embedded in a flat complex four-torus. At a point its complex normal Hessians are diag(a,0) and diag(0,b), each with its J-paired real shape matrix. Exact result:

    C = 0,   E = P = 32 a² b².

It has intrinsically curved tangent planes while the actual four-open operator restriction vanishes: the unlike normals are essential. Compact examples of the required topology are smooth ample curves in abelian surfaces of genus >1; the product is spin. Compare a smooth ample even-class divisor in an abelian threefold (with a flat extra complex direction in the ambient fourfold), which is also spin by adjunction. Both are leading-order calibrated by the ambient Kähler form squared (Wirtinger inequality); no flux is needed for this geometric comparison. A genuine string BPS configuration and the quantum partition still require fixing boundary conditions, zero modes, tadpoles and the compactification. These are not model claims about an exact brane embedding at finite α'.

For the divisor, c₁²=c₂ by the tangent-normal exact sequence, so ∫C/(32π²)=χ(D). For the product, Ricci eigenvalues separate, c₁²=2c₂ and ∫C=0, while χ(C₁×C₂)=4(g₁−1)(g₂−1)>0. The normal bundle is crucial in both cases. If a local pure geometric contribution in this flat ambient basis is

    W_loc(X;τ) = f(τ) ∫_X C + e(τ) ∫_X E,

then subtracting the two values normalized by 32π²χ gives *exactly* f(τ), independently of the arbitrary Euler term. Since the fixed individual flat-space scattering normalisation identifies f with the D⁴F⁴ supermultiplet coefficient, this is a sharper geometric target than a single no-force test. A general geometric operator beyond this two-coefficient basis, mixed determinant or normal-bundle corrections and possible parity-odd terms cannot be ignored. The relation identifies which extra integrated data to measure, not that the two-term ansatz is the full quantum answer.

A corroborating zero: on a special-Lagrangian four-plane shape jet in flat C⁴, use the fully symmetric cubic T_aij from the second fundamental form paired with J, tracefree by minimality. Then (Σ_a A_a²)_ij = tr(A_i A_j) by complete symmetry. Therefore G=T and C=0 pointwise for all such cubic jets. A simple further calibrated embedding is not automatically a nonzero test; choose it to discriminate the actual contraction.

## 3. Topological indices: an attractive exact match, but a failed calibration

The Euler charge-counting index for fixed support and fixed determinant, i.e. the Hilbert schemes of points on a smooth projective surface X, satisfies

    Z_E(X;q) = Π_n≥1 (1−q^n)^(−χ(X)),
    log Z_E/χ(X) = Σ_k≥1 σ_{−1}(k) q^k.

This follows from the known Göttsche product. See the original proof extensions by [de Cataldo math/9811150](https://arxiv.org/pdf/math/9811150) and the refined Hodge product in [Gillman, Gonzalez, Schoenbauer 1808.04431v3](https://arxiv.org/pdf/1808.04431v3), Lemma 2.2 (2.9). The logarithm explains exactly the divisor-sum arithmetic, including 3/2 at charge two, seen in G49 and [D379](../d379/README.md). It has no algebraic fluctuations of y in its holomorphic q-series. **But the geometric contrast of log Z_E/χ is identically zero**, on the two geometries above, *even at leading order*. A naive identification of this index contrast with f(τ) would therefore predict zero for a known nonzero leading instanton scattering term. The index might constrain a different combination of e, f and the quantum determinants, not f by itself.

A signature-weighted refinement distinguishes the normal topologies: σ(D)=−χ(D)/3, whereas σ(C₁×C₂)=0. The same primary Göttsche specialization (1808.04431, Eq. (2.10)) gives the signed signature generating function

    Z_S = Π_n≥1 (1−q^n)^σ /(1−q^(2n))^((σ+χ)/2).

For the same normalized difference, the logarithm is

    [log Z_S(D)/χ(D)−log Z_S(P)/χ(P)]_{q^k}
      = (σ_{−1}(k)−(1/2) 1_{2|k} σ_{−1}(k/2))/3.

The charge-two/charge-one ratio is **1, not 3/2**. The sign convention here is signed signature; undoing it by q→−q flips the odd terms, not the magnitude ratio. A primitive signature count is not the desired scattering generating function either. We are using exact math, not claiming that the signed signature is a physical BPS index for the full embedding.

A protected geometry-weighted partition with additional insertions, after isolating the same connected local amplitude and subtracting light-field determinants, is the promising further route. One must establish (a) which protected source captures f rather than the Euler or WZ degree, (b) its relation to finite-α' D(-1)/D3 with nontrivial normal bundle and (c) leading **both** normalization and charge-two ratio before using holomorphy to eliminate √g_B. A fixed-support Hilbert scheme omits transverse moduli and continuum branches, size regularization, marked insertions and bulk exchange. [Dorey–Hollowood–Khoze hep-th/0011247](https://arxiv.org/pdf/hep-th/0011247) already show why the Coulomb branch and resolved small-instanton limits matter for an unmarked index; [Alexandrov et al. 1605.05945v2](https://arxiv.org/pdf/1605.05945v2), §2, distinguish D3-instanton/D4-D2-D0 BPS invariants and possible mock modular completions when supports decompose. No direct marked identification for this contrast was found.

## 4. Practical ranking

1. **Strongest immediate broader attack: exact relative dressed-source identity**, followed by the physical compatible collision face. The microscopic data actually test this relation rather than an indirect topological count. The nonzero gap in the wider D379 protection theorem is the physical common-background identity; an unmarked topological index by itself does not compute it.
2. **Curved calibrated contrast:** use the two independent topology rows above to separate the four-open coefficient from the intrinsic Euler ambiguity, but only once an appropriate exact source-labelled protected compact observable is identified and its known leading coefficient matched. Ask whether normal-bundle and bulk insertions in the protected R² modular anomaly provide that additional measurement. This directly addresses D395's F5 degeneracy in a genuinely different geometry. If the leading-amplitude calibration fails as for the raw indices, stop.
3. **Coulomb-branch or planar scattering bridge:** [Bianchi, Morales, Wen 1508.00554v3](https://arxiv.org/pdf/1508.00554v3) §§3–6 computes actual D⁴F⁴ in non-Abelian Coulomb-branch field theory. The repository has already checked this limit and rejected its automatic transfer. [Alday et al. 2510.19909](https://arxiv.org/abs/2510.19909) offers an interesting integrability/bootstrap interpolation of planar massive Coulomb-branch amplitudes toward classical open-string scattering at strong 't Hooft coupling. That regime does not calculate finite-g_B, exponentially small D-instanton corrections of the isolated single D3. It is a weak candidate unless a genuinely finite-N, finite-coupling matching observable emerges.

Searches: repository D395, D391, D367, D379, D361 and D397; primary arXiv queries for D3 curvature-squared BPS probes, holomorphic divisors, rank-one Hilbert-point partitions and normal-bundle modular anomaly, Coulomb branch scattering and localization. The known tree curvature combination, Euler ambiguity and product identities are credited. No claim of novelty without comprehensive specialist/prior-art review.

Run `python -B check_macro_scout_geometry.py` here. Checks use exact symbolic shape contractions (including explicit Gauss sums, normal commutator norms, hypersurface and product symbolic fixtures, twelve rational holomorphic examples of codimensions 1–3, a special-Lagrangian cubic jet), and exact series arithmetic for both index controls through charge eight. They do not evaluate a quantum compact brane partition function or prove the physical square-root cancellation.
