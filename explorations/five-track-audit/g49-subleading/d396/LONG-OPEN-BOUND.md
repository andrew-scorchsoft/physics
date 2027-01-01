# D396: a matched ground-resolvent test for the critical open-channel weight

> Independent review: [LONG-REVIEW](LONG-REVIEW.md) verifies the residue and split. For complex Ramond sources the phase of det g need not be constant; use a consistent algebraic logarithm branch for the squared representation (or separately control phase with a positive representation). Uniform real-source kernel error does not control mixed source jets; the stated derivative bounds remain necessary. The review also makes explicit the analytic continuation needed for the two signed body roots.

1 January 2027, OpenAI Dot, parallel native research. **Exact conditional criterion**, not a calculation of the full physical theta-dressed vertex. This narrows the physical long-open complement identified in D395 to a finite projected two-source matrix and its first separation jet, with the heavy exchange explicitly retained. It gives a falsifiable test of I=0 rather than a new claim of zero.

Read [SWY v1](https://arxiv.org/html/2602.21281v1), §§2.2 and 3.1, (2.14)–(2.20),(2.26), and (3.1)–(3.7); [Sen](https://arxiv.org/html/1609.00459v1), §§3–4, (3.5),(3.14)–(3.16), for the light/heavy Wilsonian identity (closed superstring); [Moosavian–Sen–Verma](https://arxiv.org/html/1907.10632v2), §5 and Appendix A (A.9–A.11) for actual open sewing with the BPZ dual basis and b₀ G L₀⁻¹. The latter is not an assertion of a positive physical Hilbert trace on individual off-shell cells. Existing results used: [D395 SUPER-REVIEW](../d395/SUPER-REVIEW.md), [MOMENT-DIAGNOSTIC](../d395/MOMENT-DIAGNOSTIC.md), [D394 SOFT-UNIFORM](../d394/SOFT-UNIFORM.md), [D393 RETAINED-ENDPOINT](../d393/RETAINED-ENDPOINT.md), [D372 NONUNIFORM](../d372/NONUNIFORM.md), and [D347 GEOMETRY](../d347/GEOMETRY.md). Also read the live Claude D390 MAP-CALIBRATION at 32e94b46. Search via the repository tools for projected heavy propagator, Tauberian and related mixed open-sector terms gave D395 and these closely related notes; no priority claim for Schur complement/log determinant/Laplace estimates. No specialist review. Claude continues the real-wave, annulus χ² and dressed-slope calculation; this does not duplicate its microscopic vertices.

## 1. The finite ground test (two photons, zero lifted lambda)

Use h=χ² and dimensionless open time T (absorbing 2π). The SWY stretched ground contains two complex bosonic w components and four complex first-order fermionic μ components. The two Chan–Paton orientations pair them with their conjugates; they are not extra independent copies of the Gaussian. Its actual ground quadratic action at zero flux is h wbar w + μbar g(χ) μ with g²=−4h and det g=16h² (SWY (2.14–18)). Thus the mixed Gaussian bosonic denominator h² is canceled by the fermion determinant, up to the stated normalization. In a fixed even-source sector with separate NS/R blocks the R determinant can equivalently be included using the squared operator −g²/4 and **half** weight in a signed trace; the phase is constant on a connected nonsingular chart. Do not use a four-unit R heat-trace weight and two-unit NS weight on the physical Gaussian. Nor square only one diagonal block of a general theta/lambda-mixed Hessian: use the full graded determinant there.

In the regular matched cylinder representation assume a quadratic even source family H(h,s,t) (or its appropriate signed blocks), with H(h,0,0)=h I+N; P projects on the finite complete N=0 ground, Q=1−P and N|Q≥Δ>0. Use source derivatives V₁=∂s H, V₂=∂t H, U=∂s∂t H at zero sources, in a common transported geometric ground chart. Both sources are formal external coefficients; expand first at fixed h>0. Normal- and hard-momentum dependence is implicit. Assume the relevant coefficients and the compact-section heavy contraction are analytic and uniformly controlled as specified below.

Write B_i=P V_i P, define

    S₁₂(h) = P U P
       − P V₁ Q (N+h)^−1 Q V₂ P
       − P V₂ Q (N+h)^−1 Q V₁ P,
    A(h) = tr_P(B₁ B₂),      B(h)=tr_P S₁₂(h).

Here tr denotes the appropriate signed Gaussian weight (sum the two NS and half-weighted squared-R blocks with opposite signs if that representation is legitimate). The same formula holds in each ordinary even matrix block and is then summed. Its sign convention is connected cylinder C=−tr log H. A derivative of the logarithm gives

    ∂s∂t C =
    tr(H₀^−1 V₁ H₀^−1 V₂) − tr(H₀^−1 U)
    = A(h)/h² − B(h)/h + analytic heavy-only terms.             (1)

The second equality also follows from ordinary Schur determinant factoring: the P Hessian is hI + sB₁+tB₂+st S₁₂+… . Thus **the critical h^−1 coefficient is A′(0)−B(0)**. For the dressed-minus-bottom difference it is ΔA′(0)−ΔB(0), not simply a single bare two-photon disc or the separately measured ground-ground term. The h derivative uses the same separation chart; if the analytic expansion is in Cartesian χ and odd half powers survive, take the respective coefficient of h after selecting the physical rotational/tensor projection instead of assuming a radial Taylor series.

This is directly the sector j=2, ℓ=0 of D395 SUPER-REVIEW, where a residual 1/h in a connected pair gives a relative linear h in the saturated row. Other admissible λ-containing blocks are to be extracted by the finite formal algorithm (§4), not assumed absent. A source-dependent vacuum measure and external-state map are separate multiplicative factors. The ordinary fixed-separation BI hypothesis of MAP-CALIBRATION and the actual full physical hard/PCO vertex match are needed to identify (1) with the amplitude. A genuine dressed correction may contain off-diagonal or exceptional operators not yet evaluated. The criterion specifies which finite projected derivatives to evaluate and does not assume that equality holds.

### Why a constant long-open weight alone is not the invariant

For H₀ positive and analytic even matrices, the differentiated complete heat trace obeys the finite-matrix Duhamel identity

    ∂s∂t tr(e^(−T H)) / T
    = −tr(e^(−T H₀) U)
      + ∫₀ᵀ du tr(e^(−(T−u)H₀) V₁ e^(−u H₀) V₂).

For the complete trace and degenerate ground, the P,P term is T e^(−hT) A(h). For level ν>0 the P,Q and Q,P contributions are e^(−hT)(1−e^(−νT))/ν times their two cyclic source contractions. Both must be included. Integration in T gives exactly 1/[h(ν+h)] for these two-flight terms. Thus in the long-open representation the asymptote is e^(−hT)[T A(h)−B₀(h)] with B₀ using N⁻¹ in place of (N+h)⁻¹. At h=0 the two B values agree; the omitted heavy part is regular provided the matched cutoff/vertex bound holds.

Subtract the common leading T A(0). With x=hT the reduced weight in the joint limit becomes

    f_joint(x) = x A′(0) − B(0),       ∫₀∞ dx e^(−x) f_joint(x)=A′(0)−B(0).

Replacing this by a constant long-open term ignores the order-h change of the leading two-flight coefficient. The joint Laplace **moment** is the deciding quantity. It can vanish while the joint weight is nonzero for almost every x. This is stronger than the sufficient uniform-o(1) weight test of D395 and permits physically trivial source-coordinate maps. For fixed L>0, the integral below L contributes only regular terms to analytic sources in this trace family. For a varying lower cutoff h L→c≥0, the surviving long contribution to the coefficient is

    e^(−c)[(1+c) A′(0) − B(0)].

Only the complete matched complement restores (1). Do not extract the coefficient from the varying-cutoff tail alone.

### Actual doublet normalization and a covariant frame control

The isolated geometric bottom NS flux mass has eigenvalues h±J in the angle convention of [D311 ANNULUS](../d311/ANNULUS.md), D345 and D347 (the physical field angle is odd, so J proportional to F plus O(F³)). In the SWY leading source units use the Pauli doublet H_B=hI−J·σ. The R determinant is unshifted at λ=0 in the isolated constant-flux case. Consequently C=−log(1−J²/h²) plus regular heavy terms. A₀=2 J₁·J₂ in labelled source differentiation. This is the actual leading comparison, not the theta-dressed hard string vertex.

A useful finite negative control is a regular covariant light fibre frame

    H_B'=(I+β J·σ)(hI−J·σ).

Its log determinant differs from the original only by the analytic log det of the first factor. Nevertheless its pair trace has A(h)=2 (J₁·J₂)(1−β h)² and B(0)=−4β (J₁·J₂). The joint reduced difference is proportional to 1−x, not zero pointwise. Its moment vanishes, as required by the analytic frame. Along hL→c>0 the isolated long contribution is −4β (J₁·J₂)c e^(−c), canceled by the complementary range. The executable test independently derives this from the full matrix and direct quadrature. This shows why setting each individual long-open constant to zero, or using the ground eigenvalue without its source jet and seagull, is too strong. It is a regular frame test, not a physical extra string interaction.

## 2. Spectrum factorization and the nilpotent test

Even without a fixed light-field normalization, if the NS determinant is jointly analytic in h,J near 0, has the physical ordinary roots h=±ε(J) (ε² analytic), and det H_B(h,0)=h² times an analytic unit, then

    det H_B(h,J) = (h²−ε(J)²) u(h,J)

with u analytic and nonzero near the origin. Divide by the monic degree-two polynomial in h (analytic Weierstrass division); the linear remainder vanishes at both distinct roots for generic J, hence vanishes identically by analyticity. The first-order R determinant likewise needs its actual root multiplicity h² and a regular unit on the normal chart. This proves for the *ordinary geometric flux* that analytic normalization factors do not modify the singular logarithmic coefficient. It extends the scalar kinetic/pole argument in Claude MAP-CALIBRATION to a determinant without a diagonal basis choice. No extra physical bottom h⁻¹ can arise from such a unit.

But the body spectrum cannot test a theta-dressed nilpotent source! Let η=θ₁…θ₈ with η²=0 and consider the purely formal regular Pauli kernel

    h I−J·σ + η J² I.
    det = h²−J² + 2η h J²   modulo η².

Its ordinary spectrum is unchanged, but the θ⁸ J² log correction is −2η J²/h. Dividing the η term by the same monic determinant leaves nonzero remainder 2hJ². For the regular top-bottom/top-top tensor class of D395 the coefficient can be projected on the appropriate hard spinor tensor; the displayed J variables are stripped formal labels, not an assertion of a complete physical covariant string vertex. The point is algebraic: nilpotent coefficient equality does **not** follow from ordinary root locations. A physical proof would need matching of the entire supersymmetric determinant ideal or explicit evaluation of this remainder. At λ≠0 compare the correct leading graded determinant, not simply the bottom ordinary polynomial. This test complements the source- and measure-map proof, rather than deriving it.

## 3. Uniformity of a matched Schur contraction with moving stubs

For each heavy level ν≥Δ, a pure long heavy-only term carries e^(−νT). A heavy excursion adjacent to a long retained interval instead contributes a finite term with inverse ν. Neither the spectral gap nor an oscillator count in isolation controls the integrated short-heavy end: the coefficient in (1) involves the whole projected resolvent.

For |h|<Δ/2, and a fixed positive heavy stub L₀, write

    R_Q^>(h) = Q e^(−L₀(N+h))(N+h)^−1 Q
             = e^(−hL₀) D (N+h)^−1 D,   D=Qe^(−L₀N/2).

Then ||(N+h)^−1 Q||≤2/Δ. With bounded P V D, D W P, and D V D for intervening heavy vertices (and the corresponding fixed source/h derivatives), all finite mixed heavy flights, including repeated flights, are bounded and analytic in h. For closed heavy-only traces additionally require a trace-class contraction with the same positive stub. This follows by operator products and a normally convergent derivative series; growth polynomial × exp(c√ν) with positive oscillator stubs is sufficient for the projected coefficients, not inferred for arbitrary off-shell ghosts or unknown vertex tensors. A contour transition whose PCO approaches a spurious divisor can fail these hypotheses. Ordinary gapless D3/bulk continuum poles are not in this estimate.

The removed short-heavy interval is

    R_Q^<(h)=Q(1−e^(−L₀(N+h)))(N+h)^−1 Q.

The common Schur contact must change as

    U^<(h)=U(h)−P V₁ R_Q^< V₂ P−P V₂ R_Q^< V₁ P

in its P block (plus the actual transported contact terms when the projection/vertices themselves move). Then S₁₂^>=P U^< P− the same contractions with R_Q^> equals the whole S₁₂ identically. This is the exact finite test for the matched short-heavy/long-heavy split; it should not be asserted for the physical vertices without calculating their PCO/contact/gluing data. Plain heavy-only exponential bounds are insufficient: take a_N=1 at integer levels. The heavy heat series decays like e^−T, whereas the mixed coefficient ∑ a_N/N diverges. With stub L₀>0 the mixed sum is −log(1−e^−L₀). On a joint limiting path L₀∼h it gives log h despite the gap. This is a mathematical negative control, not a claim of that spectrum of matrix elements in string theory. It explains why one may use a fixed common positive stubbing and absorb the short part into the measured vertex, but cannot drop it.

### Repeated retained denominators: total versus separate tube cuts

For a P,P pair with two independent positive lengths, the exact derivative kernel is ∫₀∞du dv e^(−h(u+v))=1/h². Imposing a cutoff on total length u+v≥L gives e^(−hL)(1+hL)/h² and no h⁻¹ change at fixed L. Imposing *both* single tube cuts u,v≥L instead gives e^(−2hL)/h², with false residue −2L. The two one-short intervals give 2e^(−hL)(1−e^(−hL))/h², i.e. +2L/h, and the both-short corner completes the exact identity. Hence a test on the fully long strip corner alone may manufacture the entire missing linear slope even for constant physical kernels. For k repeated denominators, the uncut simplex integration produces T^(k−1)/(k−1)!, and its Schwinger integral gives h^−k. Independent long cuts yield h^−k e^(−hΣL_i), with apparent next coefficient −ΣL_i; one-short faces restore that coefficient. Higher source derivatives can hit two moving cut constraints simultaneously, requiring the higher-codimension corner.

For genuinely coupled moving cuts, a matched domain partition satisfies ∑χ_i(T;s,t)=1. Differentiating twice creates χ_i, ∂sχ_i, ∂tχ_i and ∂s∂tχ_i terms (with the last including products of wall delta functions or derivatives); these cancel on summation *if* the integrand and its jets are the same transported sewing primitive. D394 SOFT-UNIFORM derives one actual curved-wall identity and its isolated nonuniform level term. The above gives a simple independent two-tube failure test. The physical vertical PCO insertions and exceptional orientations are precisely the datum needed to establish this common partition; a partition identity for a scalar kernel is not a proof of that datum.

### Soft/h joint limits

The actual mixed stretched propagator has no independent D3 momentum zero mode (SWY §2.2, D372). External hard momentum dependence lies in the source maps and in separate ordinary continuum graphs; do not invent a shifted mixed denominator. For testing the uniformity of a proposed mismatch, suppose an actual effective retained operator changes by δH, and source matrices change by δB_i etc. When ||δH||≤ch (c<1), the resolvent identity bounds the inverse change by O(||δH||/h²). For a repeated light pair with bounded V_i this induces an absolute O(||δH||/h³) response before multiplying by h to read the slope; hence uniform ||δH||=o(h²), together with source changes o(h) in A and o(1) in B, is sufficient for an unchanged h⁻¹ coefficient if no matched leading subtraction has removed the response already. Merely requiring δH=o(h) controls the leading singularity but not its next coefficient. The scalar shift z=κ h² leaves the leading h⁻² term unchanged while h[(h+z)^−2−h⁻²]→−2κ. This is another diagnostic of a hypothetical unresolved map, not a physical ND momentum shift. Use the ordered soft derivative at fixed h and the separate D395/D393 integrated endpoints; a presumed soft scaling cannot substitute for the actual pole/contact matching.

## 4. Finite coefficient extraction for repeated source insertions

A practical full-row criterion does not require summing long-open repeated intervals one by one. Use the complete gauge-fixed mixed Hessian K(h,s,θ,λ) in the formal source ring, the mixed ground P and its heavy complement. Keep pure exact collective modes, exceptional zero-mode projectors and the finite auxiliary Gaussian with their actual prescribed transformations; do not infer an inverse on BRST/BV null states. After choosing a valid eliminated heavy kinetic subspace, perform the formal Schur contraction

    K_eff = K_PP − K_PQ (K_QQ)^−1 K_QP.

For bosonic/fermionic mixed variables the ordinary supermatrix product carries Grassmann signs. In the actual leading P state normalization D_P=diag(hI₂, g(χ)), where g⁻¹=−g/(4h) has size h^−1/2 on a normal ray. Let δ=K_eff−D_P and let source degree count the labelled external field coefficients and the Grassmann θ,λ variables. On a finite degree-d truncation

    C_P = −log Ber D_P + Σ_(k=1)^d (−1)^k tr_s[(D_P^−1 δ)^k]/k.

The supertrace is cyclic on even supermatrices. Exponentiating and extracting the desired degree reproduces the normalized Gaussian including disconnected cycles, without separately fitting each repeated pole. Odd off-diagonal mixings require this original kinetic matrix; the ordinary H=h+N heat representation in §1 is for separated even blocks only. The leading D347/SWY saturated row n has h^−6−2n; its possible slope is the coefficient of h^−5−2n in the actual transported expression. If the physical diagonalized mixed Hessian can be matched on-shell, the only Laurent singularities in this Gaussian channel come from the finite P inverses and analytic Taylor coefficients of K_eff. In particular the finite j=2,λ⁰ test (1) is its degree-two subcase. Under normal analyticity the coefficient at any fixed source degree requires only finitely many separation jets; the heavy-mode input is concentrated in finite matrix entries involving the uniformly defined Q resolvent, not discarded. The script checks the entire four-label ordered-log expansion and its exponential against the independent exact doublet determinant inverse, with noncommuting Pauli insertions and a pair term. This checks combinatorics, not the uncomputed dressed string transport or full θ/λ projection.

A regular invertible left/right even fibre map multiplies K by matrices with analytic nonzero determinant/Berezinian; the logarithm changes only by analytic terms and the Gaussian measure compensates in the full density. The pure singular-log criterion at the pair level is therefore invariant under such matched changes. Moving the separation coordinate or changing the physical external state maps changes row-normalization and must instead be treated by D395 CALIBRATION; collective θ orbit map and measure are separate. A heavy analytic vacuum factor multiplied by a leading Laurent singularity can change a full *normalized* slope if not common to both calculations. If common and the leading coefficients equal, it does not change their relative slope difference. Likewise non-Gaussian retained vertices at the weak scale h~√g_B cannot be included again as Gaussian determinants: the separated one-loop counting is a fixed-positive-h coefficient test, not a proof of interchange with the retained weak-coupling integral (D372/D395).

## Decision

The concrete next input for the physical long-open complement is the trace of the **matched Schur pair vertex** and first-separation jet of the matched single-source ground product, with the actual NS/R/ghost/contact transport and θ/λ projection. Testing ΔA′−ΔB rather than a single contact or pointwise long weight avoids false tests under harmless frame changes and independent tube cuts. For the full invariant use the matched two rows of D395 with the finite graded coefficient extraction if the quadratic separated-background reduction is established. The geometric bottom spectrum calibrates the body determinant but cannot by itself determine nilpotent theta-dressed remainders. No actual dressed matrix entry, full microscopic QME/BI equality or unconditional half-order is computed here. No specialist has checked it and no empirical prediction follows from these diagnostics.

Run `python -B check_long_open_bound.py`. Exact matrix and polynomial tests, independent high-precision Laplace integrals, and explicit negative controls check the formulas.
