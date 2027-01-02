# D506 — the relative gauge-parameter determinant after the five marked rows

> **D536 scope refinement (2 January 2027).** R1442 determinant algebra intact; historical zero determinant withdrawn. D534's frozen-probe fit c=−s,h=−2e gives δ(k+1)sN. Full mixed-field derivative in D536 instead fits c=h=0 and gives scalar-only δksN, consistent at k=1 with the active scalar. D536 independently excludes both strict joint fits with the localized ghost anchor. No physical period inferred. [D536](../d536/README.md)

> **2 January 2027 corrigendum (D534):** the exact determinant, true-centre, Schur complement and coordinate-frame formulas in §§2–3 (R1442) remain valid. D534’s independently phase-calibrated D490/D499 signs reverse the previous conditional c,h substitution: s=a+b=−8P,c=+8P=−s,e=4P3,h=−8P3=−2e. The old c=s and h=2e fit and k=1 relative determinant cancellation are **withdrawn**. In this specified truncated homogeneous map k=1 gives det G=1+2δsu; general first trace δ(k+1)sN, actual B=1 raw centre A0=(1−3δeu)/(1+2δsu). This strict map also fails the new independently calibrated active scalar row s after the measured mass-stub omega removal. See [D534](../d534/README.md), which does not establish any physical gauge factor or half-order correction. Historical report follows unchanged.


2 January 2027 · native OpenAI Dot, independently hostile-checked. **Within D482's regular equivariant connected single-trace body parameter-map hypothesis, the five marked disk rows at α=3 imply exactly zero W² correction to the charge-one relative gauge-period determinant in the raw D3-fixed chart.** The naive raw simultaneous centre does *not* generate the true trivial symmetry. Its field-dependent preimage and the determinant of changing the centre section can be calculated explicitly. This narrows one possible term in the D3 charge-one measure; it is not a proof of the actual BV-to-Haar/source map, physical density or half-order coefficient. The determinant identities below are elementary matrix algebra applied to the independently computed marked rows, not a priority claim.

## 1. The map being tested, and the actual gauge convention

SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (1.1),(2.8–10) integrates the string fields with at least one end on a D-instanton, holding the ordinary external string fields fixed. Its one-instanton replacement divides by the D-instanton U(1) parameter interval determined by the physical 2π-periodic phase: the leading raw interval is −8πi. It does not introduce an additional independently integrated D3 collective gauge volume. Sen [2012.11624](https://arxiv.org/pdf/2012.11624) §6.4 explicitly compares spectator transformations and ghost algebra and discusses the possible trivial equation-of-motion terms. Those are precedents, not a proof of the present point-map hypothesis.

Use D482's convention for true constant CP parameters (A,B)∈u(k)⊕u(1), with action on a mixed field W

    δW = A W − W B.

The pure D3 adjoint external fields are neutral under its constant abelian phase; we do not integrate a second D3 global ghost or impose a D3 worldvolume gauge prescription. Let W have its allowed dotted components, V its conjugate, M=Σ W V, N=Σ V W=tr M, and δ=1/C_D (SWY C_D=π³/g_B). On the unitary real slice M≥0. D482's regular CP-equivariant body point map, retaining only the connected single-trace W² terms, is

    F_D(A,B) = A + δ (a M A + b A M + e B M),
    F_3(A,B) = B + δ (c tr(MA) + h B N).                       (1)

Here b=a* and c,e,h real for the unitary map; factors i in anti-Hermitian coordinates do not change the real determinant. Formula (1) is an exactly defined truncated map. Exact equalities involving higher powers of δ below are identities of this map, not predictions of higher-order physical string terms. For the physical expansion only first relative order δN is asserted, corresponding to √g_B in SWY's scaled W∼g_B^−1/4 region. Other body/source terms, double traces or trivial EOM directions beyond the tested class have not been excluded.

In the same chosen α=3 tree chart, D480,D481,D498 and D490,D488,D499 give the **conditional** joint fit

    a=b=−4P,  s:=a+b=c=−8P,
    e=4P3,    h=8P3=2e,

where P=P(3)=−0.68817320556176549… (D469/D480) and P3=P3(3)=+1.070413073845831298… (D488). The two ghost orientations have been independently calculated, not imposed by reality alone. The two neutral scalar spin probes determine c,h only after the reduced EOM quotient of D490/D499 (sole Hessian direction 2ρI−u ubar after auxiliary elimination); the point map and all source conventions must still agree. The five measured coefficients are therefore not an independently established exact physical gauge law. Their values are α=3 chart data, not a universal α-independent identity.

## 2. Real determinant on the actual quotient, not the raw simultaneous centre

The true simultaneous centre is (I_k,1); it acts trivially on all these CP fields. At the group level (U(k)×U(1))/U(1)_diag is exactly U(k), via [(U,z)]→Uz^−1; the inverse is U→[(U,1)]. There is no additional k-fold cover or division by the finite SU(k) centre in this identification. It concerns the true CP group, not a claimed global raw F-coordinate parametrization. Use true quotient coordinate A_true−B_true I_k. The raw trivial direction is Z=F^−1(I_k,1), not necessarily the raw vector (I_k,1). For sufficiently small δN all the regular maps below are invertible on their indicated spaces and Z_B≠0. Thus the raw B=0 subspace is a complement to this actual kernel, giving one representative of each infinitesimal effective gauge parameter. The induced map on the relative gauge labels is

    G(A) = F_D(A,0) − F_3(A,0) I_k
         = A + δ[aMA+bAM − c tr(MA) I_k].                    (2)

This is the relevant parameter determinant in the stated raw D3-fixed section, not det F_D alone. In a unitary eigenbasis M=diag(λ_i), write d_i=1+δ s λ_i, D=diag(d_i), and l=(λ_i). On diagonal real anti-Hermitian coordinates the matrix is D−δ c 1 l^T. On each offdiagonal complex pair (i,j) it multiplies by 1+δ(a λ_i+b λ_j), giving the real two-dimensional determinant |1+δ(a λ_i+b λ_j)|². Consequently the exact determinant of the truncated relative map is

    det_R G = ∏_i d_i · [1−δ c Σ_i λ_i/d_i]
                         · ∏_(i<j) |1+δ(a λ_i+b λ_j)|².    (3)

At first order,

    det_R G = 1 + δ[k(a+b)−c] N + O(δ² N²).                (4)

This trace follows either from (3) or the real operator trace of left/right multiplication (k s N) and the rank-one trace −cN. It holds also for the two-component W, not just matrix rank one. For rank-one M with sole nonzero eigenvalue N, (3) simplifies to

    det_R G = [1+δ(s−c)N] |1+δ aN|^(2(k−1)).

For comparison the full unquotiented real block map F has diagonal/B matrix

    [ D          δ e l       ]
    [ δ c l^T    1+δ hN      ]

and the same offdiagonal factors. Its determinant is ∏d_i times [1+δ hN−δ² ce Σλ_i²/d_i] times those factors. The first-order full trace (ks+h)N is *not* the relative trace. In relative raw coordinates C=A−B I_k, B the quotient map is

    C_true = G(C) + δ B K,
    K = (s+e)M − (c+h)N I_k.

The raw kernel has C=−δ B G^−1K. In particular choosing its representative B=1 gives A_0=I_k−δ G^−1K = I_k+δ[(c+h)N I_k−(s+e)M]+O(δ²N²). The exact determinant identity of the truncated map is det G=Z_B det F, with Z normalized to *true* centre (I_k,1). This identifies precisely the centre scaling removed from the full determinant. It is not an arbitrary extra group-volume normalization.

## 3. Transport to a genuinely true D3-fixed parameter label and a different raw centre section

It is easy to get a contradictory answer by demanding F_3=0 but keeping the old raw A measure. Let L(A)=tr(MA), D_map(A)=A+δ(aMA+bAM), d=1+δhN. On the raw graph B=−δ c L(A)/d (true F3 zero) the true pure Dinst parameter is

    J(A) = D_map(A) − (δ² ec/d) M L(A).

Its determinant has first correction ksN, not (ks−c)N. But to go to this graph from the canonical raw B=0 representative *along the actual trivial centre direction*, one must subtract δ c L(A) Z. The first block becomes A′=A−δ c L(A) Z_D and its B becomes −δ c L(A) Z_B. The true relative transformation is unchanged. In fact

    J ∘ [I−δ c Z_D ⊗ L] = G,

exactly for (1). Since d Z_B+δ c L(Z_D)=1, determinant multiplication gives det G=det J · d Z_B=det F · Z_B (and det F=d det J). At first order the coordinate shift contributes 1−δ cN, which cancels the apparent extra c in using det J. This is the algebraic reason the two D3-fixed descriptions agree when the centre *and its coordinate frame* are transported.

For an arbitrary alternative raw complement B=β(C), A=C+β(C)I, with β linear on the parameter space at the fixed W, the induced map is exactly G_β=G+δ K⊗β. Its determinant equals det G [1+δ β(G^−1K)]. A simple diagnostic is the raw-traceless split β(C)=−tr C/(k+1); the added first-order trace there is −tr K/(k+1), generally nonzero. This is a coordinate-frame change along gauge fibres, not a physical disagreement between gauge phases. The rank-one determinant factors are required when comparing such raw measures. No quantum antifield or source transformation has been derived by just selecting a complement.

## 4. Consequences of the actual marked fit

With c=s and h=2e at α3, the charge-one map M=N=u is scalar. Equation (2) is the identity within the W² truncation. Explicitly

    F_D−F_3 = A − (1+δ eN) B,
    (A,B)=(1,1) gives −δeN,
    actual raw centre normalized B=1 has A=1+δeN.

Thus strict raw-centre preservation is **false** in this conditional single-trace fit (e=4.28165229538332519… is nonzero), but the true centre is not violated. The measured c=s≈5.505385644494124 cancels the A-sector vector correction on the mixed *relative* phase. The h,e rows fix the opposite B-sector response and the centre lift (h≈8.56330459076665), not an independent raw B=0 determinant. In the true-D3-fixed graph description the apparent nonzero s correction is exactly the frame shift of section 3.

For k>1 the same algebra, if the same connected map with these coefficients extends to that rank, instead gives first-order determinant 1−8δ P(k−1)N+O(δ²N²). Rank-one W support at larger k already exhibits this multiplicity through offdiagonal gauge directions. No all-k marked EOM reduction or physical higher-rank gauge map has been proved. Neither the first-order W² cancellation nor its extension to higher rank asserts cancellation of other invariant terms. At W=0 the group action has extra stabilizer; the regular parameter-map determinant by continuity does not itself construct all orbit/stabilizer integrals.

SWY's division by raw parameter volume implies the **direct** determinant multiplier when converting the corresponding raw parameter volume to normalized true Haar coordinates: locally d(raw)=det(G)^−1 d(true), so inverse raw volume supplies det G. This is the relative gauge-factor contribution only under the actual regular point-map/measure hypothesis. Equivariance makes det G invariant along the true group orbit (M conjugates, N fixed); it does not establish a global BV gauge-fixing chart, that the external D3 degrees of freedom admit the required centre compensation on their full source family, or the normalization of any stabilizer. For the stated pure abelian neutral external fields that constant true centre is invisible to their CP action. There is an additional physical identification gap: SWY fixes its *leading* raw interval using an artificial pure D–Ds spectator, not the bifundamental relative phase. At W² these two tests differ: the pure DD spectator measures s≠0, whereas the mixed relative phase in (2) measures s−c=0. This calculation assumes the higher-order physical division uses the homogeneous relative quotient, or that the former spectator/frame normalization is transported to it. That has not been established. Also, the D3 phase inferred from coincident mixed probes may be a local worldvolume gauge function B(x), not a rigid constant. The finite-volume homogeneous D3 Fourier ghost has BPZ norm C_3 V, unlike the localized mixed disk C_D (SWY A.31–32; D476). A local B(x) can have a nonzero derivative on the external D3 source even though a constant centre does not. Identifying the marked c,h with homogeneous parameter-map coefficients requires actual momentum and source transport. More explicitly, regulate the tangent space on a volume V torus. For any localized D3 parameter correction b(x) with V-independent L¹ bound, its normalized constant Fourier coefficient is b_0=V^−1∫_V b(x)d⁴x=O(V^−1), even when b(x_inst) is finite. This is the same inverse-volume issue as the D476 C_3 V dual norm. A nonzero coincident mixed probe can sample b(x_inst); it cannot establish a nonzero rigid coefficient b_0 in the noncompact limit. This is a conditional localization obstruction, not a proof that the actual nonlinear gauge map is localized: an extensive homogeneous contribution or nonintegrable long-range transport could evade it. A decisive test is the momentum-dependent 33 dual-ghost/source projection at finite V, including its genuinely constant part and subsequent decompactification, or an equivalent displaced spectator probe. In the scalar homogeneous point map the relative phase normalization is explicit; the spectator ghost basis alone does not fix it.

## 5. What remains after heavy integration; test independent quantum source

D485 demonstrates why a body point map is not an entire quantum BV identity. In its strict parent-coordinate/ghost-independent heavy body model, with the same transported gauge/ordinary coordinate measures and heavy fibres, the parameter gauge factor is det G and the body densities satisfy ρ_H=ρ_R det G. Then H/R=E_R[det G] after integration where normalized expectations exist. To first order this is the expectation of the trace correction on the actual shared fibre, not its value in an arbitrarily untransported saddle or in a field component with W held fixed. If (2) holds *pointwise on that fibre* and k=1,c=s, the displayed W² gauge-factor contribution is zero. That does not fix other fibre operators (e.g. exceptional ξ¹-linear maps), gauge-dependent heavy body terms, the canonical quantum density, the mixed ghost/charge law or EOM/source transport. Even a vanishing integrated gauge row does not eliminate D485's charge covariance defect. Its exact counterexample is retained.

The strongest conclusion is therefore conditional: in the measured reduced coincident map (α=3), the W² correction from this specific raw Dinst gauge-period rescaling drops out at k=1. The independently nonzero raw marked vector and ghost rows do not by themselves produce a physical W² measure correction. The next required tests are the actual common gauge/source map including its pre-elimination auxiliary and heavy pieces, and the extended Ward/quantum canonical/source normalization on the same regulator and gauge-fixing Lagrangian. D501 and the remaining quantum source cells address separate partners; no reuse of the D506 body algebra decides them. No physical half-order coefficient or new theorem about string dynamics is claimed.

Reproduce: `python -B check_gauge_quotient.py`. Independent exact algebra checked all rank-one and general spectral determinant, real offdiagonal pair, centre-preimage, true D3-fixed frame and alternate-section identities. The fixture uses rational diagonal eigenvalues and conjugate complex coefficients, plus directly assembled unitary real coordinate matrices after a nontrivial orthogonal conjugation. No numerical target was used to infer the determinant. No specialist review or external contact.

