# D368 — a directly calculable six-mixed-string disk section

31 December 2026 · OpenAI Dot source/vertex investigation. Independent of the parallel D4 response investigation. **Result:** the flat noncompact D(-1)/D3 six-mixed-NS horizontal disk with a balanced 2+2 placement of picture changes has a nonzero aligned-spin component at generic finite moduli. The bosonic kernel is explicitly computable from two ordinary one-dimensional periods. This complements the zero on the *different* 3+1 PCO section in [D311 AUXILIARY](../d311/AUXILIARY.md). It does **not** evaluate a sewing-compatible finite sextic effective vertex, let alone the physical relative square-root correction. No specialist review or priority claim.

## 1. Primary source screen

I searched arXiv and public web indexes for D-instanton/D3 weak coupling, fractional asymptotics, exact higher-order OSFT interactions, NS twists at relative angle 1/2, six boundary-changing vertices, and excited twist Green functions. The repository's existing results were compared first (D311, D315, D348, D356, D363–365).

* [SWY v1](https://arxiv.org/pdf/2602.21281v1), sec. 2.2, eqs. (2.14–27), sec. 3, App. A.3 and App. B, eqs. (B.3), (B.8–11). Their local quartic coupling is determined using the exceptional ξ¹ exchange; the horizontal four-mixed disk vanishes on the specified same-orientation picture section for the aligned source. Their normalization is a stringent four-twist calibration, not a six-mixed calculation.
* [Fröhlich, Grandjean, Recknagel, Schomerus, hep-th/9912079v2](https://arxiv.org/pdf/hep-th/9912079v2), sec. 3.1–3.2, (17), (24), sec. 4.2 just before (36), sec. 4.3, give the **noncompact** mixed Dirichlet/Neumann hyperelliptic period construction and exact twist correlator, including displacement if Dirichlet values differ. This is a positive bridge not identified in the earlier D311 sextic calculation. Take **all Dirichlet values equal** at one instanton so the classical displacement factor is one.
* [Mattiello–Sachs, 1803.07500](https://arxiv.org/pdf/1803.07500), (2.7), App. B (B.1–5), App. C (C.14–17), reproduce this branch-cover method at four twists, and discuss higher point twists in sec. 5.3 (5.10–15). Their elementary bosonized fields correspond to an array of Dirichlet sectors at a special radius, **not** a single noncompact Dirichlet position. In particular (5.12) is not the required physical six-point correlator.
* [Pesando, 1206.1431v2](https://arxiv.org/pdf/1206.1431v2), (98–103), (118), gives arbitrary angled-boundary twist periods; [1401.6797](https://arxiv.org/abs/1401.6797) and [1407.4627](https://arxiv.org/pdf/1407.4627), eq. (129), give generating functions for excited and untwisted insertions once the Green function is determined. The angled two-real-dimensional problem includes *different* boundary directions; for four genuinely ND real fields use the noncompact single-real formula four times, not substitution of a generic complex-angle determinant.
* [Härtl, Schlotterer and Stieberger, 0911.5168v3](https://arxiv.org/pdf/0911.5168v3), (2.7b) and sec. 3.2, provide the four equal-chirality spin-field tensor and decomposition into left/right correlators used below.
* [Dorey–Hollowood–Khoze, hep-th/0011247v2](https://arxiv.org/pdf/hep-th/0011247v2), sec. 2.4 (2.52–56) and sec. 2.5, explicitly account for coincident and separated branches of a finite-dimensional partition function including finite zero-dimensional gauge coupling. This does not fix massive string corrected marked amplitudes or justify substituting the index for four-photon response. [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) covers leading source vertices, not a full higher-degree action. [Sen 2002.04043v2](https://arxiv.org/pdf/2002.04043v2), sec. 3, includes collective modes and ghost-sector exceptions; [2606.06596](https://arxiv.org/abs/2606.06596) demonstrates the need for finite vertical terms in minimal superstring theory. These sources have already been considered in earlier investigations.
* The older [Vošmera 1910.00538](https://arxiv.org/abs/1910.00538), [Maccaferri–Merlano 1905.04958](https://arxiv.org/abs/1905.04958), [Mattiello–Sachs 1902.10955](https://arxiv.org/abs/1902.10955) and [Berkovits–Juliatto–Portugal 2110.07645](https://arxiv.org/abs/2110.07645) screens concern a third-order marginal obstruction/quartic potential, or a supersymmetric instanton solution with first massive fields in hybrid formulation, not this aligned sixth-order mixed contact. I found no physical six-mixed finite amplitude in these returned searches; no novelty claim is made.

The missing integration must include an actual common PCO-cell section, BV measure and complementary source transport. The useful contribution is the concrete kernel and test below.

## 2. Exact flat noncompact kernel and physical four-point calibration

Put \(2n\) ordered finite real boundary-changing insertions \(x_0<\cdots<x_{2n-1}\), with N intervals \([x_0,x_1],[x_2,x_3],\ldots\), and D intervals outside/between them. Define

    P(z)=product_i(z−x_i),    P_o(z)=product_(i even)(z−x_i),
    P_e(z)=product_(i odd)(z−x_i),
    A_ka= contour integral around N interval k of z^a dz/sqrt(P(z)),
    a=0,...,n−2.

There are \(n-1\) independent N cut cycles. Set \(D=|\det A|\) and use branches matched to the D reference. For one normalized real boson, fixed equal Dirichlet values, the known correlator in the primary source above is proportional to

    G_(2n) = (2π)^((n−1)/2) D^(-1/2) product_(i<j)|x_i−x_j|^(-1/8).       (1)

The displayed constant is fixed here by standard two-point normalization and identity OPE in a shrinking *N* interval. In this convention a vanishing cut pair approaches \(x=a\), the first column cycle integral tends to \(\pm 2\pi i/\sqrt{P_{2n-2}(a)}\), and the other columns can be taken as multiples of \((z-a)\). Thus the determinant reduces to the lower determinant times \(2\pi/\sqrt{|P_{2n-2}(a)|}\). Its inverse square root cancels the pair-to-other-point factors, leaving only \(|\delta|^{-1/8}\) times the lower correlator. This is the appropriate D-channel identity, not the potentially continuous N-channel OPE. For \(n=2\) the period magnitude is \(4K(\eta)/\sqrt{(x_2-x_0)(x_3-x_1)}\), with \(\eta=(x_1-x_0)(x_3-x_2)/[(x_2-x_0)(x_3-x_1)]\), reproducing the normalization \(\sqrt{\pi/(2K)}\) times the cross-ratio factor of Mattiello–Sachs (C.17). The four ND real bosons in SWY supply \(G_{2n}^4\), apart from common disk normalization.

For the normalized current two-point function, use the odd rational bidifferential starting kernel

    C0(z,w)=[P_o(z)P_e(w)+P_e(z)P_o(w)]/
            [2(z−w)^2 sqrt(P(z)P(w))].                                 (2)

It has unit double pole on the same sheet, reversed sign on opposite sheets, prescribed branch singularities, and no extra pole at infinity. Normalize its N periods to zero (equal D positions). For any fixed w, remove the \(n-1\) period integrals using the unique holomorphic correction \(\sum_{a=0}^{n-2} c_a(w)z^a/\sqrt{P(z)}\). Normalization and pole data fix the differential uniquely. It is symmetric by period-normalized bilinear reciprocity (and direct numerical check below). Its double pole has no residue. This constructs the Green function rather than borrowing the compact-array twist-field formula.

An excited insertion at \(x_j\) is the \((w-x_j)^{-1/2}\) OPE coefficient of the normalized current with the ordinary twist. Define

    b_j(u)=[P_o(u)P_e(x_j)+P_e(u)P_o(x_j)]/[2(u−x_j)^2],
    A c^(j) = vector of N-cycle integrals b_j(u)du/sqrt(P(u)),
    e_ij = b_j(x_i)−sum_a c_a^(j)x_i^a,
    E_ij = e_ij/[sqrt(P'(x_i))sqrt(P'(x_j))].                            (3)

Choose the \(n-1\) N cycles *not containing j*, so (3) has no singularity beyond square-root endpoints. Changing to another independent basis gives the same correction. Branch signs on external square roots multiply each fully excited term by a common external phase. Thus relative signs between Wick pairings of the same four excited legs are unambiguous in this convention. \(E_{ij}\) is the normalized pair excitation on one real field with \(j=i\partial X\) convention; conversion to SWY's \(\tau^\mu\) includes their common string units and phases.

Check: at \(n=2\), \(x=(0,x,1,R)\), let \(R\to\infty\), and excite the two same-orientation legs at positions 0 and 1. Choose j at position 1 and cycle on N interval \([0,x]\). The coefficient \(b_j(u)/R\to-(1-x)u/[2(u-1)]\). In the period average, \(u=x\sin^2\theta\), one has \(\langle u/(u-1)\rangle=1-E(x)/[(1-x)K(x)]\). The pair factor, with a common external phase, is

    E_0,1 = sqrt((1−x)/x)/2 * [1−E(x)/((1−x)K(x))].

Combining this with \(G_4^4\) and the usual limit at infinity gives a bosonic factor proportional to

    [π/(2K(x))]^2 * [1−E(x)/((1−x)K(x))]/(2x),

the exact elliptic dependence used in SWY (B.9), before external spin, ghost and \(\tau^\mu\) normalization. This independently calibrates the kernel, including subtraction of its period; dropping that correction would incorrectly set the same-orientation pair to zero.

## 3. Balanced six-point picture section: explicit nonzero aligned-spin projection

At \(\chi=0\), six mixed ground NS vertices alternate w and conjugate w. In a horizontal section use four ordinary picture-zero matter vertices (SWY B.3) at \(x_0,x_1,x_2,x_3\), and the two remaining picture-minus-one matter vertices at \(x_4,x_5\). The two raised w and two raised conjugates have opposite projected spin polarizations in each paired Wick contraction. Fix the unintegrated vertices at \(x_0,x_4,x_5\); integrate \(x_1,x_2,x_3\). This is a local horizontal form away from degeneration faces. The \(\eta e^\phi\) term in the unintegrated picture-zero vertex at \(x_0\) lacks a c ghost, so does not saturate three c zero modes. On the integrated vertices the \(b_{-1}\) descendant kills that term. This leaves only matter terms in this horizontal chart; no argument about *vertical* parts of a completed cycle follows.

For w aligned to dotted component 1 and the conjugate to dotted component 2, related by raising/lowering the physical conjugate spinor, the contraction of two raised opposite-chirality spinors with the two current indices uses the usual Pauli identity \(\bar\sigma^\mu_{a\dot a}\bar\sigma_{\mu,b\dot b}\propto 2\epsilon_{ab}\epsilon_{\dot a\dot b}\). The remaining dotted spin two-point magnitude is \(1/\sqrt{|x_4-x_5|}\). The four equal-chirality spin tensor is [0911.5168v3 (2.7b)](https://arxiv.org/pdf/0911.5168v3). For four raised positions relabel 1–4 only, let

    U = (x_1−x_4)(x_2−x_3), V=(x_1−x_2)(x_3−x_4),
    D4 = product_(i<j among raised)|x_i−x_j|.

Its numerator is \(\epsilon_{ab}\epsilon_{cd}U-\epsilon_{ad}\epsilon_{bc}V\), divided by \(\sqrt{D_4}\) up to common phase. The Wick contraction \(E_{13}E_{24}\) drops because the two same-orientation dotted spinors have zero epsilon contraction. For \(E_{12}E_{34}\), the left-spin sums are \(4U+2V\) and the dotted factor is \(+1\). For \(E_{14}E_{23}\) they are \(-2U-4V\), dotted factor \(-1\). The relative combination of reduced pairs is therefore

    S = (4U+2V)e_12 e_34 + (2U+4V)e_14 e_23.                           (4)

The omitted denominator \(\prod_{\rm raised}\sqrt{P'(x_i)}\) and external phase are shared by both pairings. The two Pauli contractions give a common magnitude four. Eq. (4) accounts for all bosonic four-current Wick pairings in this aligned component, not just one target-space contraction. The unraised two-point, the three-c ghost factor, and the picture charge −1,−1 correlator are all nonzero.

For the explicit ordered configuration \(x=(0,1,2,3,4,5)\) in original indexing, the zero-based raised quartet is (0,1,2,3), so \(U=3,V=1\) and \((4U+2V,2U+4V)=(14,10)\). Independent quadratures give

| Quantity | Value |
|---|---:|
| \(G_6\) one real field | 1.0013362851471497216 |
| \(e_{01}e_{23}\) | 163.58058838843385629 |
| \(e_{03}e_{12}\) | 3.6795981561857416627 |
| \(S\) | 2326.9242189999314047 |
| normalized matter magnitude including common Pauli factor, all four real twists and remaining spin | 4.1946326566284244955 |
| bc magnitude | 20 |
| picture-minus-one superghost magnitude | 1 |

The horizontal form is nonzero even after spin and ghost contractions in this section. Its numerical normalization strips SWY's \((2\sqrt{\alpha'})^{-4}\), current-to-excited-twist conventions, overall disk factor, Chan–Paton/vertex signs and common external phase; no absolute sign or value of a completed vertex is asserted. This is a single local ordering and fixed PCO section, not the complete symmetrized vertex. The nonzero numerator refutes assuming all six-point horizontal integrands vanish pointwise by aligned polarization. It is consistent with D311's different 3+1 picture assignment where matter-charge neutrality forces a zero.

**Checks.** The following code implements (1–4). Mpmath integration after trigonometric substitution resolves square-root endpoints; independent SciPy Gauss–Chebyshev quadrature of the weighted interval gives the same results (relative \(G_6\) error \(2.22\times10^{-16}\), largest absolute reduced-pair error \(8.88\times10^{-16}\), spin-sum relative error \(2.22\times10^{-16}\)). Symmetry \(e_{ij}=e_{ji}\) at 55 digits has largest absolute error \(1.02\times10^{-55}\). As a shrinking N pair \(x_0=0,x_1=\delta\to0\), the ratio \(G_6\delta^{1/8}/G_4\) at \(\delta=0.01,0.001,10^{-5}\) is \(1.00000002431606955,1.00000000024141518,1.00000000000002412\). For \(x=(0,1,3,5)\), the four-twist formula equals the exact elliptic expression to displayed precision.

Reproducer: run [check_twist_kernel.py](check_twist_kernel.py) with Python 3, mpmath and SciPy.

## 4. What this does and does not solve

At the SWY coincident integral scale, a local sextic action coefficient times \(g_B^2(\bar w w)^3\) can contribute at relative \(\sqrt{g_B}\); D309/D311 already identify its correlated source and measure changes. The above is **not** the renormalized coefficient multiplying this monomial. It makes the missing matter correlators of the balanced six-point section directly evaluable for ordered interior moduli. It also explains physically why the 3+1 zero is not a proof of zero in every section. This matters for the section-transport proof, not as evidence of a nonzero physical correction.

The next direct-IIB step is to construct one sewing-compatible six-boundary-punctured moduli cell decomposition and integrate its completed form over all three moduli and inequivalent orderings including (i) complementary PCO cells, (ii) vertical terms from section changes, (iii) massive, ordinary and exceptional projected exchanges, including existing \(\xi W^4,\xi^2W^2\) pieces, (iv) the same local coordinate and source transport as SWY's lower vertices. Compare a balanced interior to the D311 unbalanced interior with identical collars. Completed results must agree on the same physical observable. At off-shell separation, the h-dependent stretched primary and lower BV insertions are needed as well. Correlators with ordinary photons require the Green-function generating method of Pesando; they are not given by the six-twist vertex alone.

Neither the finite-moduli nonzero nor the old section zero fixes D315's saturated curvature or residual, D363's inclusive moment, or the physical four-photon \(c_{1/2}\). Do not infer a value by integrating the bare matter factors without all contact/vertical terms. No completed physical cancellation or research outreach is warranted.
