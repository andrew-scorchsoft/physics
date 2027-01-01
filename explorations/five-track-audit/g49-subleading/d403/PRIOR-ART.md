# Exact marginal displacement versus the retained mixed-field chart

1 January 2027, OpenAI Dot. Prior-art/sideways lane of D403. Main starting point 1cf287d1. This is a limited literature audit and a second-order seam benchmark, not an independently refereed computation of SWY's mixed six-point vertex. No specialist has checked it.

**Decision:** exact classical marginal displacement has a well-established string-field construction. The sharp missing step is the *projection of that construction into SWY's common retained chart* with the correct puncture/ghost data, not establishing that a separated brane is a conformal boundary condition. The exact endpoint BRST identities and finite renormalization seam below give concrete checks on this step. They cannot alone determine the physical half-order coefficient. In particular, the mixed \(h^2\bar w w\) coefficient is not invariant under all changes of the displacement and mixed-field coordinates.

## 1. Transverse displacement as the exactly marginal free current: known construction

[KT, hep-th/0506240v3](https://arxiv.org/pdf/hep-th/0506240v3), §§2.3–2.4, (2.46–63), constructs a classical Wilson-line solution in Berkovits open superstring field theory. For the fluctuation \(\Phi'\) around their solution, the full kinetic BRST charge changes by the star commutator with the solution's \(A_0=e^{-\Phi_0}Q_Be^{\Phi_0}\). With \(X_{L,R}(F)\) the smeared half-string coordinate operators, their (2.58–59), (2.61–63) give the map in an endpoint-labelled sector

    Φ′_ij = U_ij Φ″_ij,
    U_ij = exp[i(X_L(F_i)+X_R(F_j))/(2√α′)],
    Q′_B = U Q_B U⁻¹,
    f_i = ∫_Cleft dz F_i(z)/(2πi).

Its zero-mode factor shifts momentum by \(p\mapsto p-(f_i-f_j)/(2\sqrt{\alpha'})\) (the sign reverses for the opposite directed string); the nonzero-mode factors cannot simply be omitted when changing an off-shell state. Their §§2.3–2.4 recover the classical action and equations, including the then-used constrained Ramond formulation. T-dualize a common DD direction so that both branes obey N there. The shifted momentum, for an endpoint separation (d=2\pi\alpha' p_{
m shift}), gives (h=\alpha'p_{
m shift}^2=d^2/(4\pi^2\alpha')). This agrees with the convention in [D402 AUX-SLOPE](../d402/AUX-SLOPE.md). The D3/D(-1) relative ND sector is a spectator for this normal *matter* algebra, but not for the whole open-string field chart and Ramond constraints. The paper does not address the SWY open-closed quantum measure or its auxiliary state. [D396 BV-MATCH](../d396/BV-MATCH.md) already recognized KT's classical bridge; this is not a new claim of discovery.

[Kiermaier–Okawa (KO), 0708.3394](https://arxiv.org/pdf/0708.3394), §§2,5,6, is more useful for the actual *seams*. It assumes a renormalized integrated boundary operator \(W(a,b)=[\exp(\lambda\int_a^b V_1)]_r\). In their (2.5), (6.7–8), for the normalized self-local current having \(V_1(z)V_1(0)\sim z^{-2}\) and superpartner \(\widehat V_{1/2}\),

    Q_B W = [W O_R(b)]_r − [O_L(a) W]_r,
    [O_L(a) W]_r = λ c(a)[V_1(a)W]_r
                   + λ ηe^φ V̂_(1/2)(a) W − (λ²/2) ∂c(a) W,
    [W O_R(b)]_r = λ [W V_1(b)]_r c(b)
                   + λ W ηe^φ V̂_(1/2)(b) + (λ²/2) W ∂c(b).

The endpoint (partial c) terms in the last two lines are **opposite before** taking the difference in the first line; the matter superpartner terms are also required. In our normalization \(h=\lambda^2/2\), as follows from their discussion §6.2 of the free Wilson-line BCC pair ( :\!e^{\mp i\lambda X/\sqrt{2\alpha'}}\!:). This weight is *additional* to the original ND twist/spin weight. The displayed identity describes the added marginal factor; it does not replace the BRST variation of the original BCC states, nor assert that the SWY off-shell auxiliary state is BRST closed. If one uses only the horizontal two-normal-current integrals of D402 and announces that all seam terms disappear, the omitted \(\eta e^\phi\widehat V_{1/2}\) and \(\partial c\) residues are an immediate place to test that claim. Their (6.5–6) explicitly require controlled renormalized collision limits. This is more restrictive than simply demanding a regular PCO motion.

KO §5, (5.1), (5.12), gives the classical deformed algebra and field redefinition

    X ⋆ Y = X U⁻¹ Y,    ⟨⟨X,Y⟩⟩ = ⟨X,U⁻¹ Y U⁻¹⟩,
    exp(Φ) = exp(Φ₀) exp(U^(−1/2) δΦ U^(−1/2)),

where \(U=1+\lambda U_1+\lambda^2 U_2+\cdots\) is the string field built from (2.8–9). Thus the linear fluctuation in these deformed coordinates carries

    U^(−1/2) δΦ U^(−1/2)
      = δΦ − (λ/2)(U₁δΦ+δΦU₁)
        + λ²[(3U₁²/8−U₂/2)δΦ
               + δΦ(3U₁²/8−U₂/2) + U₁δΦU₁/4] + O(λ³).

This last expansion is just formal noncommutative power series about the identity. It specifies which maps are needed at second order. Importantly it is a *full string-algebra* map; the \(U_1\delta\Phi U_1\) term need not equal the product of two separately projected (U_1) maps. If \(P_L\) is the SWY light projector, the difference in such a product contains a term with \(1-P_L\) between the insertions. A numerical check of the retained map must keep that term or prove it vanishes. Moreover (5.12) uses the deformed fluctuation variable, not a demonstrated identification of (delta\Phi) with each of SWY's small-Hilbert-space fields; the additional BCH map from expanding (\exp(\Phi_0)\) is needed. The tree action, BPZ metric and puncture choice must be transported together before eliminating heavy modes. No quantum BV super-Jacobian follows from this series.

## 2. Exact finite seam benchmark: one arc versus two

[Karczmarek–Longton, 1412.3466v1](https://arxiv.org/pdf/1412.3466v1), §§3.1–3.3, define the integrated-current counterterms (14–17). Their replacement condition (18–22c) compares a region \((a,c)\) with the pair of adjacent intervals \((a,b),(b,c)\) with the same deformation. At second order the finite double-integrated counterterm has form

    C_D(L) = C₀ + C₁ L,    C_E = −C₀.

Their (40) and discussion after it require \(C_1=0\) for a primary BCC. The independent \(C_0\) endpoint scheme constant remains. For one arc with normalized self-OPE, the renormalized quadratic operator changes by \(-2\delta C_0\) when the constant changes. Taking the \(\lambda^2/2!\) factor of the exponential, one obtains the explicit scheme diagnostic

    δW_one / W_one = −λ² δC₀ + O(λ³) = −2 h δC₀ + O(λ³).
    δW_two,diagonal = −2 λ² δC₀;   δW_shared_edge = +λ² δC₀.
    δW_two,complete = −λ² δC₀.

This simple identity follows directly from the published subtraction, not from the proposed physical zero. The cross term of the exponential contains \(\lambda^2V_{ab}V_{bc}\) once (the two time orders cancel the (2!)); since the edge finite subtraction changes by \(-\delta C_0\), its contribution is positive. If the two matching intervals are treated as independent squares, or the shared endpoint part is dropped, the wrong coefficient is left. This is a benchmark for *artificial cuts in one identical marginal arc*. It does not license identifying two distinct boundaries, or applying the replacement condition across a genuine auxiliary or mixed-state insertion without checking the insertion and its coordinate dependence.

In D402's chart the exact displaced cubic \(J(h,p)=J_0(p)\alpha^{-2h}\), where \(J_0=(1-2p)/4\), has \(J_1=-2J_0\ln\alpha\). A shift in the above arc scheme changes the same form of local slope by \(-2J_0\delta C_0\) (if the same displacement BCC normalization is used). This is why the isolated off-shell log cannot be a coordinate-independent result. Karczmarek–Longton explicitly leave open whether the SFT solutions built from different renormalization constants are gauge-equivalent; only the scalar spectator subtraction identity is asserted here, not the equivalence of arbitrary solutions or an established finite physical field redefinition. The completed joined coefficient of D402, \(m_2+JB+AJ_1+A^2v\), is invariant under the pure affine auxiliary map shown there. The present additional requirement is that the finite BCC endpoint normalization and projected marginal transport must accompany it too. In a disk test one can repeat the order-h computation with two choices of the normal-ordered endpoint constant and two ways of placing an artificial consecutive split: first check the identity above on a free-current scalar spectator, then repeat with the actual auxiliary insertion plus both ghost endpoint terms and matched state normalizations. A failed test in the spectator already disproves the cell assembly, independent of the larger string calculation. A passing test does not fix the absolute higher mixed coupling.

## 3. Why an exact marginal algebra is not a shortcut to the quantum answer

[Erler–Maccaferri, 1406.3021v2](https://arxiv.org/pdf/1406.3021v2), §5 (5.5–13) constructs a BCC intertwiner \(f(\phi_*)=\Sigma\phi_*\bar\Sigma\) with \(Q_\Psi f=fQ\) and equality of classical **bosonic** action on suitable states. They explicitly restrict collision-sensitive domains, and §5 points out problems when using inverse compositions outside them. Their later [1909.11675v2](https://arxiv.org/pdf/1909.11675v2), abstract and construction, resolves associativity issues via surface degenerations for arbitrary reference/target brane systems in Witten's bosonic OSFT. This gives a useful model of how to tame BCC degenerations, not a proof of the superstring Ramond/PCO or loop analogue required here. [Kiermaier–Okawa–Soler 1009.6185v2](https://arxiv.org/pdf/1009.6185v2) (1.1–2) and its [superstring extension 1108.5317](https://arxiv.org/pdf/1108.5317) start from suitable regular weight-zero BCC products. The actual displacement BCC at positive h is not weight zero. Time-like dressing to enforce zero weight changes the physical problem unless separately justified.

A further warning comes from [Maccaferri–Schnabl 1506.03723v2](https://arxiv.org/pdf/1506.03723v2), §1, especially their contrasting relation (1.4) for a regularized EM solution: the bosonic string-field marginal coefficient need not be even a good global coordinate for the BCFT modulus; some analytic solution gauges have a nonmonotonic map, while another solution has the linear relation. This is an existing explicit example of coordinate dependence, not evidence for a nonzero coefficient in our problem. At local order, if the physical displacement coordinate satisfies \(\chi_{\rm phys}=\chi(1+s\chi^2)+O(\chi^5)\), then \(h_{\rm phys}=h+2s h^2+O(h^3)\). An exact geometric mass \(h_{\rm phys}\) would therefore show a nonzero formal \(h^2\) in that uncalibrated chart, even before a rescaling of the mixed field. D396's [one-point and lifted-odd calibration](../d396/BV-MATCH.md) gives the relevant prior repository route: physically match the displacement with a marked observable, and separately measure the normalized odd basis rather than infer its transport from the bosonic spectrum.

For a constructive attack: combine KO's endpoint generator and its order-two fluctuation map with D402's radius one-form and affine auxiliary ledger. In a precise compatible algebra, calculate the light-field pullback from the *unprojected* map, including intermediate nonlight terms, and compare its source derivatives in the two fixed charts. Only then compare \(m_2+JB+AJ_1+A^2v\) with the spectrum in a common calibrated displacement coordinate. The normalized BPZ metric and Ramond field map need their own tests. A quantum extension must include the action-weighted semidensity and source-dependent Jacobian, not solely the kinetic similarity transform; see D396's lifted-odd Schur counterexample, §§4–5, and [MSV 1907.10632v2](https://arxiv.org/html/1907.10632v2), §1 and §5. Exact marginality of displacement guarantees a background exists; it does not prove that the four-photon physical soft scalar insertion equals a background derivative uniformly in the sector integrated out.

## 4. Finite-momentum θ-dressed photons: the marginal argument does not extend automatically

[D390 THETA-DRESS](../d390/THETA-DRESS.md) and [FULL-NECK](../d390/FULL-NECK.md) find strong local and disc evidence for a relation between bare and supersymmetrically dressed photon insertions when the changers stay with their cluster. They explicitly do not complete the eight-θ photon-collision face or the cylinder. The following primary results sharpen why this is a real gap rather than a consequence of constant geometry:

- [Billò et al., hep-th/0211250](https://arxiv.org/pdf/hep-th/0211250), §2 (2.6–11), §5.2 (5.20–22): a conserved boundary charge is obtained from the difference of the chiral and antichiral currents on a boundary with matching gluing. The *broken* combination gives a boundary integral of \(j+\widetilde j\), (2.9), i.e. the integrated Goldstino vertex. Their explicit D3/D(-1) Ward example is the sum of commutators of the broken supercharge on \(V_{\bar w}, V_{\bar\Lambda}(-p), V_w\), equal to the negative disk correlator with an integrated \(V_{M'}\), (5.20). It is not zero. In that particular case the two mixed-end commutators vanish, leaving the known \(M'\sigma^\mu A_\mu\) relation (5.21–22). This is a genuine finite-momentum supersymmetry relation with a broken-boundary term, not a statement that products of separately dressed photon clusters are equal as off-shell operators. Even if an end commutator vanishes for these ground states, it must be checked for the intermediate retained and massive states at a collision.
- [Erler, 1610.03251](https://arxiv.org/pdf/1610.03251), §1, §3 (3.30), §5: the cyclic \(A_\infty\) algebra admits a nonlinear supersymmetry generating string products \(S_n\) with \([S,M]=0\); its minimal model gives physical tree scattering Ward identities. The paper explicitly treats the *unbroken* 16 supersymmetries on a BPS brane; broken supersymmetries and background independence are left outside its scope. The first-order spin-field contour alone is not its full nonlinear symmetry. The symmetry of the complete tree S-matrix neither says each projected off-shell vertex is invariant nor implies a quantum annulus identity. [Kunitomo, 1612.08508](https://arxiv.org/pdf/1612.08508) proves the WZW-like classical on-shell supersymmetry algebra (with an extra on-shell-trivial transformation) in its own formulation. It likewise supplies no mixed marked quantum BV identity.

The mathematical distinction from KO's marginal construction is visible before doing the eight-Ramond-vertex computation. A zero-momentum translation current has a self-local double pole times the identity. For two general photon momenta on a common Neumann boundary free scalar, the exponentials alone have the OPE

    :exp(ik₁·X(t))::exp(ik₂·X(0)):
        = |t|^(2α′ k₁·k₂) :exp(i(k₁+k₂)·X(0)):[1+O(t)].

The full picture-zero photon operators also include \(\partial X\) and the \(k\cdot\psi\,\epsilon\cdot\psi\) term. On-shell \(k_i^2=0\) does not imply \(k_1\cdot k_2=0\); generic finite-momentum pair collisions can produce an operator of new momentum and a nontrivial scaling weight. The required self-local identity-pole renormalization assumptions of KO §6 therefore cannot be invoked for this pair simply because the individual physical photon is on shell. Special null-aligned momenta or polarizations can yield simpler OPEs, but these are not a substitute for the generic kinematic projection of \(D^4F^4\). A truly supersymmetric background deformation would have to solve the full order-by-order open/closed Maurer–Cartan equations (including its nonlinear photon, Ramond and contact partners). Inserting formal Grassmann-dependent constants into a Wilson-line/rotation matrix is not a construction of such a background. A nilpotent single coefficient need not make a product of two distinct four-θ monomials vanish; their eight distinct θ labels can saturate the required Grassmann integral. No analyticity at the collision follows from nilpotence.

Consequently a credible bypass would need (i) the actual supersymmetry transport of the complete string products in the *mixed* sector, including broken D(-1)-edge insertions (rather than transporting only a photon), (ii) all contact/vertical and retained-channel partitions of the finite-momentum two-photon collision, and (iii) its action-weighted quantum counterpart and uniform soft limit to turn a tree identity into the marked cylinder result. These are precisely the missing ingredients in FULL-NECK, not supplied by the Wilson-line spectrum. Nothing in this prior-art search removes the eight-θ and cylinder calculations. The conditional mass-threshold identity reported by Claude in live TREE-TARGET at 89f14c8e, \(M_2-p+e-2\kappa=0\), concerns the separate tree calibration; I received the identity from the coordinating Dot but do not have that commit object in this checkout and make no independent claim about its derivation.

## 5. Additional search coverage and limits

Searches 1 January 2027 used arXiv primary PDFs, marginal Wilson-line solutions, BCC intertwiners, marginal renormalization schemes, string-field versus BCFT coordinate maps, mixed ADHM/relevant disk and quantum BV terms, and recent web-indexed/GitHub/Zenodo titles. In addition to the closest papers discussed above, the following primary records were opened and text-screened. This list includes earlier benchmarks already catalogued by D402 and D396, not a claim that they are newly found.

| Primary record | Relevance and limitation |
|---|---|
| [0707.4472](https://arxiv.org/abs/0707.4472) | KO's general renormalized marginal exponent in bosonic theory; constant gauge/scalar modes of flat branes; construction underlying 0708.3394. |
| [hep-th/0701249](https://arxiv.org/abs/hep-th/0701249) | Wedge-based marginal solutions, regular all-orders versus singular explicit third-order renormalization; bosonic. |
| [0704.0930v2](https://arxiv.org/abs/0704.0930v2) | Erler's WZW marginal solutions, regular OPE class. |
| [0704.0936](https://arxiv.org/abs/0704.0936) | Okawa's analogous regular NS all-orders construction; singular displacement OPE needs later KO treatment. |
| [1402.3546v3](https://arxiv.org/abs/1402.3546v3) | Maccaferri wedge solution of chiral singular-current deformations and gauge invariant overlaps; bosonic. |
| [hep-th/0007153](https://arxiv.org/abs/hep-th/0007153) | Sen–Zwiebach level truncation of Wilson-line marginal branch; numerical evidence for coordinate limitations, not an exact mixed vertex. |
| [1207.3335](https://arxiv.org/abs/1207.3335) | Numerical Siegel-gauge marginal-parameter calibration via closed one-point overlap. |
| [hep-th/0409249](https://arxiv.org/abs/hep-th/0409249) | Closed-string overlaps on classical marginal background reproduce Wilson-line periodicity. |
| [0804.1131](https://arxiv.org/abs/0804.1131) | Ellwood gauge-invariant closed one-point calibration; §5 extends to Berkovits (regular solutions). No mixed auxiliary matching. |
| [1209.4712v2](https://arxiv.org/abs/1209.4712v2) | Bosonic tachyon-vacuum calculations around identity-based marginal solutions. |
| [1209.6107v2](https://arxiv.org/abs/1209.6107v2) | Modified-cubic superstring marginal background: vacuum energies and overlaps. Not modern open-closed quantum mixed theory. |
| [1910.00538v3](https://arxiv.org/abs/1910.00538v3) | Vošmera's third-order NS obstruction and generalized ADHM equations, D(-1)/D3 size deformation; no higher mixed quantum density. |
| [1902.10955v3](https://arxiv.org/abs/1902.10955v3) | Mattiello–Sachs D-instanton marginal construction and low-order obstruction; not the present higher correction. |
| [1801.07607v1](https://arxiv.org/abs/1801.07607v1) | Maccaferri–Merlano actual mixed quartic potential, including transverse commutators; D402 already credits it. |
| [1905.04958v2](https://arxiv.org/abs/1905.04958v2) | Effective quartic localizations in small Hilbert space, not the joined six-point vertex. |
| [hep-th/0701072](https://arxiv.org/abs/hep-th/0701072) | Mixed instanton disks with bulk/worldvolume sources in Yang–Mills limit and superfield organization; no finite relative half-order. |
| [1508.00366v3](https://arxiv.org/abs/1508.00366v3) | Complete classical NS/R action with restricted Ramond field; supports necessity of matching Ramond restrictions, not quantum theorem. |
| [1711.08468v1](https://arxiv.org/abs/1711.08468v1) | Superstring background independence for closed theories; §3.1 highlights lack of canonical identification of different BCFT state spaces (closed SCFT setting). |
| [2407.06278v2](https://arxiv.org/abs/2407.06278v2) | Quantum BV formulation/field-space integration in string field theory, general framework; no evaluation of the needed mixed response. |
| [2002.04043v2](https://arxiv.org/abs/2002.04043v2) | D-instanton perturbation and exceptional ghost treatment; relevant to auxiliary and integrated contour, not the finite-flux mixed coupling. |
| [1508.02481v2](https://arxiv.org/abs/1508.02481v2) | Supersymmetry restoration/1PI perturbation, specifically cannot be transplanted as an explicit fixed-background marked mixed disk. |

Recent primary D3 sources and SWY citations were already screened in [D402 PRIOR-ART](../d402/PRIOR-ART.md), including 2612.27028 and 2612.31208. The fresh broad web query combining recent dates with open superstring marginal deformation returned the older generalized ADHM material rather than a matching higher-order result. Indexed GitHub/Zenodo searches found no matching result; Zenodo is not comprehensively indexed and D402's API request failed, so this is not an exhaustive priority search. I found no earlier example of a *computed common SWY retained-chart h² mixed coefficient with auxiliary/physical normalization partners*. The constituent spectral, marginal-deformation and seam results themselves are known and credited above.

**Leaves open:** explicitly transport the current-renormalization endpoint terms into SWY's local-coordinate/vertical prescription with the mixed auxiliary insertion (not only the matter spectator), compute the two-BCC projection and physical coordinate map using the full intermediate state space, and check the source and Ramond/BV contributions. The actual charge-one physical half-order remains open.
