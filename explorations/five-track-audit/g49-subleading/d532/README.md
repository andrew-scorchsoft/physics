# D532 — common mass-stub trivial symmetry and the transported phase-patch contact

> **2 January 2027 cross-reference (D534):** the finite transported phase-patch result and omega generator derived below are unchanged. Historical §4 references to D506 c=s and s−c=0 predate the independent retained-cut phase correction. [D534](../d534/README.md) gives corrected c=−s,h=−2e and an actual raw active scalar rate equal to pure-DD spectator s after removing the known mass-stub omega, not the strict homogeneous-map prediction 2s. No physical phase-patch or H2 identification follows. The original proof and source caveats remain verbatim.


2 January 2027. **A single, regular weight-six trivial BV generator on the actual retained bosonic charged pairs reproduces both known D529/D530 mass companions. In the finite leading SWY charge-one integral, its active-mixed part has an exact nonzero response if the phase-patch partition is frozen, and zero response if the full patch and physical mark are co-transported.** This is a direct test of a particular omega transformation of the real leading model, not a derivation of the actual MSV gauge-divided contour, the physical spectator normalization, or H2. No assertion of priority for BV or gauge-slice covariance.

Primary conventions: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.8–18),(2.26),(3.3),(3.7),(4.2),(4.10–13), Appendix B.1; Sen [2012.11624](https://arxiv.org/pdf/2012.11624) §6.4, including the trivial-symmetry caveat, [2101.08566](https://arxiv.org/pdf/2101.08566) (3.13–16); MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §4. The concrete microscopic inputs are D529/D530, not a fit of a free generator to a protected coefficient. Compare D466's external-coordinate transport, D528's ghost-frame map, D506's conditional reduced homogeneous fit, D508's momentum-resolved source, and D502's period referee.

## 1. Actual-field common omega candidate and its required partners

Write each Euclidean normalized charged complex boson w=x+iy, with no sqrt(2) in this real-coordinate convention. J is the real constant antisymmetric matrix with J(x,y)=(-y,x). The positive-charge mixed field W=E03 has leading physical phase vector J W in real notation. The pure DD calibration z=Es0 of D530 has negative charge, hence -J z. Replace the raw string gauge parameter by its leading normalized angle (SWY dϑ=-4i dϑ0); c in this section denotes the odd ghost of the normalized real angle. This change accounts for D529 r0=-1/4 and D530 r0=+1/4 in the *raw* convention. Spectator conjugates are included in the same real pair, not a second independent charge.

Let L=log α. The actual D529 F term is barW M_F W in the Euclidean exponent and the actual D530 triplet term is barz M_trip z with M_trip,μν=+i ηbar^a_μν (barW τ^a W)/(8C_D) on z=Es0. The repeated coefficient in the two raw laws is -2L times r0 and the corresponding actual mass matrix. Both masses are Hermitian on the physical real flux/collective chart, or complex polynomial continuations thereof. Since ∂barw=(∂x+i∂y)/2,

    -2L i M_F W = -L J ∇_W S_F,
    +2L i M_trip z = +L J ∇_z S_trip.

This suggests the following **one** regular CP and rotation invariant generator on the real charged bosonic variables X=(W,z):

    K = (c/2) Ω^{ij} X_i* X_j*,  Ω=L diag(J_W,-J_z).        (1)

Here use the dimensionless action exponent S_E. In a uniform-coupling formal convention write X_formal=sqrt(g) X and S_E=S4(X_formal)/g (constant kinetic-normalization factors can be included in this scaling). Then sqrt(g) ∂_X S_E=∂_(X_formal) S4, so the normalized real law δR=-Ω∂_X S_E becomes the same -Ω∂S4 in formal fields. The corresponding formal weight-six polynomial is the ordinary c w* barw* and c z* barz* generator, carrying any fixed kinetic-normalization factors in Ω; we do not assume the blind engine's unnormalized components equal SWY's variables. No inverse h, F or D, singularity at coincidence, or new spectator state is needed. X even, X* odd, c odd, K odd of ghost number -1. With even fields of weight 1 and antifields of weight 3 in D502, it has weight 6. In a flat canonical BV density ΔK=0 exactly: no unstarred X or c* enters (1). The two real charge sectors are block diagonal; there is no W*/z* mixed CP violation.

For the canonical bracket (X,X*)=(c,c*)=1, use the **active pullback** S' = S+(S,K), O'=O+(O,K) to first order (inverse/new-coordinate convention uses -K). The right Hamilton flow gives

    δX^i=-c Ω^{ij} X_j*,  δc*=-(1/2) Ω^{ij} X_i*X_j*,
    δX*=δc=0.                                               (2)

The quantum correction -g ΔK vanishes; the ordinary body and ghost c are unchanged on the zero-antifield slice. A leading antifield gauge term X* R c acquires δR=-Ω∇S_E from its body derivative; the original c-linear gauge terms cannot generate c². This gives the two measured rows above with the exact sign, and also the following *predicted* additional companions from the full leading action (not separately established microscopic rows):

* Active W law has the scalar mass and quartic derivative -2L i(h+2a u)W, u=barW W, S_even=h u+a u²+barW M_F W. It also has the actual fermion Yukawa derivative -2L i∂barW S_Yuk. The conjugate has opposite charge and right derivative. This is not just the isolated c(FW)W* term.
* The spectator law has +2L i h_s z and the full physical reduced bilinear action Hessian, including the signed D530 triplet. In the Hubbard extension this means the actual conditional D matrix, not a literal external D string state. D530's marked Gaussian contact still applies.
* In the extended action, (2) transports all terms including S_{c*}δc* (e.g. supersymmetry-ghost closure) and field derivatives of antifield/source terms. At γ=0 the one-ghost block has no extra body term. This does not assert that the physical supersymmetry or all remaining weight-six terms actually equal (S4,K).

The actual B.1 separated cube r(h)=r0 exp(-2Lh) independently supports both mass derivatives. This is **not** D466's ordinary external-radius rescaling. Any equivariant body map X'=f(X) induces f_* T=T in its new variables and cannot change a strict phase law by the nontrivial mass correction. D466's Berezinian (even/odd fields), kinetic and source transports are separately needed when changing such external coordinates. Nor is (1) D528's ghost-frame rescaling. The candidate (1) leaves the real normalized ghost unchanged. It reproduces the two measured raw tensors within the specified leading action with the same L; reversing it removes both together, but does not prove that it is the full actual string-vertex canonical map.

## 2. Actual active gauge patches: explicit missing overlap contact

Consider the leading real W contour W∈C², with phase exp(iθ) of period 2π. On u>0 the action is free; the quotient is covered by the two ordinary phase sections

    f_i=y_i=0, x_i>0,  w_i=x_i+iy_i,
    θ_i=|w_i|²/u,  θ_1+θ_2=1.

The θ_i's are partition weights, not the phase angle or supersymmetry ghost. Each patch fixes a unique phase where w_i≠0, and the leading FP determinant df_i·T=x_i>0. One need not choose a singular global phase. At its missing locus w_i=0, θ_i vanishes for u>0. Use a radial cut u≥ε first and take ε→0. Let ρ(W,χ) denote the physical body density times a gauge-invariant mark, with odd integrations either carried formally or saturated. The simultaneous phase rotation of charged odd variables has unit Berezinian (opposite CP partners); after their formal or saturated integration the same ordinary phase Jacobian applies. The quotient measure gives for each invariant test B_i

    ∫_{slice i} dx_i d²w_j x_i B_i = ∫ d⁴W/(2π) B_i.

In the nonminimal BV sector use the usual linear gauge fermion Ψ_i=barc f_i (barc odd, b even); integrate b to impose the slice. Set antifields X*=barc df_i, c*=0. Then K|_{L_i}=0 by barc²=0, and (2) is tangent to this gauge-fixing Lagrangian: δx_i=-L barc c, δX*=δc*=0 there, other coordinates unchanged; its induced Berezinian is 1. For active pullback the leading gauge term barc c x_i changes to barc c (x_i-L∂xi S_E). Choose the Berezin orientation ∫barc c=-1 so ∫e^(-barc c m)=m. Transport of a physical mark O via (2) is O'=O-L barc c ∂xi O, yielding +L∂xi O after ghost integration. This distinction is necessary even for Grassmann-saturated source marks: the derivative of the full saturated density includes both the original variation of S_E and the source variation.

With θ_i improperly frozen, the linear contribution from the transformed action and physical mark is exactly

    δ I_frozen = L Σ_i ∫_{slice i} θ_i ∂xi ρ
               = -L Σ_i ∫_{slice i} (∂xi θ_i) ρ.             (3)

Boundary terms in the second equality are controlled in §3. Since

    (∂xi θ_i)/x_i = 2(u-|w_i|²)/u²,
    Σ_i (∂xi θ_i)/x_i = 2/u,                                (4)

the frozen response is -2L ∫(d⁴W/(2π))ρ/u. This is true for invariant *angular* marks too, not an isotropic approximation. A frozen phase-patch partition is not a co-transported BV insertion, despite the body and ghost c being unchanged. Conversely the actual pullback θ_i'=θ_i-L barc c ∂xi θ_i contributes +LΣ∫(∂xi θ_i)ρ, exactly canceling (3). Thus with all factors transported,

    δ I_transported = L Σ_i ∫_{slice i} ∂xi(θ_i ρ)=0.        (5)

Include a smooth radial or large-field regulator as another transported factor when present. This is the explicit nilpotent coordinate/source change on each slice, not an assumption that a single gauge choice globally closes. It explains how an overlap term can replace a singular single-slice endpoint. It does not conclude that the actual string prescription supplies precisely this partition/observable transport, or that every allowed omega generator and quantum source obey the same bounds.

## 3. SWY actual saturated radial bound and exact response ratios

SWY (2.26),(3.3) gives eight-λ/eight-μ saturation proportional to u⁴ on the actual real W and χ∈R⁶, independent of χ. With h=χ², a=1/(16 C_D)=g_B/(16π³) in the SWY normalized mixed convention (D468), the real bosonic exponent at zero sources is h u+a u². The angular coefficient of j=0,2,4 flux derivatives from exp(-barW M_F W) is a bounded homogeneous W polynomial of degree 2j and scales as u^j (for nonzero physical chosen common tensor). No derivative of an arbitrary external photon coefficient is being interpreted as a flux mark here: this is the actual **leading** physical flux insertion.

At fixed χ the quartic controls large W. Integrating the actual Gaussian χ coefficient for u>0 gives π³/u³; a single h insertion gives an additional 3/u. The radial quotient measure is proportional to u du. Thus the ordinary j-mark density scales as u^{2+j}e^(-a u²)du. At the small-u cutoff the slice boundary area is O(u) (three-real-dimensional slice) and χ-integrated density is O(u^{1+j}), so the inner radial surface term in (3)/(5) is O(ε^{2+j}) and vanishes. At x_i=0 with u≥ε the θ_i vanish; at infinity the quartic controls all these polynomials. One can also bound the derivatives before χ integration: the saturated derivatives have terms O(u^{7/2+j}), O(h u^{9/2+j}), O(u^{11/2+j}) times exp(-h u-a u²) and bounded angular coefficients. Integrating |χ| gives O(u^{1/2+j}+u^{5/2+j})e^(-a u²), integrable on the slice dvol∼u^{1/2}du. The patch derivative is O(u^-1/2) times the undifferentiated density and has the same integrable scaling. The smooth cutoff contact vanishes equivalently. Hence the cancellation is valid for these *actual leading* marked coefficients jointly in W,χ; it does not claim an envelope for arbitrary higher string source or nonuniform remainder.

Dividing the frozen correction (3) by each nonzero corresponding leading marked coefficient gives

    δ I_frozen/I = -L · 2√a Γ((j+2)/2)/Γ((j+3)/2),
    j=0,2,4:      -L · (4√a/√π) (1,2/3,8/15).               (6)

This is a spurious relative sqrt(g_B) term if the partition is left untransported. The transport (5) supplies its exact opposite. The same 1:2/3:8/15 ratio as the D502 period referee's Pf χ response arises here for an elementary reason: ⟨χ²|u⟩=3/u on the leading Gaussian, and all these radial moments are inverse-u moments. This agreement is not identification of the missing microscopic physical contribution or a uniqueness test for it. The frozen response is a phase-chart diagnostic and the zero of (5) is a finite-model canonical invariance with the specified co-transport.

## 4. Spectator/source and D506 scalar test: the unresolved physical identification

Unlike W, the pure DD calibration z of SWY (2.9–10) is **not** another integrated dynamical light multiplet in the actual charge-one integral. Its antifield/source must be transported in the extended chart before the external probe is restricted; do not insert a z FP patch or spectator loop into the charge-one integral. Its raw derivative can shift while the true rigid CP phase does not. More precisely a literal linear spectator source B·z also transforms by (2):

    δ(B·z) = -c B_i Ω_z^{ij} z_j*,
    δR_z = -Ω_z(∇_z S_E+B).                               (7)

The formula describes the required local source companion. A constrained off-shell Legendre probe with force B=-∇_z S_E cancels that companion on its stationary forced section; Sen's actual external spectator disk prescription does not by itself specify such a force or demonstrate its equivalence to the physical amplitude. It is not licit to replace the actual probe by this Legendre map without showing source/LSZ and normal BV transport. In particular choosing z's phase as a slice while not integrating z does not supply the proof (5). If z were instead integrated as a genuine enlarged-model coordinate, it would require its own contour, odd partners, patch/centre treatment and estimates, not the original SWY normalization. D530's auxiliary Wick contact likewise cannot be omitted in a literal D-dependent source.

D506's measured conditional map at α3 gives s=a_map+b_map=c_map=-8P≈5.50538564449, and relative active coefficient s-c_map=0 after a particular reduced homogeneous EOM quotient and D3-fixed parameter normalization. It is not a raw active W² measurement in the full common off-shell action. Removing (1) on the actual active fields predicts a further raw scalar EOM companion -2L(h+2a u) relative to the leading rate, plus the fermion derivative; the coincident spectator triplet subtraction does not itself remove a W² singlet s u/C_D (its leading reduced spectator Hessian contains the triplet and χ separation, not this singlet). Thus it is not valid to insert s-c_map=0 as the raw active law and declare both spectator and active kappa fixed. Conversely equal -2L mass derivatives are not a contradiction of the conditional already EOM-quotiented fit. D506's rigid homogeneous vs localized D3 ghost distinction (actual C3 V norm) and D508's signed source/anchor still require actual transport. The needed test is the common raw active scalar/Yukawa and ghost-source/antifield partners in the same normalized gauge, followed by the actual external spectator physical-probe and source/density map. Neither the mass derivative nor (5) establishes that the physical MSV gauge quotient uses that map.

**Decision.** The matched mass coefficients admit one explicit regular reduced omega candidate, and the leading active SWY gauge quotient has a concrete exact partition contact which cancels under its proper canonical transport. This repairs a *specific finite-model transformation* rather than assuming that all trivial symmetries leave the physical divided integral invariant. It does not derive the complete common SFT canonical map, external-source normalization, physical period, H2/H3/H7 or the half-order verdict. Reproduce with `python -B check_phase_patch.py`: actual normalized mass derivative, signs via exterior generators, local phase-weight identities for arbitrary angular marks, exact radial ratios and spectator-force identity. Independent hostile review of the actual patch signs, radial bounds and same reduced canonical candidate is recorded separately; this remains a finite leading-chart result.
