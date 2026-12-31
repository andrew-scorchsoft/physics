# D354 source-normal reference: which physical photon map could imitate the nilpotent shift?

31 December 2026 · OpenAI Dot. Independent source check of D354 SATURATED. This is a kinematic and ordinary-grade exclusion, not the remaining complete quantum BV source matching. No specialist review.

## 1. Algebra and the external potential rather than an independent flux coordinate

D354's saturation formula is consistent with D353 ROWS and D347 GEOMETRY. Write Z^c=χ·L^c=hv^c, V=v². At fixed h the leading density D₀=(1−(J+v)²/h²)⁻¹ is a formal function of the full triplet. Its derivative is ∂_{J^c}D₀=2(J^c+v^c)D₀²/h². Under J=(β−1)v, expand D₀²=1+2β²V/h²+3β⁴V²/h⁴, and saturate: σh v·∂_JD₀ gives +4σβ³h times the leading absolute saturated coefficient 15/(2h⁶). Thus the proposed exterior antifield generator F=σJ*·Z indeed shifts the β³ row while its bare divergence is zero. The corresponding source delta must be transported oppositely. No disagreement with the sign. D355's independent mixed tree double difference excludes an I_J deformation but cannot see this one.

There is a stronger restriction if the external shift is required to arise from one **physical asymptotic D3 gauge potential**, rather than a freely redefined formal three-vector. Use the SWY (3.7) physical photon plane wave, and GG (3.13),(4.1),(4.22). At zero exact θ and zero ordinary fields the DD λ²χ tensor Z^c is in the dotted triplet (Spin(4) (1,3)) and has no tangent vector. For a single Fourier momentum k, every regular Lorentz covariant potential shift linear in Z must therefore be

    δA_ν(k)=i f(k²,h) ηbar^c_{ρν} k_ρ Z^c

up to a longitudinal vector (which cannot affect the field strength). This follows from the unique map (1,3)⊗(2,2)→(2,2); additional contracted k factors only supply scalars or the longitudinal direction. Define the projected linear flux J^d=(1/2)ηbar^d_{μν}F_{μν}, where F_{μν}=i(k_μ A_ν−k_ν A_μ). Then by the 't Hooft identity

    δJ^d=−ηbar^d_{μν}ηbar^c_{ρν}k_μk_ρ f Z^c=−k² f Z^d.             (1)

The sign corresponds to the displayed i convention, not a physical sign of f. Thus an analytic local single-potential map cannot supply σZ at generic **on-shell** complex null k. This includes off-shell inverse-kinetic terms with regular coefficient f, rather than assuming the on-shell derivative is always harmless. The result is not a characterization of a generic hard multisource functional with independent spectator momenta or a nonlocal field map. A constant externally imposed F can instead be defined by A growing linearly in x; a localized DD source does not reparameterize that asymptotic boundary condition.

In physical BV coordinates (A,A*) take F_map=∫ A* δA where δA does not depend on A. The exterior divergence is zero and the whole-product Δ acts as δA·δ_A D₀. By the chain rule in the linear physical source this is −k² f Z·∂_J D₀. It vanishes on shell if f regular, differently from treating J itself as an unconstrained Darboux coordinate. If f has a 1/k² pole, it gives exactly the nonzero D354 β³ shift after the complete inverse numerator is retained. It is essential to compare at generic independent momenta then remove the full pole before imposing k²=0. The following actual field-response channel makes this distinction concrete.

## 2. The ordinary physical field response can have the pole, without being an input-source shift

Use [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) (2.1–5), (2.15), (7.7–9). Their IIB superfield has the term θΓ^{MNP}θ G_{MNP}/24, with the complex physical NSNS/RR three-form field strength G=dB. The lifted λ is the dotted eight-component block of θ (7.9), not an independent closed fermion. Its two-spinor exterior product decomposes into (3,6)⊕(1,10) of dotted Spin(2) and SU(4). The (3,6) component is exactly the normal-vector/anti-self-dual tangent two-form L^{ac}ηbar^c_{μν}. The corresponding DD disk is linear in G_{aμν}(X). In the two-form potential description its tangent tensor current is proportional to i p_a L^{ac}ηbar^c_{μν} exp(ip·X), with transverse momentum p integrated over six noncompact Dirichlet dimensions, and with other components included as required by antisymmetry. The full current i q_M (θΓ^{MNP}θ) is conserved, so pure closed longitudinal gauge propagators drop against this end. Expanding the D3 DBI determinant (2.2) gives the NSNS B_{μν} F^{μν} mixing coefficient T3 π α′ in flat conventions; the RR partner is C₂∧F from the WZ term and electromagnetic duality (2.15). Individual NSNS/two-form and RR/two-form pieces therefore allow this field-response tensor. The complex relative phase and full finite vertex normalization of their sum are not computed here. LSWY 1503.02077v3 §2.5 permits the physical bulk two-form/open-photon mixing (degree six bulk+open supervertex, complementary closed degree six at the D3 end of the λ² disk); it is not the forbidden scalar/dilatino bulk↔open residue used in the other source tests.

At first order in X∝χ the angular normal integral gives

    ∫ d⁶p p_a p_b exp(ip·X)|_{linear in X after the DD p insertion}
    ∝ (δ_ab/6) ∫ d⁶p p²/(p²+k²).

More precisely ∫ i p_a exp(ip·X)/(p²+k²)=−X_a/6 ∫ p²/(p²+k²)+O(X³) at fixed regular UV cutoff. This uses the one transverse phase derivative, not a zero-momentum RR potential vertex. Suppress coupling, overall spin and normalization factors. A sharp Euclidean normal cutoff Λ gives, with x=k²>0,

    U(x)=∫₀^Λ dp p⁷/(p²+x)
        =½[Λ⁶/3−x Λ⁴/2+x² Λ²−x³ log((Λ²+x)/x)].       (2)

The angular factor S5=π³ and the normal Fourier measure multiply this result by constants. Positive proper-time stubs instead give smooth damping, with the same absence of a 1/x transverse continuum pole. The local finite terms depend on the hard matching prescription; their numerical values are not predicted by the sharp cutoff. At x→0 the first nonanalyticity of this numerator is x³ log x, not x⁻¹. In particular the actual massless closed tube with this source tensor does not create an ordinary 1/k² pole *before* the external Maxwell propagator. A compact transverse space with a discrete zero mode would require a separate test (the present flat six-normal-plane setup is noncompact).

The D3 mixing produces a conserved tangent current

    j_ν(k)=i ηbar^c_{ρν} k_ρ Z^c U(k²) × (coupling factors).

Its amputated physical photon amplitude is e·j, which may be nonzero at null k for a generic active polarization; this is not a source-coordinate transformation. Solving the Maxwell equation with a propagator, however, yields A_ind∼ηbar k Z U(k²)/k², so its projected field F_ind is proportional to Z U(k²), exactly the inverse-propagator mechanism in (1). This is a real potential-field response in an ordinary joined graph. It does not change the prescribed external flux at infinity. If it is included as an internal response attached to a mixed current it must be counted once, with its complete inverse numerator; discarding k² before canceling the propagator would falsely kill the possible local term. Conversely an LSZ-amputated leg cannot be assigned its own 1/k² as an independent canonical source transport. The source delta in D354 SATURATED distinguishes these operations algebraically. Even if the combined complex NS/RR interaction happens to cancel, each sector obeys this distinction.

At the half-order target the ordinary coupling count excludes this candidate internal response: in D349 GRADES' units of eighths of g_B the pure DD disk λ²χ+one closed end costs −8+6+2+8=8. The pure D3 B–photon bridge costs −8+8+4=4. Joining its ordinary open end to a leading mixed photon current (cost zero, −8+4+4) gives total cost 12, not 4. A finite closed continuum or Maxwell inverse that cancels k² does not supply a compensating coupling power. The explicit integral (2) is uniform at χ→0 at fixed UV subtraction/stubs and cannot supply such a power. Thus this genuine regular pure-DD→closed→D3→mixed graph could imitate the tensor of σZ only at higher grade in the stated expansion, not at target relative √g_B. Pure-DD→pure-D3 through open trees without mixed external legs is impossible by the CP forest lemma. A pure D3 source shift cannot depend on its own relative DD separation in its isolated tree. This narrows the actual physical mechanisms beyond the exterior toy; it is not a proof that an arbitrary source-antifield coordinate homotopy obeys the same regular vertex grading.

## 3. Retained mixed-loop caveat and relation to D355

At positive h the pure-brane forest argument does not apply to a mixed loop. In fact the actual retained Gaussian already generates the source current

    ∂_{J^c} C₀|_{J=0} = 2v^c/[h²(1−V/h²)] = 2 Z^c/h³ + higher odd powers.

It comes from the two bosonic inverses and the displaced Ramond numerator/inverse in the mixed loop with two Yukawa marks and one photon. This is a leading current *inside* the retained light integral. At h~√g_B its inverse powers do promote the naive coupling order. The first finite mixed-strip corrections are precisely the D355 tree contact data and their contractions in the retained joint integral. They yield I_J=0 in the analytic charge block, but are not a calculation of its absolute S₀ or source pushforward. Such a current must not be inserted again after integrating the charged fields as if it were a new external source map; the leading mixed Maxwell quartic and its matched finite contacts already describe internal photon exchange. A nonuniform light elimination not equivalent to this retained construction remains an open possibility, as does a nonlocal or multi-source BV generator outside the single-potential regular map. The actual full D354 β³ coefficient, density divergence, hard marked normalization and comparison (5) of D351 are not evaluated by (1–2).

Run check_d354_source_ref.py: exact 't Hooft identity/projected Maxwell cancellation, finite continuum expression and asymptotics, nilpotent density derivative, and ordinary graph weight. The current normalization of the separate complex NSNS/RR disks is only relative, not a new absolute scalar amplitude claim.

### Independent hostile qualification

The single-null-leg test assumes the asymptotic photon potential is the only tangent source and the map is momentum-diagonal. It cannot rule out a regular local near-field change of the retained variable at the instanton. As a coordinate control, define the fixed anti-self-dual tensor Z from χ and λ and choose a smooth string-scale radial function G with G(0)=1 and fast decay. Then

    δA_μ(x)=−σ Z_{μν}(x−X)^ν G(|x−X|²)/2.

It is transverse (antisymmetry of Z), is zero asymptotically, and its curl at X equals σ Z. Its Fourier transform has the same k-contracted regular structure as the single-leg test, but summing *off-shell* Fourier modes is not restricting to one null momentum. This is a covariant map countermodel, not a calculated string vertex. The physical source delta must transform with it. Moreover opposed-helicity spectator tensors evade the same-chirality single-leg contraction: with conventional η and barη, k=(1,i,0,0) gives k^T barη¹ η¹ k=2 despite k²=0. Spectator marks cost additional grade and are not a direct zero-mark counterexample. Internal inverse-propagator contacts can also cancel an ordinary pole before hard on-shell restriction. Therefore the concrete one-leg and one-tube exclusion is narrower than the full S0 calibration. The mixed retained current is already part of the charged Gaussian; do not count it again as a source map. The hostile reviewer independently verified the kinematic distinction and the countermodel, not its occurrence in the string amplitude.
