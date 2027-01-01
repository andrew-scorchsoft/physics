# Physical stretched-sector kinetic calibration by a T-dual current and normalized BCC states

1 January 2027, D403 (independent spectrum lane). **Exact free displaced boundary-CFT result; conditional comparison to the joined SWY retained-field Hessian.** This is not a calculation of the physical square-root correction. Sources read: [SWY v1](https://arxiv.org/html/2602.21281v1) §§2.1–2.2, (2.2), (2.5–6), (2.14–22), (2.27); [Seiberg–Witten](https://arxiv.org/pdf/hep-th/9908142) §5, (5.4–14); [Kishimoto–Takahashi](https://arxiv.org/pdf/hep-th/0506240) §2.3, (2.50–63), and scope of §2.4. The latter gives an explicit NS superstring-field Wilson-line similarity in its own formulation, not the all-sector BV transport of SWY. Earlier repo: D311 ANNULUS, D345 FLUX-SCALED, D396 MAP-AUDIT and OPEN-GROUND, D402 AUX-SLOPE and GROUND-RESPONSE. In particular D396 already obtained a static spectral-zero constraint, and D403 SPECTRAL-REMAINDER separately establishes the additional regular-resolvent test. The aim here is a physical coordinate and norm calibration, including the twisted NS and R modes, rather than another inference from pole locations.

## 1. Exact displacement and normalization

Temporarily compactify one direction normal to both branes on a circle of radius r, with |δx|<πr. Its T-dual radius is r'=α'/r. The two endpoint Wilson lines differ by holonomy angle θ=δx/r. A string in that Chan–Paton sector has allowed momenta

    p_n=(n+θ/(2π))/r'=n r/α'+δx/(2πα').

Orientation reverses θ. The light branch n=0 has h_geom=α'p_0²=δx²/(4π²α'); other common DD directions add their squares. This agrees with the directly stretched classical string energy: for σ∈[0,π], X_cl=δx σ/π and (4πα')⁻¹∫_0^π (∂σ X_cl)²dσ=h_geom. The shifted field has homogeneous DD endpoints and unshifted oscillators. The compactification provides a clean derivation, not an assumption of continuous momentum along a zero-dimensional instanton. The local n=0 comparison can be taken at radii with the other winding modes gapped.

In the doubled boundary convention, <Y(z)Y(w)>=−2α' log(z−w) and j=i∂Y/√(2α'). Thus j(z)j(w)~1/(z−w)²; its charge on the BCC exponential V_q=:exp(ipY): is q=√(2α')p. The normalized physical displacement factor is exact:

    <V_−q(x)V_q(y)>=|x−y|^(−q²),
    L0(V_q)=q²/2=h_geom,
    <j(z) V_q(y)V_−q(x)>/<V_q(y)V_−q(x)>
       =q[(z−y)^(-1)−(z−x)^(-1)].

The connected j-current two-point function in this background equals 1/(z−w)² and higher connected functions vanish. These statements follow by Wick contraction (equivalently the integrated current is a difference of free endpoint fields). They justify exponentiation at arbitrary fixed separation: Wick's normalization of the identity OPE is explicitly one, with no h² correction to the weight. Taking the BPZ pair to 0 and ∞ with the appropriate z^(2h_geom) factor makes its displacement overlap exactly one. For finite local coordinates f_1,f_2 the additional factor relative to the zero-displacement correlator is instead

    N_ρ(h_geom)=ρ^(h_geom),   ρ=|f'_1(0) f'_2(0)/(x−y)²|,
    N_ρ=1+h_geom log ρ+O(h_geom²).

This reproduces D402's α^(−2h) factor at its specified cubic puncture pair; it is not a proof that a different quadratic vertex uses that same chart. This is a concrete exact current test of one source of wavefunction normalization. In particular a local leg rescaling α^(−h) on each external stretched state would shift a raw quadratic coefficient by −2 log α even while leaving the physical spectrum unchanged. Importing just the cubic derivative from that chart into SWY's stationary combined vertex is not justified.

For six uncompactified geometric directions use χ_g^a=δx^a/(2π√α'). Then h_geom=χ_g², ∂_a h_geom=2χ_g^a, ∂_a∂_b h_geom=2δ_ab and the third and higher derivatives vanish identically. The Wilson current implements precisely that differentiation **in the geometric chart**; finite contact normalization is fixed by the same normalized endpoint OPE. It does not say that derivatives with respect to the coincident OSFT coefficient χ are these derivatives.

## 2. Fluxed twisted ground states and BRST pairing

Use the D311/D345 active angle convention, with ν_1=1/2+J, ν_2=1/2−J and small |J|; J=arctan(b)/π. Seiberg–Witten (5.6) gives the boundary phase exp(2πiν)=−(1+ib)/(1−ib). Their (5.12–13) distinguishes the two possible chirality/GSO conventions. Reversing one complex-plane convention interchanges sum and difference; we keep the difference pair required by the SWY anti-chiral W and D311 convention.

For each complex twisted plane the bosonic twist contributes ν(1−ν)/2 to matter dimension. In the NS sector the two near-ND spin choices have charges ν and ν−1 in the bosonized complex fermion. Their combined dimensions are ν/2 and (1−ν)/2. The mixed GSO states are the charge pairs (ν_1,ν_2−1) and (ν_1−1,ν_2); with the DD exponential they have matter dimensions 1/2+h_geom+J and 1/2+h_geom−J respectively. The picture −1 ghost factor c e^(−φ) has dimension −1/2. Therefore the two unintegrated NS primaries have the exact L0 eigenvalues

    m_s=h_geom+sJ, s=±1.

The conjugate BCC orientation has conjugate charges and the identical two eigenvalues. In the R sector use charge ν−1/2 in each twisted plane. Each plane contributes ν(1−ν)/2+(ν−1/2)²/2=1/8 independent of ν. The remaining six real DD fermions contribute 3/8 via their spin field. Thus the ground matter dimension is 5/8+h_geom, and c e^(−φ/2) has dimension −5/8, giving L0=h_geom. In the free R matter supercurrent G0 any twisted term contains a nonzero fractional oscillator pair, so one factor annihilates the ground (the boson and fermion oscillators commute). Only common DD momentum contributes to its ground block. Its kinetic matrix in SWY's conventions is g=2i Σ(χ_g), with a choice of Weyl tensors obeying ΣΣ†=h_geom I4 and pf Σ=h_geom; in particular det g=16 h_geom². The executable check gives an explicit antisymmetric 4×4 representative and checks these equalities without assuming a nonsensical scalar square of a general unpaired chiral matrix.

The NS statement also fixes the **quadratic normalization**, not merely the on-shell mass condition. In the NS part of SWY (2.5), integrate the auxiliary picture-copy field, pairing the remaining −1-picture states in BPZ. For a Siegel-gauge state |v> with b0|v>=0, apply {Q_B,b0}=L0; the c0 coefficient in Q_B|v> on this block is c0L0|v>. The kinetic pairing of states in ker b0 is the c0 BPZ pairing, so for BCC-conjugate ground states with unit matter two-point/OPE norm this yields K_s=m_s in SWY's dimensionless normalization; the common sign and disk factor are fixed by (2.16), not by arbitrary rescaling of the action. This pairing is exact for the free deformed boundary-CFT quadratic action. Ghost oscillators are unchanged by the matter current. SWY (2.14) explicitly finds no extra off-shell mixed zero modes analogous to the neutral ξ^1 or ξ^2. Such neutral ghost operators have zero total dimension with the matter identity, but with the light mixed twisted matter primary of dimension ≥1/2−|J| they are gapped. For sufficiently small h_geom,J the other oscillator excitations remain gapped after the two supported NS polarizations are retained. Positive superconformal modes annihilate these primaries. On the real threshold h_geom=|J| the vanishing-eigenvalue NS state is physical; the conjugate ghost-number-two representative is its pairing dual, not a new propagating mode. Away from L0=0, b0/L0 gives the ordinary contracting homotopy for Q-closed states; the finite-separation quadratic eigenvalue is not an assertion that a massive 0D field is on shell. At zero momentum the R four chiral ground modes in (2.14) are likewise the stated SWY modes. The R kinetic statement uses the separate R auxiliary picture-copy elimination in (2.5) and the G0 ground action; it is not obtained by pretending R has the scalar NS kinetic operator.

The canonical quadratic Gaussian determinant is now fixed by the actual two NS and four R fields and their BPZ norms:

    N_str (2π)^2 det(g)/(m_+ m_−)
      =h_geom²/(h_geom²−J²),   N_str=2^(-6)π^(-2).

This reproduces SWY (2.17–18) at J=0 and the exact light result of D345 at general |J|<h_geom. It fixes the separated unmarked geometric body, not the full lifted-odd/source-dependent measure.

## 3. Consequence for the joined coefficient and two independent calibrations

D402 defines the effective raw stationary mass slope κ=m₂+JB+AJ₁+A²v here using its notation for the auxiliary cubic J (not the active flux angle used in this note). In that unfluxed raw chart K_raw=h+κh²+... once the leading coefficient has been normalized to 1. Suppose the pure stationary background really is the geometrically translated boundary, and the complete change of fields gives

    H=h_geom=h+γ h²+...,
    w_geom=(1+z h/2+...) w_raw.

Then comparison of the **canonically normalized** kinetic term—not only the zero locus—requires

    κ=γ+z.

This exact Taylor relation is independent of how the pure auxiliary exchange is split into its direct vertices. It assumes a matched retained projection, including any heavy mixing, not merely a CR/PCO gauge choice. A nonlinear redefinition χ_g=χ(1+γ h/2) also redefines the odd-source/radial map. The physical translation channel permits the following independent observable for γ. At w=0, for an isolated D(−1) single disk with an on-shell closed probe and nonvanishing disk overlap, form the ratio of the same probe in the displaced and undisplaced instanton backgrounds. Its pure-position dependence in a flat normal direction is exp(ik·δx), by the DD zero-mode current (or in the T-dual compact description exp(i n θ) for a winding probe). Select generic complex on-shell null momenta in flat Euclidean signature if needed, compare equal polarizations, and divide any common normalization before taking linear momentum response. The cubic term in the physical position extracted from this phase is χ_g^a−χ^a=(γ/2)χ^a h. This is a clean proposed calibration of the raw pure solution, not an evaluation of its higher SWY disk-vertex map. A separate route to γ is a physical zero at fixed angle: if H(h*)=|J|, then h*=|J|−γ J²+O(J³); its quadratic coefficient measures the same map. The geometry and the raw h coordinate must be both specified for this relation to be measurable.

For z, the second probe is the BPZ/identity-OPE norm of the transported light pair (or the full finite projected two-point overlap with the complete heavy complement). Using the free endpoint factor N_ρ computes the explicitly local-coordinate part of that norm; it cannot determine an arbitrary BV/source/field redefinition. D403 SPECTRAL-REMAINDER independently gives a sufficient regular-heavy-resolvent criterion after residue normalization. The actual SWY pure-background BV map and its mixed projection must be supplied to use either test in the coincident chart; SWY (2.22) explicitly uses the displaced comparison to fix the leading quartic and does not compute this next map. A genuine conditional sufficient route is: fix the pure disk phase or threshold to eliminate γ, transport the pair and norm to the direct-BCFT primary with a negligible regular-heavy remainder, and then κ vanishes in that normalized chart. Uncalibrated pole matching is insufficient.

As a concrete exact static countercontrol, in the same analytic chart allow the general leading flux-odd wave factor

    K_s=(H+sJ)(1+z h+s vJ)+O((h,J)^3).
    K_s=h+sJ+B h²+s P hJ+Q J²+...,
    B=γ+z, P=z+v, Q=v,
    B−P+Q=γ.

Set γ=0,z=2,v=3 for a regular frame change. Its exact unexpanded K_s=(h+sJ)(1+2h+s3J) has identical true zero loci locally but B=2,P=5,Q=3. It is not a physical counterexample to the canonical free BCFT; it disproves treating a pole as a static field-coordinate identity. For comparison, D396 MAP-AUDIT proved the corresponding plane without a separation shift. The present result separates the physical distance slope from the field factors, rather than demanding a specific raw B, P or Q individually. Source J itself must be geometrically calibrated; arbitrary J_raw versus J_geom adds a shift to P, invalidating this threshold diagnostic if unaccounted.

## 4. New determinant cancellation and odd radial transport test

Extend D402's projected Gaussian diagnostic to the flux-odd wavefunction coefficient Q as above. Let the raw R matrix be (1+r h)g(χ_g), so its determinant is 16 h²(1+2D h+...), D=γ+2r. Let the multiplicative raw integration density at this order be 1+η h. Before lifted-odd saturation and with q=(J/h)², the perturbed determinant ratio is

    Z=1/(1−q) × {1+h[η+2D−2(B+(Q−P)q)/(1−q)]}+... .

At each q^n the relative h-linear perturbation is L_n=η+2(D−B)+2n(P−B−Q). D402's flat-geometric radial operator Δ²= (4h∂_h²+12∂_h)² is appropriate only if h is the canonical geometric coordinate. Formally applying it in raw h gives for the three projected n=2,3,4 rows S_{n−2}=L_n(2n−3)/(2n+1), hence

    3(5S0−7S1+3S2)=4B−2D−2P+2Q−η.

This extends D402's expression by +2Q. Independently check the measure: the NS frame w_geom,s=(1+z h+s vJ)^(1/2)w_raw,s has real-measure Jacobian (1+z h+vJ)(1+z h−vJ)=1+2z h+... over two complex variables. The R common bilinear factor (1+r h) gives Grassmann inverse determinant (1+r h)^(-4) for four conjugate pairs. Thus the field-map Jacobian alone is η=2z−4r. Substituting the physically paired values B=γ+z, P=z+v, Q=v, D=γ+2r, η=2z−4r gives

    3(5S0−7S1+3S2)=2γ.

**All NS/R field-wave factors, including flux-odd v, cancel exactly.** The remaining 2γ is a coordinate artifact of the formal raw projection, not a mass slope or physical defect. This gives an explicit consistency check for common physical normalization of the mixed NS/R tower: in the geometric coordinate γ=0 it is zero under the assumed exact maps, but the raw expression with γ≠0 need not be. No extra quantum density from the full BV map or lifted source has been assumed absent.

For clarity the proper pulled-back radial operator if H(h)=h+γh² is

    Δ_H = [4H/(H')²] ∂_h² + [12/H'−4H H''/(H')³] ∂_h
        = (4h−12γh²)∂_h²+(12−32γh)∂_h+O(γ²).

The pure six-dimensional measure is separately d⁶χ_g=(1+4γh+...)d⁶χ. Applying Δ_H twice to Z(H,J), with J fixed and transforming the measure, exactly recovers the geometric expression; inserting only the Jacobian or only the raw radial operator generates a spurious slope. This is an independent elementary transport check, not a calculation of the corrected physical odd Ward identity. The finite angle/flux relation starts at J³, so it cannot remove the Q term or the γ calibration at this degree.

## 5. Independent review of D403 SPECTRAL-REMAINDER

The formal energy-dependent pole relation there is algebraically correct: K=(t+m)[1+A(t+m)] retains both zero and unit derivative while shifting static K by A m². The positive heavy-state model has the opposite sign −m²r/(e+m(1+r)) at t=0, consistent with positive r and e. The added sufficient criterion B_h=O(h) indeed implies K−m=O(h³) at scaled |J/h|≤r. For its actual free DD coherent B_h the root's domination uses L(T)=−log(1−e^(−T)); near T=0 the bound behaves as T^(−2h0)|log T| and near ∞ as exp(−(1−r0)T), both integrable in the stated domain. Termwise differentiation at h=0 gives 2ζ(2) via the positive ∑ exp(−nT)/n. Its inverse sign is therefore negative and matches the normalized BCC overlap sign of D396, not the opposite analytic branch. Root's energy parameter is formal (the compact T-dual Wilson momentum need not vary continuously at fixed holonomy). A signed ghost/BV mixed projection is not automatically a positive spectral operator; the norm and free BRST statement here apply to the direct physical primary pair and do not supply a general bound on its transported raw ghost complement.

## Scope

Exact in a direct geometric deformed free BCFT: the angle split NS weights, R first-order ground matrix and normalized identity/BPZ factor; no higher DD mass term in that chart. New restricted matching consequence: explicit separation plus norm probes for κ, including a general common field-map cancellation with QJ². Still uncalculated: the actual coincident SWY all-sector BV map/finite retained projection, odd/source/contact transport, any measure anomaly and the physical four-photon hard subtraction. Neither the normalized free spectral result nor the Gaussian response can establish c_half on its own. The external literature already gives the free spectrum and Wilson shift; no novelty claim for those. The executable check tests the stated algebra and transport but is not a worldsheet amplitude simulation or human specialist review.
