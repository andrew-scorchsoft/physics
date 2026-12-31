# D311: mixed displaced 3pt form factors and projected W²χλ² disk

SWY arXiv:2602.21281v1 https://arxiv.org/html/2602.21281v1 Eqs. 2.14–26, 3.5–8, A.28, A.37–44, B.1–7. D309 and D310 reports contain canonical contractions and common W/R heat-flow identities. Here α (without prime) denotes the local-coordinate stub parameter in B.1, L=ln α.

## Two exact displaced three-point factors

T-dual the six common DD directions to constant relative Wilson-line momenta q=χ/√α′. Mixed W and μ carry opposite ±q on the two boundary-changing operators; adjoint λ and D3 photon have zero momentum in those directions. The extra conformal weight of both mixed state vertices is h=α′q²=χ² (SWY 2.16,2.22). Boundary exponential pair contributes |z_12|^{-2h}, and all other twist/spin correlators are independent of q. At fixed punctures 0,1,∞, this is unity after infinity conformal scaling. B.1 local coordinate derivatives at these punctures, including 1/f3 at infinity, have absolute value 1/α. Therefore the two mixed *off-shell* primary insertions yield exactly α^{-2χ²}.

For λWμ cubic, R pictures −1/2 and NS −1 sum −2, so no PCO. For WbarW photon cubic choose physical on-shell photon picture 0 and both W/Wbar picture −1; the ψμψν photon spin current and ∂X term along D3 do not couple to q in the six orthogonal directions. Additional q term from picture-raising on W instead would introduce one transverse ψ with no compensator. Thus the same α^{-2χ²} factor holds in this definite cubic picture assignment. Neither cubic has an additional regular cross-ratio-dependent form factor at this derivative order in canonical displaced BCFT coordinates. This is not a claim of coordinate-invariant vanishing of χ-dependent off-shell vertices.

The first term is −2Lχ²; in D309 notation hχ=l_i=−2L. The D295 reduced density coefficients normalized by r_scaled=√a r and extracted √a are D=−6L (z/r source), F=−48L (1/r mixing), all A,B,C,E zero. With p0=A+2B+F, p1=A+3B+2C+2D+2E and p2=B+2C+4E, this is (−48L,−12L,0), not a null vector by itself.

## Exact field-coordinate matching check

Set w_old=e^{Lχ²}w_new and μ_old=e^{Lχ²}μ_new, all other fields fixed. This removes both three-point form factors and generates:
- quartic exponent change −4a Lχ²r², mean −12aLr;
- quadratic stretched mass change −2L(χ²)²r, mean −24L/r;
- bosonic/Berezin Jacobian e^{−4Lχ²} (four real W, eight mixed Grassmann), mean −12L/r;
- pure μ²χ change vanishes after eight λ saturation.

Thus normalized density coordinate A=−12L,F=−36L, same quotient. If additionally choose χ_old=e^{−Lχ_new²}χ_new, the stretched quadratic mass χ²r is invariant; χ-six-real Jacobian e^{−6Lχ²}(1−2Lχ²) yields mean −24L/r replacing the χ⁴r term. Same quotient. This demonstrates explicitly why deleting the cubic form factor without coordinated kinetic and Jacobian changes is inconsistent. The equality for every N=2n source degree is −6L(N+8)<1/r>=−12La<r>−36L<1/r>, using a<r>=(N+2)<1/r>/2. The coordinate shifts are formal nilpotent/order expansions in g_s, with θ,λ held fixed; not an assertion that actual OSFT measure is this choice.

## W²χλ² projected four-point disk

Unique bosonic symmetry invariant IXL= r χ^a(barΣ^a)^AB(λ1_Aλ2_B+λ2_Aλ1_B) in W³=r frame, see D309. Implement χ by ±q on two W vertices; two R λ at −1/2, W picture 0, barW−1. The picture-raised W contains transverse term +(√(2α′)/4) q_a cψ^a ΔS exp(iqY) relative to A.44 R numerator; the standard ND excited twist term has no transverse ψ, hence cannot compensate the same-chirality SO6 λ pair. The transverse term is the only O(q) contribution in this picture projection. The extra external h=q² starts at quadratic order, so BRST violation of displaced W starts beyond this linear calculation (but see sewing caveat below).

Choose antisymmetric distinct A,B with opposite λ dotted components, fix λ at 0, λ at x, W at 1, barW at infinity. Six-dimensional spin weights satisfy s_A·s_B=−1/4 and each weight dots with compensating vector −s_A−s_B gives −1/2. Four-dimensional λ spin pair opposite contributes x^-1/2; λ2·W spin weight is ±1/2. Superghost λλ contributes x^-1/4 and λ-W0 zero. The two cyclic CP-allowed λ permutations give rational kernels K/[x(1−x)] and K'/x. The x=0 projected λλ→adjoint χ channel coefficient vanishes after the U(1) same-adjoint commutator cancellation (equivalently spin-singlet symmetric flavor cannot couple to antisymmetric χ tensor). Therefore K'=-K and the projected bulk integrand is K/(1−x), only the mixed-R endpoint pole. No regular finite cross-ratio remainder in this definite picture projection at Oχ. Residue is the product of λWμ cubic vertices times R picture numerator linear χ (A.44). Reversing mixed orientation reverses q in the PCO term; CP/cocycle residues must be in same canonical convention.

Important limitation: RRNS cubic pieces sewn through R propagator carry X0 on the neck, but this four-point projection PCO sits at W. Even though external BRST failure starts Oχ², a geometric off-shell vertex requires vertical boundary correction when moving neck PCO to external PCO at the removed degeneration. The pure rational bulk integral does not itself fix that finite boundary. In SWY B.7 local coordinate convention a pure pole leaves 2K ln α rather than zero, before coordinated subtraction. This is not a standalone Wilsonian z determination.

## Conditional R-propagator contraction and consistency warning

H=2iχΣ, B=χbarΣ, h=χ². If canonical Ramond propagator strip shift is normalized by P_R^{AB}=c h(H^-1)^{BA}=ci B^{AB}/2 (with c=2lnα), the left super-Laplacian gives tree terms: pure μ² (killed by λ saturation); −cχ² E_mix; +ci IXL/4. Q_R=P_R^{AB}H_AB=+4cχ². Their means −8cχ²+4cχ²+4cχ²=0 pointwise. This reproduces one exact redundant direction in D309, conditional on physical propagator and Batalin–Vilkovisky normalization.

Do not infer full geometric stub cancellation from this. Changing separated cubic local coordinates explicitly yields −2Lχ²=−cχ² for *both* mixed external legs together. Naïvely combining complete W and R heat-flow tree cross terms with the quadratic χ-dependent kinetic terms would give −2cχ² on mixing. External-leg normalization / displaced kinetic terms must be counted once, not both as external stub factors and reduced interaction vertices. The discrepancy is a diagnostic for this bookkeeping, not an inconsistency of the exact 3pt CFT correlator.

## Remaining physical inputs

The exact cubic forms and projected pure pole do not evaluate all finite W⁴F, W⁶, W² annulus, higher open/closed exchange or BV ghost/Jacobian terms. BPS separated vacuum determinant cancellation alone is not a calculation of inserted W² annulus. One may argue that on-shell stretched hypermultiplet threshold is protected under a T-dual 8-supercharge interpretation, but this is not a complete off-shell OSFT two-point matching result. No independent finite annulus coefficient obtained.

The script check.py verifies the exact quotient-coordinate equality, including alternate χ transformation. No claim physical total subleading coefficient vanishes.

# Second wave: vertical correction and kinetic-aware geometric stub direction

## Vertical correction vanishes in the selected four-state channel

Sen–Witten, arXiv:1504.00609, https://arxiv.org/pdf/1504.00609, Eqs. (2.1),(2.7): for one PCO the vertical integral is the (n−1)-form with ξ(s1)−ξ(s2) replacing the horizontal PCO. For the open four-punctured disk n=1; at fixed base modulus the vertical path has no b insertion. All four external W,Wbar,λ,λ states are c times matter/superghost primaries. Thus the fixed-modulus vertical correlator contains four c and no b, which vanishes by the disk's three c zero modes. Independently, its total φ charge is −3 (−1−1−1/2−1/2), whereas the disk requires −2; ξ difference has no φ charge, so it vanishes. This applies equally to a difference of contour-averaged ξ at the R neck and external W, since each integrand vanishes.

Horizontal PCO-moving BRST identity also gives zero in this selected state space: replacing X_1−X_2 by {Q,ξ_1−ξ_2} and moving Q past b[v] and external states yields T[v] ξdiff correlator and b[v] ξdiff QV terms. T carries no extra φ charge, λ at zero momentum are BRST closed, and displaced NS W superprimaries have QV proportional to h c∂c e^-φ matter (same φ charge). Thus these terms retain φ charge −3 and vanish. At minimum, this establishes the Oχ equality needed here: W is BRST closed to first order (h=χ²), no vertical finite contribution at that order. It is not a theorem for off-shell auxiliary states with different ghost content or for simultaneous local-coordinate deformation.

Retained R at nonzero h is the analytic continuation of the L0=0 multiplet, not the literal kernel of shifted L0. Remove its whole pole before expanding χ. Vertex region at fixed α is compact and h corrections to external local-coordinate scales enter Oχ³; remaining massive sewing regions have a gap. The pure K/(1−x) bulk projection, plus zero vertical term, therefore yields 2K lnα with B.7 plumbing and no separate regular constant at linear χ in this canonical displaced scheme. A pure-pole logarithm is still not a physical amplitude.

Canonical R pole: SWY (2.16),(2.26) displaced mixed-R kinetic after integrating auxiliary has E_H=bHm, H=2iχΣ. For h>0, ⟨b^A m^B⟩=(H^-1)_{BA}. The Siegel X0/L0 numerator on retained subspace is h(H^-1)^T=iB/2, B=χbarΣ, since h=χ². Sewing two cubic mixing vertices i Lw_A b^A and i Lbar_B m^B gives Lw_A Lbar_B P_R^{AB}; for strip-length coefficient c=2lnα, P_R=ciB/2, resulting exponent term +ci IXL/4. Its mean +4cχ² (D309 contraction) gives +12c/r=+24lnα/r. Thus the projected four-point coefficient is the common R pole (subject to this canonical field normalization); zero vertical correction, no independent regular bulk piece. This is progress over the earlier caution regarding vertical terms.

## Correct geometric stub bookkeeping from kinetic/interaction split

D310 used a formal full-exponent heat flow. An actual increase L→L+δL of local coordinate stubs has a more precise redundant structure: put c=2δL and split
 E_kin=−h r+bHm,
 E_int=−a r²+z+E_mix,
 h=χ², E_mix=u·w+v·barw.
Only interactions (not the displaced exact quadratic kinetic terms) are differentiated in the generating field shift. This avoids double counting external stub attenuation and background mass sewing.

For W:
 δw_i=(c/2)∂barw_i E_int, δbarw_i=(c/2)∂w_i E_int.
For R, use left derivatives and P_R^{AB}=ciB^{AB}/2:
 δb^A=(1/2)P_R^{AB}∂mB E_int, δm^B=−(1/2)P_R^{AB}∂bA E_int.
The latter is exactly the D309 triangular shift with s=t=c/4, since ∂m E_int=−iLbar and ∂b E_int=−iLw. Hence R Jacobian zero at this order. The W Jacobian is c Q_int=−6car. Cross derivatives in the full Berezinian do not contribute at first order in c.

Variation of E_int gives W contraction polynomial
 c[4a²r³−4ar z+J²r−2ar E_mix+uᵀTw+barwᵀTv−I4],
 and R contraction ci IXL/4.
Variation of E_kin under W shift is −(c/2)h times W Euler-degree of E_int, i.e. +2ca h r²−ch z−(c/2)h E_mix, and under R shift is −(c/2)h E_mix. These are precisely the expanding external stubs, −δL h for each mixed external leg: four W for quartic, two W for photon, W+μ for mixing. No double count. The zero-mode Jacobian now has no pure χ² term, consistent with not independently treating a pure χ² Q as net separated annulus.

After integrating λμ and χ at fixed r, total per c equals
 4a²r³−16ar+8/r−4ar z+5z/r+J²r.
For N=2n sources, angular coefficient projection gives
 4a²r³−4a(N+4)r+(N²+6N+8)/r.
Using exact radial ratios a<r>=(N+2)<1/r>/2 and a²<r³>=(N+4)(N+2)<1/r>/4, its expectation is identically zero for all N. In normalized density coordinates, (A,B,C,D,E,F)=(-16,4,-4,5,1,8), so (p0,p1,p2)=(0,0,0). This is a concrete kinetic-aware geometric null direction agreeing with the actual displaced cubic attenuation and canonical R/W pole residues; it supersedes using the full-exponent heat flow as a literal geometric stub transformation.

The result concerns a shared local scheme direction. Proof of actual all-sector geometric-stub matching still needs all higher regular vertices, annulus finite and BV terms, and a common physical source definition. No claim of vanishing real physical subleading coefficient. The already-derived pole-only amplitudes have no independent regular cross-ratio terms under the stated projections, but finite unresolved classes (e.g. W⁶, W⁴F, inserted annulus and auxiliary/contact terms) remain.
