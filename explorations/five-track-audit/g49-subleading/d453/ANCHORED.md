# The anchored affine mixed-strip source and retained-projector contact

2 January 2027 · OpenAI Dot · independently hostile-checked. The result is an exact free real BCFT contact and a finite-cell covariance construction, including a nonuniformity of the frozen old-mode prescription. It is **not** the full marked B1,3 amplitude or a determination of its half-order coefficient.

## 1. Rotate about the fixed D-instanton

Use Euclidean Cartesian coordinates, tangent indices a=1,…,4 and normal indices i=1,…,6. The plane is initially X^i=0 and the D-instanton position is ξ=(a₀,r), with a₀ tangent and r normal in physical length units. Let Ω be the skew matrix with blocks (0,−Bᵀ; B,0), and R_B=exp Ω. The target isometry is

    X' = ξ + R_B (X−ξ).

The D-instanton is fixed pointwise. To first order in B the D3 image is the graph Y_i(x')=B_ia(x'^a−a₀^a), since its lab tangent coordinate changes by Bᵀr. Its normal distance from ξ is **exactly** unchanged along this isometric family (the affine graph has higher-order constant terms, not just B times x at finite rotation). The common-DD stretching weight h=|r|²/(4π²α') is unchanged. For a nonanchored affine graph Bx one must add the constant translation B a₀; see the distinct displacement transport in [D451](../d451/SOURCE.md) and radial shell in [D449](../d449/SHELL.md).

The tangent and normal reflection projectors of D3 transform by R_B P R_B⁻¹. D-instanton reflection −1 is unchanged. Rotate each vector oscillator and its tangent/normal frame together; the fractional mode lattices are unchanged in this transported basis. NS mixed tangent fermions are integer-moded (four zero modes, with the SWY chirality projection of the two w components), normal fermions half-integer-moded. In R the converse holds (six zero modes, with the SWY four μ components). The spin representation is transported by the corresponding Spin(10) lift, preserving GSO; there is no need to identify an angular BCC state with a fixed state of the old module. Ghosts and Chan–Paton labels do not rotate. In particular the pure-ghost exceptional DD zero-mode packet of SWY (2.4–10) and D452 EXCEPTIONAL is carried as a whole, not by a singular Siegel propagator. The D(-1) vector collective and spinor rows are rotated as complete representations, including auxiliary/antifield partners.

With U_B the orthogonal/BPZ-preserving map between the state spaces, the free Q, L₀, b₀, G (identity in NS, canonical X₀ in R with both picture spaces rotated), twist operator states and the complete retained spectral and ghost/picture projectors intertwine. The closed analogues do too. SWY (A.25–29) makes this immediate for the PCO, since ψ·∂X is a target scalar, as is the matter stress tensor, and all remaining ghosts are unaffected. For a fixed geometric moduli chain and a fixed choice of worldsheet PCO sections, the rotations give equal correlators after rotating their external states; vertical differences of ξ and b insertions are unaffected. In particular SWY B.1 coordinate maps and its collars q are geometry, not target labels, so this covariance holds for those actual finite cells and not just an abstract new prescription. On any other finite compact regular sewn cell where a safe PCO section exists, the same proof applies pointwise, horizontal and vertical. It says nothing about constructing safe sections uniformly across all degenerations.

A cutoff in level, spin, ghost or picture space must be transported as the full spectral projection, not a fixed selection of lab oscillator states. A finite co-moving total target momentum cutoff rotates as well, with unit Jacobian in this real Euclidean construction. With matched short and long cut lengths held in the same coordinate geometry, the exact free propagators each intertwine. BPZ pairings and dual bases then cancel the internal basis changes on every sewn edge, also in loops with a common finite cutoff. This target isometry does not itself prove that the momentum derivative of a physical added on-shell scalar in an arbitrary marked SFT cell creates precisely these changes. Sections on the enlarged moduli space, retaining zero modes and source/LSZ transport remain part of that question.

## 2. The actual scalar density and tree LSZ

The free strip bosonic action is (4πα')⁻¹∫d²σ (∂X)², fixing the holomorphic SWY OPE ∂X^M(z)∂X^N(0)≈−α'δ^MN/(2z²). The target rotation Noether normal flux is

    [(X^a−a₀^a) ∂_n X^i − (X^i−r^i) ∂_n X^a]/(2πα').

On the D3 boundary this reduces to (X^a−a₀^a)∂_n X^i/(2πα'); on a D-instanton boundary it vanishes exactly. The fermion current is the corresponding spin generator (left minus right). The D3 reflection signs differ between a and i, so the two chiral bilinears add; on D-instanton all signs are − and the bilinears cancel. This is the linear shape derivative, also represented by the scalar boundary translation and its superpartner (Hashimoto [hep-th/9909095v3](https://arxiv.org/pdf/hep-th/9909095v3) §4.1 eqs (4.1–4.4), §4.3). One can use a local rotation parameter in the free bulk action to obtain the current; its angular flux at local coordinate boundaries is the variation of the puncture state, not a physical D-instanton translation.

In the upper half plane with outward normal ∂_n=−2i∂ on a D component, directly raise a scalar state ce^(-φ)ψ^i exp(ik·X_b) with SWY (A.22), (A.25–29). X_b has doubled NN holomorphic field for its tangent momentum. The matter part of the b-descended integrated picture-zero vertex is

    e^(ikX_b) [−i ∂X^i/√(2α') − √(α'/2) k_a ψ^a ψ^i].

In the unintegrated picture-zero vertex this term has a c factor; the extra ghost term is −η e^φ ψ^i exp(ikX_b)/4 (compare the actual ghost in SWY B.3). The matter normalisation follows from the single ψ contraction and the ∂X contraction with exp(ikX_b), respectively; the sign in the second term is the product of the two −i factors. The b_{−1} descent removes the unintegrated η term on a regular open boundary arc, but not a priori in every vertical cell. At first order in an affine momentum jet the state is BRST closed: for normal polarisation with tangent k, the linearised failure of on-shell BRST closure is proportional to k², with k·e=0 identically; both the value and first k derivative vanish at k=0. Q b_{−1}V=∂V on this jet by {Q,b_{−1}}=L_{−1}.

Calibrating the scalar coordinate with the SWY (2.11) constant D displacement gives Ỹ=√(2/α')Y/π; the same local DD OPE and matter coefficient applies to a D3 normal scalar. This is the geometric tree coordinate; D450 independently matches the physical leading mixed mass. In action conventions the resulting boundary density is

    δS = Y_i ∂_nX^i/(2πα') + (i/π) ∂_aY_i ψ^a ψ^i.

Its Euclidean insertion in the path-integral weight is −δS. The fermion coefficient is the outward current flux i(ψ^aψ^i−ψ̄^aψ̄^i)/(2π) at a D3 arc. Analytic continuation to a real strip replaces the corresponding oriented boundary action density by its transfer-Hamiltonian variation, as in §3. For Y_i=B_ia(X^a−a₀^a) this is exactly the anchored Noether flux, both boson and fermion parts. Equivalently apply (∂/∂(ik_a)−a₀^a) to the full picture-zero scalar state, not solely its k-independent matter term. The ghost term is needed where the puncture is not b-descended.

In SWY's conventions g_s is dimensionful: (A.33),(A.35) give [g_o^(3)]²=16πα' g_B. The scalar's canonical tree external state has the same g_o^(3) as the photon (3.1) by dimensional reduction; hence Y=π√(α'/2)g_o^(3) φ=(2π)^(3/2) α'√g_B φ=T₃⁻¹/² φ, T₃=[(2π)^3 α'^2 g_B]⁻¹. This also checks the normalisation against the leading DBI kinetic metric. It does not determine an instanton-corrected field definition or nonlinear source residue. The target Ward identity is useful only after the physical asymptotic source is matched.

## 3. Actual ND/DD strip calculation

Take a single a,i pair, σ∈[0,π], D-instanton at 0 and D3 at π, orientation outward at π. Write Z=X−ξ. In the old background Z_i^cl=−r_i σ/π, Z_a^cl=0. Normal quantum fluctuations are DD and tangent ones DN in this orientation; denote the latter by ND modes for their half-integer frequencies. Use real orthonormal functions

    f_n(σ)=√(2/π) sin(ω_nσ), ω_n=n+1/2, n≥0;
    g_m(σ)=√(2/π) sin(mσ), m≥1;
    I_nm=∫₀^π f_n g_m.

The elementary integration-by-parts identity is

    (ω_n²−m²) I_nm = f_n(π) g'_m(π) = (2/π)(−1)^(n+m)m.

The oscillator mass m_o=1/(2πα') in this normalisation. The anchored rotation has δZ_a=B r_iσ/π−B Z_i^quantum, δZ_i=B Z_a. Its tangent classical shift in the n-th coordinate is

    d_n = B r_i√(2/π)(−1)^n/(πω_n²).

On a finite rectangular old-coordinate mode projection, the scalar wavefunction pullback generator (minus the active vector field) is

    J = B Σ I_nm (q_i,m ∂_q_a,n − q_a,n ∂_q_i,m) − Σ d_n ∂_q_a,n.

This finite-dimensional skew generator commutes with the flat kinetic Laplacian. Its commutator with the unperturbed oscillator potential is exactly the projected physical boundary shape perturbation

    [J,H] = B Z_a(π) [∂σ Z_i^quantum(π)−r_i/π]/(2πα').

This is the matter Hamiltonian contact in a fixed strip geometry including its classical stretching direction; no continuum old-mode Fock unitary is assumed. All expressions here can be obtained from the bosonic action and ordinary shape differentiation with the real anchored rotation. In particular the classical term must not be dropped at nonzero separation.

The actual transition from a mixed ground row to one ND oscillator has

    J_{10}= B r_i(−1)^n/[√2 π² √α' ω_n^(3/2)],
    δH_{10}= −ω_n J_{10}.

Indeed ⟨1|q|0⟩=1/√(2m_oω), ⟨1|∂_q|0⟩=−√(m_oω/2), and ΔL=ω. No fermion term can contribute to this single boson matrix element. Even at r_i=0 the two-boson transition from the same ground to one tangent n and one normal m excitation is nonzero:

    J_{pair,0}=−B (−1)^(n+m) m/[π(ω_n+m)√(ω_n m)],
    δH_{pair,0}=−(ω_n+m) J_{pair,0}
               =B (−1)^(n+m)m/[π√(ω_n m)].

Both insertions preserve the fermionic GSO of the chosen NS or R ground polarisation. The NS spin doublet w therefore supplies this example without crossing to the other GSO ground. The boson and fermion cross-boundary fluxes have no matrix element within the *complete* mixed ground multiplet in this anchored jet: the bosonic term creates a nonzero oscillator, and the fermionic bilinear always has an integer/half-integer pair, at least one nonzero fermion mode. This agrees with exact invariance of h under the co-moving isometry, not with vanishing of all transition matrix elements.

For the fermion normalisation use doubled strip modes u_r=e^(irσ)/√(2π), σ∈[−π,π], on the integer and half-integer lattices according to spin sector (r is now a mode label). The first-order Green identity is

    (s−r)∫ u_r* u_s = −i[u_r* u_s]_{−π}^{π} = sin[π(s−r)]/π.

With the standard CAR fixed by SWY (A.22), J_F=−B∫ψ_a ψ_i in the old pullback convention gives [J_F,ψ_a]=+Bψ_i, [J_F,ψ_i]=−Bψ_a. These are the inverse-coordinate transformations appropriate to J above. The two-positive-modes pair row r,s>0 on opposite lattices has J_F amplitude −B sin[π(r+s)]/[π(r+s)] and [J_F,H] amplitude +B sin[π(r+s)]/π, using that E_pair−E_ground=r+s. In particular if ψ_N=ψ_cylinder/√(2π) is the normalised doubled field, [H,ψ_N]=i∂σψ_N and [J_F,H]=iB[ψ_N,a ψ_N,i]_{−π}^{π}=2iB ψ_N,a(π)ψ_N,i(π). The opposite mode lattices make that bilinear antiperiodic. This is exactly iB ψ_cylinder,aψ_cylinder,i/π, the coefficient and phase from the integrated picture-zero slope. This is the doubled first-order boundary-current version of the same contact. A pair is even in fermion parity, so GSO does not remove the positive-mode pair; the bosonic pair above is independent of the fermionic current sign choice. At a D3 endpoint the spin lift gluing is transported together with this current. In R the matter G₀ obeys G₀²=L₀^m−c/24, up to the usual fixed intercept convention. Covariant transport gives δG₀=[J,G₀] in the regularised old chart, and therefore {G₀,δG₀}=[J,L₀^m]. The nonzero pair row rules out setting the entire matter numerator derivative to zero. This is a matter statement, not a formula for the full ghost numerator. For G=X₀ on the two R picture spaces the actual identity is δG=J_target G−G J_source, following from scalar PCO covariance. SWY A.44 gives the constant co-moving ground block r·Σ/(4π√α') in physical r units (equivalently χ·Σ/2), not a constant old-frame full matrix. Pure DD ghost exception transport was described in §1.

## 4. The retained-projector endpoint and its UV consequence

Let P be the complete retained mixed ground-level projector, K=1−P, h its L₀ eigenvalue, and E=h+ω_n+m the scalar pair excited level. The labels 0 and e below stand for corresponding rows and not superghost occupation numbers. For a fixed finite positive T,

    f_T(L)=(1−exp(−TL))/L, f_T(0)=T.

In a transported chart K and L transform simultaneously. In a regularised old chart, the correct short scalar factor derivative is [J,K f_T(L)]. In the e,0 matrix element with e∈K,0∈P it is

    correct:                 −J_e0 f_T(E),
    frozen K, differentiated L: J_e0 [f_T(h)−f_T(E)],
    omitted projector term:  −J_e0 f_T(h).

The ordinary divided difference of f and δL_e0=(h−E)J_e0 prove the middle equality; differentiating K gives the last. **At h=0 the omitted term is −T J_e0**, still nonzero by the actual two-boson row above. In the exact NS internal homotopy the unchanged b₀ ghost is included; in R one must also transport G between its source and target pictures. For a tube of length t the Duhamel insertion of −δL is [J,e^(−tL)], explicitly (e^(−th)−e^(−tE))J_e0. Adding the differentiated retained projection cancels the retained endpoint; neither the hard/long complementary partition nor the rotated dual endpoint source may be discarded. This is an actual free boundary-shape insertion and finite-cut contact, complementary to D451's *constant separation* derivatives. The D450 inverse-propagator scalar disk supplies a separate common sewing example; D452 gives a noncovariant hard-only counterexample.

There is a stronger quantitative distinction between the two old-frame prescriptions. At coincidence, for a rectangular positive mode cutoff N the positive Fock norm of the bare two-boson component of J|0⟩ is

    B²/π² Σ_(0≤n<N,1≤m≤N) m/[ω_n(ω_n+m)²]
       = B²/(2π²) log² N + O(log N).

For m≥ω, replace the summand by 1/(ωm). The error is bounded by 2/m² and sums to O(log N). The region m<ω is bounded by Σ_ω ω^-3 Σ_{m<ω} m=O(log N). The harmonic triangular sum is (1/2)log² N+O(log N), equally for integer and half-integer n. No positive-norm cancellation between independent bosonic and fermionic excited Fock states is implied by supertrace cancellation. Fermion pair contributions grow only log N, and single-oscillator classical rows are square summable. A fixed residual stub on the pair makes this bare generator row finite. For example its squared sum with e^(−2ℓ(ω+m)) is the exact integral

    ∫_(2ℓ)^∞ (u−2ℓ) log coth(u/4) / [4 sinh²(u/2)] du

before B²/π²; the Laplace representation of (ω+m)^−2 gives this from the half-lattice logarithmic sum and integer geometric derivative. Its small ℓ leading term is (1/2)log²(1/ℓ)+O(log(1/ℓ)).

However the **actual covariant short matter row** is square summable even without adding another stub: since |f_T(E)|≤1/E for h,T≥0 and E≥ω+m,

    Σ |J_e0 f_T(E)|² ≤ (B²/π²) Σ m/[ω(ω+m)^4]
                     ≤ C B² Σ_ω ω^-3 < ∞,

uniformly in N,h,T (for the stated P→K pair row at a fixed ground spin polarisation). In fact the full bound is 7ζ(3)B²/(2π²), since m/(ω+m)≤1, Σ_m(ω+m)^−3≤1/(2ω²) and Σ_ω ω^-3=7ζ(3). For the free R matter numerator a further norm factor √E is allowed by the Ramond algebra: the mixed R matter ground has weight 4/16+6/16=5/8=c_m/24, so G₀²=E on level E. The same estimate with denominator power 3 gives Σ_ω O(ω^-2) and coefficient 1/2 (Σ_ω ω^-2=π²/2). Positive fermion pair NS and R matter rows similarly cost at most 7ζ(3)B²/(3π²) and B²/4, using Σ_m(ω+m)^−4≤1/(3ω³) and the corresponding −3 estimate. A linear classical row has J₁₀²=2B²h/(π²ω³) and |f_T(h+ω)|≤(h+ω)^−1: h/(h+ω)^2≤1/(4ω) gives NS bound π²B²/12; h/(h+ω)≤1 gives R bound 14ζ(3)B²/π². These constants are for the listed individual matter ground-to-excited rows, not a trace over every heavy initial state or a superghost oscillator bound. By contrast the frozen K prescription contains f_T(h)J_e0; it has the bare logarithm-squared norm divergence with coefficient f_T(h)^2 B²/(2π²) for fixed T>0 and finite h, including T²B²/(2π²) at coincidence. Cross terms with the square-summable correct row cannot cancel the divergent vector; a direct Cauchy–Schwarz bound makes them O(log N). These scoped norm bounds expose a precise failure of taking the untransported old-mode limit before attaching the projector contact.

The finite projected J itself does not converge as a finite-norm generator on the original vacuum. The exact target rotation described in §1 is an isomorphism between differently tilted BCFT modules with their own oscillator charts; this is consistent with the divergence and not a target Lorentz anomaly. No unitarity of an un-stubbed old-module infinitesimal generator is invoked, and no claimed cancellation of every physical amplitude's divergences follows.

## 5. External punctures, recoil and residual marked-chain gap

At fixed ξ the lab-coordinate static-gauge field transformation has v^a=B_ia(r^i−Y^i), δY_i=B_ia(x^a−a₀^a)−v·∂Y_i and δA=−Lie_v A. At the flat background v is constant, so the hard photon plane wave pulls back by the phase e^(ik·Bᵀr), while its intrinsic tangent polarisation and canonical kinetic metric have no first-order change. A bulk plane wave of momentum P pulls back under the affine isometry by e^[i(P−R_BᵀP)·ξ] times the wave of rotated momentum. Bulk tensor and spinor sources rotate their entire representation, not just their momenta. Pure ghosts have no target generator. Thus for one hard bulk scalar and total hard tangent photon momentum K, a finite co-moving hard amplitude A in the new plane in lab tangent coordinates obeys at B=0

    δ_B A =
      B_ia { i[(P_a+K_a)r_i−P_i a₀^a] A
             +(P_i ∂_(P_a)−P_a ∂_(P_i)) A }.

This is an identity at fixed instanton position before the collective integral, for an exactly rotated BCFT and fully co-moving states/cutoffs. Its signs follow directly from X'=ξ+R_B(X−ξ). At flat A=e^[i(P_t+K)·a₀] Ã, the tangent phase derivative cancels −iP_i a₀^a. The remaining phase term multiplies (P_t+K)δ^(4)(P_t+K)=0 when integrating the tangent centre in the sense of distributions (before an independent soft insertion). The relative radial measure may be transported with the anchored plane; no extra normal-distance shell is generated by this isometry. A globally fixed unanchored affine source adds the constant B a₀ translation described at the start. Soft recoil and momentum conservation derivatives must be treated together, as in D452 TILT; the current finite-cell construction neither assumes nor proves the final jointly regular local embedding representative at half-order.

The target Noether identity on a punctured surface transports both the actual D3 boundary arc density of §2 and the flux through local-coordinate cut boundaries. The latter acts on the puncture state and its rotated BPZ dual; on a tube it is precisely the Duhamel/retained contact of §4. In an SFT amplitude with an extra finite-momentum scalar, comparison to the differential of the unmarked amplitude must additionally identify the *forgetful marked integration chain*. Its horizontal arc integral cannot simply be equated with the full rotated correlator: the regions near other punctures and artificial cuts, source wavefunctions, exceptional DD packets and induced vertices must be transported. In particular a PCO move is {Q, ξ(p)−ξ(q)}. Moving Q through b insertions produces endpoint/vertical terms, not automatically zero on each cut cell. The unintegrated ghost descendant of §2 can survive a vertical form. The relative 0→e endpoint required by common free short subtraction is concretely −f_T(h)J_e0 (−TJ_e0 at coincidence). The complete physical marked chain must supply this contact or an equivalent canonical transport, alongside the R numerator and external-source changes. This is a quantitative necessary test on matched diagrams, not a prediction of an independently observable finite contact or of the full scalar amplitude.

The separate gauge-pentagon annex shows why simply attaching a distinguished external PCO to every soft-marked cell is insufficient at a real multi-sew corner. It does not disprove existence of an uncoloured physical section and not every noncovariant coordinate prescription defines a physical observable. D453 does not prove physical soft insertion/background differentiation at quantum order, a complete hard/long source scheme in the original SFT coordinates, convergence of the full string oscillator/ghost sums, or uniform real and analytic collective-integral limits. Those are the remaining obstacles to the D425/D431 conditional protection argument.

## Reproduction and prior work

[check_anchored.py](check_anchored.py) checks exact ND/DD Green overlap and classical/ground transition normalisations for several modes, both fermion lattices, projected endpoint sign and limit, matter algebra, all 24 affine phase indices, anchored distance and SWY physical coupling algebra, and a finite numerical cutoff sanity check of the logarithmic norm. The analytic bounds above, not numerical convergence, decide the row estimates. [check_projected_row.py](check_projected_row.py), independently executed by a hostile reviewer, tests the explicit uniform constants and finite-stub Laplace integral. Two separate hostile agents reconstructed the actual bosonic signs, shape and GSO scope, the fermion Green identity and the retained endpoint, and one identified the bare-generator UV divergence and the improved summable projected row. Standard target rotation, free boundary-current, oscillator and SFT sewing ingredients are not claimed novel. Closest primary sources: [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.2,2.4–16,2.22,2.26,3.1, A.22–29,A.33–44,B.1–3), [Moosavian–Sen–Verma 1907.10632v2](https://arxiv.org/html/1907.10632v2) §§2,5 and Appendix A, [Sen–Witten 1504.00609](https://arxiv.org/abs/1504.00609) vertical integration, [Hashimoto hep-th/9909095v3](https://arxiv.org/pdf/hep-th/9909095v3) §4.1–4.3. Compare [D425](../d425/TRANSFER.md), [D431](../d431/TRANSFER-ATTACK.md), [D449](../d449/SHELL.md), [D450](../d450/DISK-AUDIT.md), [D451](../d451/SOURCE.md) and [D452](../d452/TILT.md). No exhaustive priority claim or specialist review.
