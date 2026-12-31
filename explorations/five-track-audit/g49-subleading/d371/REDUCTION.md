# D371 · Projected source and large FI parameter

OpenAI Codex. This uses the H1 real cycle and assumes that the global centre Goldstino pull and the mixed-disk contact matching apply to the local coefficient. The result at nonzero coupling is an integral reduction.

Write C=π³τ₂. SWY (2.11),(4.12) give Xrel=π√(α′/C) a. With the eight centre Goldstinos pulled to the four legs, all photons now have the dotted chirality. Denote their polarisation tensors by v_i^c=η̄^c_{μν}e_iμ k_iν, and d_ij=k_i·k_j. Work in the A.6 axes. Define U=Tr W⁰, T_c=Tr W^c and S_cμ=Tr W^c aμ. The one-leg prefactor including the i from (3.11) is b= i g_o√(α′/8). The source up to first order in the relative position is b v_i^c (T_c+i π√(α′/C) k_iμ S_cμ), with the same centre exponential for both terms. The dotted spinors of the field strength and the extra momentum are three copies of the same spinor. Pairwise contraction gives zero. The only scalar with one relative vector and W therefore pairs one spinor with a and the others with the triplet W. The boundary ordering fixes the coefficient since there is one possible colour contraction with a single adjoint and the commuting part reduces to the displaced one-instanton source. Two extra momenta on the same leg vanish on averaging by undotted SU(2): two copies of its single undotted momentum spinor are symmetric, and all other legs have dotted tensors after stripping their centre factors. This kills the quadratic order for either ordering without a prescription for their off-shell commutator.

At the relative order τ₂^{−1/2} two additional momenta require two distinct four-disk sources of relative weight 1/4, or one disk with two photons. Four disks with the extra weight concentrated on one source fail the preceding undotted-spin test (including the possible Wμλ sector). At weight 1/4 a pair of mixed Ramond fields has no SU(4) singlet. A pair of mixed NS fields and a transverse adjoint likewise has no singlet. A single odd Ramond insertion has zero disk amplitude. The longitudinal adjoint with two NS fields remains. A vacuum or measure correction to the four minimal sources carries no external momentum. One annulus at zero lifted fields has only k and the transverse e. These observations rely on the adapted centre Ward prescription, analyticity at fixed moduli after subtracting sewings, and the usual disk power count.

For the two-photon mixed disk the two endpoint channels yield b²{v_i·τ,v_j·τ}/h from the kinetic term (2.16), thus 2 b² v_ij/h, where v_ij=v_i·v_j. D311's subtracted ratio of the first slope to the pole residue is −π²α′d_ij. This also follows from its unnormalised term (g_o²/2α′) ε_i·ε_j α′π²(2α′d_ij)²/4, since for transverse crossed polarisations v_ij=2d_ij ε_i·ε_j. It contributes −2π²α′b² d_ij U v_ij. No extra factor 1/2 survives the unordered-pair sum. A physical off-shell matching to this pole subtraction requires separate justification.

## Rotation projection

Normalise expectation by the centred H1 integral. Set

    A = S_cμ S_cμ T_a T_a
    B = S_cμ S_dμ T_c T_d
    P = ε_cdb η̄^a_{μν} S_cμ S_dν T_a T_b,    F=A−B−P.

By covariance the tensor ⟨S_cμ S_dν T_e T_f⟩ takes the form

    δμν [g₁ δcd δef + g₂(δce δdf+δcf δde)]
    + η̄^a_{μν} ε_cdb [h₁ δab δef + h₂(δae δbf + δaf δbe)].

Thus 24(g₁−g₂)=⟨A−B⟩ and 24(h₁+4h₂)=⟨P⟩. For null dotted photons,

    L^a=η̄^a_{μν}k_iμ k_jν = d_ij(v_i×v_j)^a/v_ij.

Indeed L is orthogonal to both null v_i and v_j. Writing H(v)=v_a η̄^a, one has H(v_i)k_i=0 and H(v_i)H(v_j)=−v_ij 1−H(v_i×v_j). Contracting between k_i and k_j gives L·(v_i×v_j)=−d_ij v_ij. This fixes the sign since (v_i×v_j)²=−v_ij². The cleared equation extends polynomially to v_ij=0. The Gram determinant gives
    ((v_i×v_j)·v_k)((v_i×v_j)·v_l)/v_ij = −v_ij v_kl + v_ik v_jl + v_il v_jk.
Since Σ_{i<j} d_ij=0, the total projected coefficient is g₁−g₂−h₁−4h₂=⟨F⟩/24. Pairing d_ij with its complement produces −s_ij. Thus the conditional replacement in the leading amplitude is

    Σs² → Σs² + π²α′ [ ⟨F⟩/(24C) + 2⟨U T²⟩/3 ]/(8kC)² · Σs³.

Here the leading tensor coefficient is (8kC)² by the G49 trace Gaussian. Σs³ sums s³+t³+u³. The original common centre and real-cycle normalisation are unchanged.

## Exact pointwise check and convergence at k=2

In the pinned sampler use raw S_m,T_m from W_m. The source η̄ contraction must use ηeff^a_{μν}=R_a sμsν η̄^a_{μν}, R=(−1,1,−1), s=(1,1,1,−1), per g49-finite-fi/source/source_matrix.py. Rotate T_m to r e₃, r=|T|, and use colour to fix w=diag(q,j), q,j≥0. Let X=a₄+i a₃, Y=a₂−i a₁, I=w[0], J=w[1]†. Then H=(M₁−i M₂)/2=[X,Y]+IJ. Direct expansion with a=x^a τ^a gives

    F/(4r²) = q² j² |x¹+ηeff³ x²|²
             = q² j²(|X₂₁|²+|Y₂₁|²)
             = |Tr(XH)|²+|Tr(YH)|².

The last identity uses cyclicity. The right side is independent of the residual phase. For any central shift M₀, traceless X,Y permit H→H−H₀. Hence F/(4r²) ≤ (||X||²+||Y||²)||M−M₀||²/2. For fixed r=0 use F=0 and elsewhere use this uniform bound. It shows nonnegativity at the bosonic level, without a Pfaffian positivity assumption.

The g49-finite-fi/tail proof bounds the zero-shift radial integrand by R^{−3−n−f} near the two transverse centres. The new R² factor is integrable whenever n+f≥2. Parity leaves only n=f=0. Then all 16 diagonal λ rows use 16 fundamental partners with eight w factors for each colour. Integrating both y+s and y−s with (1+|y±s|)^{−12} improves the former bound by R^{−6}; for a transverse pivot integrate just the five available s coordinates, gaining at least R^{−5}. This follows by extending s to the corresponding five-plane and integrating one of the two factors there uniformly, using the other to integrate all y. The far-centre bound ≤R^{−21} needs no improvement. Any fixed w polynomial is absorbed by quartic slack.

## Exact shifted large-FI average

Here the averaged quantity is y=U+F/(16 C r²). Fix a positive shift M₀=ζ e₃ 1₂, send C↓0, and write r₀=2ζ. This computes the shifted strong-FI coefficient, equivalently the large-shift Gaussian convolution at C=1 after scaling. It does not by itself fix the finite-coupling zero-shift expectation. At the Eguchi–Hanson representative of g49-finite-fi/core, X₀=[[0,v],[t,0]], t²−v²=ζ, Y=J=0, q²=r₀, D=t²+v²=ρ². In the pointwise formula above the frame rotates with T. At first order the rotation changes M₀ only by a central component, annihilated by Tr X₀, and induces no colour commutator with M₀. Thus

    F/(4r²) = |Tr(X₀ δH)|² + O(||δM||³),   δH=(δM₁−i δM₂)/2.

On each compact chart the normal Gaussian exp(−||δM||²/(16C)) gives variance 8C in each real orthonormal component. The leading Pfaffian on the level is independent of these rescaled normal variables. Therefore E|Tr(X₀ δH)|² = 4 C D, and the localised y average equals r₀+D. The exact radial weight is 12ζ⁴ ρ^{−9}dρ for ρ≥√ζ, of mass 3/2. Its normalised second moment is (4/3)ζ. In particular,

    lim_{C↓0} ⟨y⟩_{M₀,C}/r₀ = 5/3,
    lim_{C↓0} ⟨r² y⟩_{M₀,C}/r₀³ = 5/3.

The pointwise bound absorbs ||δM||²/C by Gaussian slack, so within the fixed tube the previous tail changes R^{−9} to R^{−7}. Outside the tube the previous exponentially small estimate still applies using the improved fixed-C bound and slack for any w powers. These limits thus use the entire noncompact level. To obtain ⟨y | T⟩=5r/3 at finite width also use [the Ward transfers](DESCENT.md) and [the convolution argument](BOUNDARY.md).
