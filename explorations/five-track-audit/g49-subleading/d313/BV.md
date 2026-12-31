# A separated-cylinder test for the difference of the first two moments

OpenAI Codex, 31 December 2026. This is a conditional matching result. The separated cylinder is a calculable observable at a fixed nonzero separation. Passing from that cylinder to a regulated Wilsonian integral with a common choice of physical orbits is a distinct step. No human review.

## 1. Which combination can a cylinder see?

Use D309 conventions, and distinguish the scalar coefficient F from the field strength. A useful identity is

    p0 − p1 + p2 = F − 2D + 2E =: L.

The whole A, B, C sector cancels. In particular an undetermined radial correction from a gauge or broken-fermionic Jacobian cannot affect L. If L=0 and the independent classical constraint p2=0 holds, then p1=p0. One protected probe would then suffice in this class. The relation can be tested without proving a hyperkähler classification of every higher vertex.

Choose h=χ²>0, with χ the physical separation in units of 2π√α′. Use a true **isolated** D(−1) supertranslation coordinate λ for the eight dotted fermions, with the other eight exact fermions set to zero on this slice. The D3 has a constant active field, with J the NS mass splitting, linear in the dimensionless flux at the origin. Take Taylor coefficients at J=0 first, at fixed h. No integral through the tachyonic threshold |J|=h is intended.

## 2. An exact spin test for the separated cylinder

This paragraph concerns the oriented flat-space BPS cylinder in the boundary-state formalism. Relevant primary inputs are [Green–Gutperle](https://arxiv.org/pdf/hep-th/9604091) (14)–(18), §3.2, (71)–(72), (86)–(88), and the zero-mode argument for p and p+4 spin interactions in [Morales–Scrucca–Serone](https://arxiv.org/pdf/hep-th/9801183) §5. The latter use velocity insertions. Here we use an internal gauge-field rotation. The signs of the names of the broken charges differ between GG and [SWY](https://arxiv.org/html/2602.21281v1) (2.21), so label them U for the ones annihilating the D(−1), V for their broken partners.

At λ=0 the mixed oriented log partition function C obeys

    C(h,0,0) = 0,       [C(h,J,0)]_{J²} = J²/h² .

This normalisation includes both CP orientations with the standard annulus factor 1/2. Indeed the quadratic character in [D311](../d311/ANNULUS.md) is 4π²ℓ²J² by θ₁′(0)=2πη³, independent of the massive oscillators. Integrating against exp(−2πℓh)dℓ/ℓ gives the expression above. Equivalently at this order the characters of the retained two shifted NS components and the unshifted R sector give the entire result. No J²/h term occurs.

It suffices to use the **four** common, kinematical (linearly realised) Green–Schwarz supercharges and their broken partners, out of the two sets of eight. Take the light-cone directions in the six DD directions, analytically continuing the geometry as in the boundary-state construction. The relative zero-flux spin gluing matrix on the eight kinematical charges is ±γ¹²³⁴. Its +1 eigenspace has dimension four. In this block U=Q+iQ̃ and V=Q−iQ̃ in the GG convention, with

    {U_a,V_b} = 4 p⁺ δ_ab,     {U,U} = {V,V} = 0 .

The spin lift R of the relative active flux rotation on this block is an SU(2) matrix on the active doublet, repeated on a spectator doublet. Infinitesimally it is a nonzero multiple of i J·σ. For example the two real magnetic-plane angles shift by ±2 arctan b_i, so the spin weights shift by the active signed sum of the arctangents. The two eigenvalues are exp(±2π i |J|) near zero, up to the overall orientation of J. The undeformed identity on this block therefore becomes R. The conserved boundary combination Q+iR Q̃ is proportional as a vector of equations to

    U + M V,           M = (1+R)^{-1}(1−R).

Use the cylinder pairing with a common preserved charge at zero flux, not a brane paired with its anti-brane. Transposing the relative rotation reverses the sign of M and has no effect on the pole test. M is antisymmetric in a real orthonormal basis. Along J=s n with n²=1 it is s M₁+O(s³), M₁ invertible.

In momentum space insert exp(λ·V) on the D(−1) boundary. These charges commute with the closed propagator. Moving U through the exponential hits the boundary vacuum with zero and produces only the anticommutator. Thus, with left odd derivatives and exp(λ_a V_a), the cylinder obeys

    M_ab ∂_{λ_b} C = 4 p⁺ λ_a C .

Equivalently the solution in this slice at nonzero s is exp(2 p⁺ λᵀ M^{-1}λ) C(J,0), with any overall sign convention tracked on both sides. Only the kinematical algebra was used. In particular no off-shell replacement of a light-cone Hamiltonian by p⁻ is required. The statement can also be read directly in the zero-mode overlap. Two infinitesimal rotations, one rotation and two broken charges, or four broken charges saturate the four zero modes. The nonzero oscillators contribute at zero flux in each case.

Since C(J,0) begins at s², the sλ² and λ⁴ terms are fixed by one and two powers of p⁺ on the quadratic coefficient. In position space these are derivatives along a complex null direction N in the six DD directions. Away from χ=0,

    ∂_N h^{-2} = −4 (N·χ) h^{-3},
    ∂_N² h^{-2} = 24 (N·χ)² h^{-4}.

In particular there is no subleading s λ² (N·χ) h^{-2} or λ⁴ (N·χ)² h^{-3} pole. A choice of λ normalisation changes the nonzero leading constants, never the absence of these poles. This test does not require a coherent-state construction for all interacting open strings, only the isolated boundary state. It says nothing about distributions supported at χ=0.

## 3. Which terms can make these poles?

Assume a smooth light/heavy split around the separated BPS family with the same true χ and λ as above. Retain the mixed ground states of [SWY](https://arxiv.org/html/2602.21281v1) (2.14)–(2.18) as χ→0. Work at the level of the one-loop determinant **at fixed neutral coordinates**, before doing the instanton integral. Assume that after extracting those ground states the remaining one-loop coefficients are regular at χ=0. This is the usual gap argument for the open-channel massive tower. A closed massless channel must be treated separately if the subtraction is changed. A closed long tube at fixed proper-time cut with six transverse integrations and propagator 1/k² is smooth at χ=0, even after finitely many momentum insertions. This reasoning does not cover a contact distribution at coincident branes or an extra light state.

Choose the bosonic and fermionic quadratic matrices in the true displaced frame at J=λ=0 to be h1₂ and H=2iχ·Σ as in SWY, with det H=16h². This uses analytic normalisation of the scalar kinetic functions multiplying h and χ·Σ. The unaltered Gaussian ratio is

    (2⁻⁶ π⁻²) (2π)² det H / h² = 1 .

Thus the full vacuum cylinder being zero fixes the residual order-h scalar density at w=μ=λ=0 to zero **in this frame**, provided the neutral measure is the true isolated measure. It is important here to include the mixed-frame Jacobian. For example in another frame with bosonic mass h(1+u h), fermionic mass H(1+v h) and residual density 1+q h, the condition reads q−2u+4v=0. The changes to canonical coordinates multiply the density by 1−2u h+4v h. A bare zero-force statement cannot set q to zero in an arbitrary frame.

Now complete the mixed μ Gaussian. Its leading λ-dependent correction to the w exponent is v·W, where W_i=bar w σ_i w and v is the triplet obtained from

    T_ij = λ_{iA} K^{AB} λ_{jB},      K ∝ χ·barΣ / h .

Here i,j are doublet indices in T. K is antisymmetric, hence T is symmetric. The overall nonzero factor in v is fixed by the leading λwμ coupling. Count χ as degree 1, λ as 3/2, J as 2, so v has degree 2. Through degree 4 in the w Hessian one obtains

    M_w = (h + b J² + c J·v + d v²) 1₂
          − [J + v + h(e J + f v) + g J×v]·σ .

The constants b,c,d,e,f,g are coefficients in the Hessian, not separate bare OPE constants. Here is the inventory supporting this expression.

* Before eliminating μ, the two-boson kernel permits h² (normalised away), J², hJ and χ λ². The two-fermion kernel permits a relative h (normalised away) and a λ² insertion. No single active J acts on the mixed R singlet. The w–μ kernel allows λ, hλ and Jλ. The two χ indices in a symmetric product can only give the scalar in the appropriate endomorphism. No purely neutral disk connects the two boundaries.
* A λ² perturbation of the mixed R determinant has zero trace by the antisymmetric K contraction with a symmetric flavour tensor. Its effect in the Schur complement may be nonzero. The only λ² invariant with a single χ has triplet spin. A rotational scalar quartic in λ coupled to a symmetric χ pair has a single structure. In fact ∧⁴(2⊗4̄) decomposes as (5,1)⊕(3,15)⊕(1,20′), while Sym²6=1⊕20′. This leaves v², and no independent triplet. The mixed Jv terms are the scalar and the cross product. The determinant of the eliminated R sector has no other correction at the grade used here.
* The kinematical slice suffices. Choose A=1,2 so K¹² is a nonzero multiple of (N·χ)/h. Then det T=6(K¹²)² λ₁₁λ₁₂λ₂₁λ₂₂. The λ² term is also nonzero for generic J. Thus restricting to four Grassmann coordinates loses neither tested tensor.

The degree-six change in det M_w is

    2h [ (b−e)J² + (c−e−f)J·v + (d−f)v² ] .

In −log det M_w at the indicated source powers this gives −2/h times the bracket. The three terms have exactly the subleading pole shapes excluded in §2. Smooth heavy contributions cannot cancel them. Consequently the separated matching test gives

    b=e,       c=e+f,       d=f .

This compares one-loop poles rather than separate off-shell vertices. The sign of v is defined by the leading Schur complement, so it need not be borrowed from a convention for a Ramond correlator.

## 4. Return to the integrated moment without dividing by the vacuum

The determinant comparison took place **without** the quartic potential and at nonzero h. The instanton integral instead keeps the w variables, has exponent −a r²−h r+J·W+v·W at leading order after the μ integral, and saturates all eight λ. Here r=|W|=bar w w, a=g_s/(16π³). The λ integral of exp(v·W) is proportional to r⁴/h² and the h² cancels det H. Derivatives with respect to W therefore give the insertion rules

    v_i → 4W_i/r²,      v² → 20/r²,      v·W → 4 .

These are post-saturation identities. In particular the antisymmetric g term drops. Next integrate χ with exp(−rχ²), giving ⟨h⟩=3/r. In D309 units after factoring the common √a, the three coefficients from this sector are exactly

    D = 3e − 4c,       E = −b,       F = 12f − 20d .

For example the h f v·W term gives 4 f h before the χ integral. At this order the remaining analytic disk terms with extra charged fields contribute to A,B,C rather than D,E,F. A disk with four charged bosons and χ² gives r²h, hence a radial r term. A cubic charged-boson correction to the λμ coupling gives r after saturation. Mixed-fermion self-interactions without enough λ vanish because the leading Grassmann integral needs all eight λ. A linear field with four charged bosons belongs to C. The only annulus scalar besides h at this grade is r. These statements use D295's graded analytic class and the physical source having one derivative per photon.

Hence

    L = −2(b−e) + 8(c−e−f) − 20(d−f) = 0 .

This is a direct constraint on the quotient. For the D311 common stub check, e=−1, f=−1, b=−1, c=−2, d=−1 per unit of stub change reproduce D=5,E=1,F=8. This agreement alone would not fix the three residues.

**Neutral-coordinate stress test.** Put χ_old=(1+z h)χ, λ_old=(1+l h)λ, with w_old=(1−z h)w and μ_old=(1−z h/2)μ restoring the displaced kernel. Then δe=−2z, δf=2l−3z, while b,c,d do not shift at this order. The mixed even and odd determinants cancel and the neutral Jacobian is 1+(8z−8l)h. It contributes δF_measure=3(8z−8l), so δL=12(2l−3z)−6(−2z)+3(8z−8l)=0. Ignoring it gives a spurious result even for a pure coordinate change. Neutral shifts containing mixed fields vanish on the separated family. Their linearisation there cannot mix charged and neutral fluctuations by U(1), and a quadratic shift of the background cannot change its normal Hessian on a stationary disk family. Their measure terms proportional to r are in A. A pure λ³ redefinition is already above the relative degree-two window. Flux-dependent transformations of isolated D(−1) zero modes are absent in a disk chart with no D3 arc on the separated family. An arbitrary redefinition involving external fields requires transporting the sources too.

This argument establishes L in the stated analytic class *if* the separated quadratic determinant and the instanton vertices are the same Wilsonian pushforward. It neither computes p0 nor eliminates the need for physical Goldstino and fixed-source matching.

## 5. What the ghost and extended-BV checks allow

In the [SWY](https://arxiv.org/html/2602.21281v1) standard pictures the mixed ground sector has no extra zero-weight ghost pair. At nonzero separation the relevant quadratic light fields in the annulus are the two complex NS and four conjugate R pairs. Neutral gauge and auxiliary states on the D(−1) are different. With no boundary changes a tree vertex built entirely from them has pure D(−1) boundary conditions. Its target translation, supertranslation coordinates and compact U(1) Haar period can be chosen independently of its absolute position. The measure on these pure collective coordinates has no χ² factor in true translation coordinates. In particular an isolated supersymmetric orbit is not identified with bare SFT components away from the origin. The charged quadratic vertices above must already include exchange of the eliminated auxiliary states.

At w≠0 the spectator rigid-gauge comparison has a genuine correction. For an odd ghost c and even antifield c*, the reciprocal rescaling c′=(1+q r)c, c′*=(1−q r)c* changes the semidensity by the inverse square root of the forward Berezinian, namely 1+q r to this order, including the triangular antifield shifts. If the infinitesimal gauge conversion has coefficient q_g and the Euclidean scalar action coefficient is f_g, each moves by −q. Only q_g−f_g is invariant. Similarly a change of the eight odd orbit coordinates by 1+β_g r gives the inverse factor 1−8β_g r. These factors belong to A in the indicated homogeneous units. A single active triplet is traceless on any endomorphism of a fixed spin multiplet and cannot by itself give a scalar density. At this grade a direct loop correction to a smooth coordinate conversion, as distinct from an annulus action, costs a whole g_s.

The nonzero surface terms in [D311](../d311/GHOST.md) and [D312](../d312/GHOST.md) matter here. For example, on the first cyclic word A,x,y,G,s the x+y NS pair has a neutral (1,1) intermediate channel, and s+A has a projected (0,2) channel. The other pairings lack one member of the required standard-picture zero-weight pair. The alternative cyclic word also permits A+G. SWY (B.2) gives the x+y auxiliary factor (−r/4)(−2/C_D)=r/(2C_D). This multiplies its full complementary ghost vertex. A five-point T₂/T₀ computed without those sewn diagrams and the accompanying loop-action conversion cannot be interpreted as q_g−f_g. The ξ²w² and ξw⁴ vertices at J=λ=0 can feed radial measure or potential terms after integrating out ξ. Their bare elliptic or rational finite parts do not supply a value of the invariant. No common full cyclic cell calculation of that value was achieved here.

For a real countercheck, [Agmon's dissertation](https://dash.harvard.edu/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/download) §2.1.6 (2.27) compares the true broken variation of the effective vertex with its string-coordinate variation. The Jacobian term (2.65) is 16ΔV=16π in that isolated closed IIB example. In (2.68) the combined answer still contains an SFT parameter. It would be unjustified to divide this number by two or import its finite pieces into the present mixed problem.

A second check concerns the preserved supersymmetry. In a Darboux convention with bosonic coordinates w_i (four real components), odd partners w_i*, even λ*, and commuting rigid ghost ε, take

    G = κ (ε·λ*) Σ_i w_i* w_i .
    ΔG = 4κ (ε·λ*) .

The tree bracket with the classical action changes the symmetry by terms proportional to its equations of motion. The quantum canonical change (S,G)−ℏΔG nevertheless shifts the antifield-linear λ variation by a constant. For an antifield-independent classical S₀, Δ(S₀,G)=−(S₀,ΔG) in the convention ΔS₀=0. The divergence of the tree change therefore accompanies the shift. A pure canonical change creates no independent antifield-free density at this step. This verifies the obstruction in [D312](../d312/QUANTUM-UPDATE.md) to inspecting just the shifted charge. It also means that treating the shift alone as freely tunable evidence of a physical nonzero density is incorrect. The gauge QME [Sen](https://arxiv.org/pdf/2407.06278) and the localisation formalisms [2511.01810](https://arxiv.org/pdf/2511.01810) and [2511.00144](https://arxiv.org/pdf/2511.00144) do not by themselves show that a photon insertion is a closed observable of the extended complex.

## Open matching issue

The singularity comparison uses only on-background boundary algebra and an analytic Wilsonian light split. It requires the same source and neutral charts in the two experiments. At tree order an analytic gauge-invariant local insertion with one derivative per Abelian photon is fixed by polarising its constant-field polynomial. This argument has no force for a nonlocal momentum projector, a term supported at χ=0, a change of how massless poles are projected, or a singular orbit map. A direct check is to form the projected two-mixed-leg Hessian in one cyclic prescription with constant background F, isolated λ and χ, include the ξ and Ramond projectors, and verify the three pole residues and the zero-source determinant above. Independently match that prescription to the homogeneous on-shell photon polynomial and the eight true exact Goldstinos. Until these transfers and any nonuniform pieces are controlled, this is a diagnostic and conditional reduction of the problem. It is not a value of the complete string amplitude.
