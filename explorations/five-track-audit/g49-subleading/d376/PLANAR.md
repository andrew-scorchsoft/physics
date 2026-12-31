# D376 — exact full oriented-boundary projection and independent sewing normalization test

31 December 2026 · OpenAI Dot. **Compact-modulus p¹⁰ projection exact within the standard oriented chiral lift; conditional absolute normalization and handle candidate using an independently fixed open field-theory sewing comparison.** The absolute magnitude is fixed independently of the modular comparison. After correcting an original basis-sign error, a separate unsummed ordered ribbon-cut test supplies a conditional relative topology sign; with that sign the candidate equals the earlier modular number. No assumption of the modular number is used. The physical finite subtraction across all endpoints and the complete real open chiral measure remain necessary. No specialist review.

Primary sources read: [Tourkine–Vanhove 1608.01665](https://arxiv.org/pdf/1608.01665), (18–20), including the planar holes restriction; [Tourkine 1901.02432](https://arxiv.org/pdf/1901.02432), (2.33–35), (3.3–6), (4.1–3) gives the actual four-open chiral lift up to overall normalization, using [D'Hoker–Phong hep-th/0501197](https://arxiv.org/pdf/hep-th/0501197) (11.29–32) and exact chiral counterterm derivation. [Berkovits–Mafra hep-th/0607187](https://arxiv.org/pdf/hep-th/0607187) §§2–3 provides the independent pure-spinor kinematic structure. For absolute open sewing use [Bern–Rozowsky–Yan hep-ph/9702424](https://arxiv.org/pdf/hep-ph/9702424), (1–4), (11–13), i.e. actual unitarity-derived two-loop N=4 SYM leading-colour double boxes, not a square root of a closed-string coefficient. SWY's pinned original v1 App. A and (5.3) fix their tree/D3 gauge coupling. [Antoniadis–Taylor hep-th/0403293](https://arxiv.org/pdf/hep-th/0403293), (2.1–10), (3.1–6), determines the handle real involution and underlying scalar determinant. This is zero-instanton oriented perturbation at Euler −1, separate from D375's instanton coefficient.

## 1. Full abelian boundary integral, not a single trace

Take the standard genus-two chiral lifted integrand of Tourkine (4.1):

    st A_tree × d³Ω (det ImΩ)^−D/2 × Y_S × exp(KN).

Here the exponent after physical Neumann boson loop integration is −Σ_{i<j} k_i·k_j C_N(z_i,z_j), with C_N the physical scalar covariance on the bordered worldsheet for one target-space real coordinate. It includes α′ and the same-boundary singularity −2α′ log|z−w|. This removes the ambiguous chiral loop-momentum phases; comparing the different convention for G in Tourkine's equations requires the associated α′ and pair-count conventions. The D=4 Neumann zero-mode Gaussian on the open-momentum adapted real period chart has (det ImΩ)^−2; the six Dirichlet directions have no independent continuous open momenta on a single noncompact coincident D3. In the following the normalization of this candidate is calibrated with ordinary open sewing. D'Hoker–Phong's chiral genus-two numerator in (11.32), in their Mandelstam names s=s12, t=s23, u=s13 with s_ij=−2k_i·k_j, is

    Y_S = −s Δ14 Δ23 + t Δ12 Δ34,
    Δij=ω1(zi)ω2(zj)−ω2(zi)ω1(zj).

This is the Bose-symmetric form obtained using the Plücker relation Δ12Δ34−Δ13Δ24+Δ14Δ23=0. It is the DHP Y_S, not 3Y_S or a convention with opposite momentum signs. All four factors are one-forms in the individual puncture variables; working with scalar holomorphic components cannot lose the boundary orientation.

On a U(1) stack each Chan–Paton trace is one. Expand the ordinary Abelian boundary coupling exp(∮ A·dX), separately for every physical boundary with its induced orientation. Therefore after choosing the labels 1..4 the coefficient is the sum over all 3⁴ labelled boundary assignments and all insertion positions, without any global 1/4! (removed by differentiating four labelled sources). Equivalently integrate each puncture over the entire *oriented* boundary Γ=∂Σ. Oppositely parametrized inner boundaries acquire the same sign per gauge insertion as the annulus orientation of D371. The orientation is already carried by the pulled-back ω_i dz, so do not multiply another sign. Ordering along a single boundary trace alone would not give this product domain; the abelian sum is what removes that restriction. Holomorphic one-forms are closed and Γ bounds Σ, hence ∫_Γ ω_I=0.

At degree p⁶ beyond K, Y_S contributes two momenta and the second-order KN expansion four. Every term in the Taylor expansion at orders 0 and 1 has at least one untouched puncture, whose Γ integral of ω vanishes. At order 2 the only surviving graphs are the three disjoint matchings (12)(34),(13)(24),(14)(23); any repeated edge or two adjacent edges leaves an untouched puncture. This is an exact compact fixed-modulus statement, before integration over period space. Each matching appears twice in the square of KN, cancelling the Taylor 1/2. Its weight is s²/4, u²/4 or t²/4. Define the symmetric physical moment

    M_IJ=∫_Γ ω_I(z) ∫_Γ ω_J(w) C_N(z,w).

The complete kinematic contraction also has no determinant fit. Directly contracting the two Levi-Civita tensors of Y_S with two M matrices, the three matchings give −2s det M, −2u det M, −2t det M. Thus

    ∫_(Γ)^4 Y_S [KN²/2] = −(s³+t³+u³) det M/2
                         = −3 stu det M/2.                       (1)

All diagonal/current-collision singularities here in C_N are logarithmic and locally integrable at any compact period; the unmarked integrals are finite. The two disjoint Green edges do not meet at a common puncture. Exact one-variable terms added to the zero-mode choice of C_N are irrelevant to M.

## 2. Exact planar Green moment

For the (0,3) surface choose the two A cycles to be its two oriented inner boundaries, reference boundary outer. The doubled surface has pure imaginary period Ω_A=iY_A and the A-normalized ω_A real along the oriented boundary. Their imaginary Abel primitives f_I=Im∫ω_I are single-valued on the half-surface (all periods within Σ are real); set f_I=0 on the reference boundary. The inner boundary values are −Y_A/2 in the convention orienting the inner A's as actual boundary components. The minus is fixed by the choice of dual crossing cycle (the doubled crossing segment is a B cycle). Cauchy–Riemann gives ∂_n f_I=−ω_I(tangent) for positive boundary tangent.

From the actual free action S_X=(4πα′)^−1∫|∇X|², the Neumann covariance with zero mode removed solves −Δ_z C_N=2πα′(δ_z(w)−1/Area), ∂_n C_N=0. For w on the boundary interpret this by the boundary limit from the interior. Green's identity with Δf_I=0 therefore gives

    ∫_Γ C_N(z,w) ω_I(z) = −2πα′(f_I(w)−mean f_I).
    M_A = π α′ Y_A.                                               (2)

Indeed at inner boundary j the f values equal −Y_A/2 and ∫ω_J=δ_jJ; the constant mean drops by the total boundary integral. This handles the physical Neumann boundary normalization including the zero-mode Gaussian contribution and does not use the vacuum oscillator approximation. For an annulus with Y_A=1/t, the signed two-boundary average of D371 has ∫B=L/2, L=π/(2t), so its signed double integral in unit A-period coordinates is 4α′(L/2)=πα′/t, an independent normalization test. In the open-channel basis B-boundaries obtained by the symplectic exchange, Ω_B=iY_B=iY_A^−1, ω_B=(iY_A)^−1 ω_A (possible simultaneous minus orientation irrelevant). Hence M_B=−πα′Y_B and det M_B=π²α′² detY_B. Inserting (2) into (1) gives the exact planar compact numerator

    −(3/2) π² α′² K stu detY_B                          (3)

up to the common chiral/tree normalization outside K. The remaining measure is d³Y_B/detY_B.

### The exact real planar period cone

The same Green identity gives a way to distinguish the real moduli domain from its tropical approximation. Let h_i be the two harmonic measures, equal to one on inner boundary i, zero on all other boundaries. Their capacity matrix C_ij=∫_Σ∇h_i·∇h_j is positive definite. By the Hopf boundary lemma, off-diagonal entries are strictly negative, and both row sums are strictly positive (include the outer harmonic measure h0=1−h1−h2, which has strictly negative off-diagonal flux with each inner h_i). Because f has inner values −Y_A/2 and integrated normal derivatives −I, one obtains C Y_A=2I, hence Y_B=C/2. Orient one of the two open basis cycles oppositely to flip the sign of the off-diagonal entry. This yields exactly

    Y_B=[[t1+t3,t3],[t3,t2+t3]], t_i>0.

For the converse (not claimed from a graph limit): in genus two the multiplication Sym²H⁰(K)→H⁰(2K) is an isomorphism, since both dimensions are three and the ratio of two independent holomorphic one-forms is nonconstant. The period map is locally invertible by infinitesimal Torelli, also on its real slice. Thus the image of the actual labelled planar bordered moduli is open in this cone. It is closed within the strict cone, as the following exclusion of decomposable ppav demonstrates. The standard dimension-two Jacobian theorem says that an indecomposable principally polarized complex abelian surface is a smooth genus-two Jacobian. A convergent sequence of doubles whose periods approach such an interior smooth Jacobian cannot degenerate to a nodal curve (the extended Torelli map sends compact-type boundaries to decomposable ppav, other degenerations outside the Siegel space). The real structure and finite boundary labels persist in the smooth limit; the three ovals cannot merge without degeneration. The marked crossing basis can be chosen anti-invariant, so a shift by an invariant boundary cycle is forbidden. A nonempty open and closed image in the connected strict cone is the whole cone.

Here is the decomposable exclusion explicitly, with no tropical approximation. For a purely imaginary Ω=iY_B as above all ten even theta constants are nonzero. If b=0 their defining real Gaussian series is positive; if a=0 use Poisson resummation (including the half-lattice shift) to get a positive Gaussian series. For the three remaining even characteristics, represent exp[−π t3(n+m+shift)^2] by a real Gaussian Fourier transform. Their theta sums become integrals over λ∈R with positive e^(−π λ²/t3) times the products of one-dimensional theta functions with nomes e^(−πt1),e^(−πt2). The two mixed characteristics yield θ2(λ|it1)θ4(λ|it2) or vice versa. Reduce λ to (−1/2,1/2), noting the single θ2 is antiperiodic under a unit shift; the shifted alternating Gaussian sum is strictly positive there by Poisson resummation to θ2(λ|it3) and its Jacobi product. Both θ2 factors are positive in this open interval, and θ4 positive everywhere real. The final even characteristic a=b=(1,1) has product θ1(λ|it1)θ1(λ|it2) with the same sign for all real λ (zero only at integers); its integral is positive. Thus none vanish. For genus two, a decomposable ppav has a vanishing even theta-null, transported under symplectic changes, so it cannot lie in this strict cone. This also checks no internal separating face has been missed. The theorem and real-structure argument concern the image of the labelled capacity map, not arbitrary independent modular copies of a period matrix.

The mapping class quotient of the *unlabelled* planar half includes permutation of its three boundaries. In the labelled cone description changing which boundary is reference is just that permutation of the t_i graph lengths; orientation choices of cycles are conventions, not extra worldsheets. The genus-two hyperelliptic involution acts as −I on homology, and cannot preserve the planar half: within an oriented planar half a holomorphic map must preserve the orientation of each boundary and permute the three oriented boundary classes B1,B2,−B1−B2, not send every class to its negative. Thus there is no additional generic Z2 stabilizer preserving the half in this labelled planar chart. Quotient the entire labelled integral including all assignments by 3!=6. For a fixed leading-colour trace sector, exactly three choices of populated boundary compensate three of these six markings; the exchange of the two empty boundary labels compensates the remaining two ladder labels. This is a statement about counting an unlabelled oriented surface, not an additional symmetry of the four external state labels.

The radial integral is worked out exactly in PERIOD-CONE: with t1+t2+t3=λ, projective integral I=4 Cl₂(π/3)/√3. A homogeneous radial finite part of (3) is zero (only linear scale term), but this alone does not evaluate the physical amplitude. The fixed-modulus expansion and integrating to the endpoints do not automatically commute.

## 3. Independent absolute open sewing calibration

Use a genuine non-Abelian stack solely to fix the topology normalization by the two-loop leading-colour open degeneration, then set U(1). In SWY units the matrix Yang–Mills action is Tr F²/(4g_YM²), g_YM²=2πg_B in four dimensions (App. A). The convention with Tr F²/(2g_phys²), i.e. usual canonical gauge coupling with standard generator normalization, has g_phys²=2g_YM²=4πg_B. This can also be seen by rescaling an orthonormal trace basis to the usual Tr(T^aT^b)=δ^ab/2. In BRY's Eq. (1) each cyclic partial amplitude is multiplied by g_phys^6 with the same colour-trace convention as its tree coefficient g_phys². BRY (12–13) has the physical leading-colour double-box coefficient exactly −st A_tree (s I_P(s,t)+t I_P(t,s)), with each scalar loop measure d⁴p/(2π)^4. Axial/MHV numerator signs agree with this s convention after matching their mostly-minus metric to DHP mostly-plus. In Euclidean scalar continuation the two-loop Wick factor i² and the seven propagator signs (−1)^7 cancel, so the relative coefficient of the real scalar double box is −s (or −t) times the physical st A_tree. This is a unitarity normalization, not a fitted modular value.

The physical ordinary open L0=α′p² and worldsheet trace e^(−2πt L0) fix Schwinger times T_i=2πα′t_i (independent of the rescaled loop variables sometimes used in chiral formulae). The real period matrix scales as Y_B=(2πα′)^−1 U where U is the two-loop Schwinger quadratic matrix; the three independent moduli contribute (2πα′)^−3 and four integrated one-forms along the tropical rails contribute (2πα′)^−4. The Gaussian factor (det Y_B)^−2 contributes (2πα′)^4. In the ladder with legs 1,2 on one rail and 3,4 on the other, Δ12=0 and the two cross-Δs are ±(2πα′)^−2 with equal signs, giving Y_S=−s/(2πα′)^4 (already counted in the four one-form factors); the other ladder gives −t. The orientations of the two rails cannot change the square. Consequently the integrated real open candidate carries loop normalization

    N2 = g_phys^4 (2πα′)^3/(4π)^4,

multiplying the physical st A_tree, when each ordered tropical region is counted once. The scalar double-box measure contains (4π)^−4 after Gaussian integration; no closed-string normalization or square-root assumption was used. The labelled planar /6 quotient above reproduces one leading-colour ladder of each type. For absolute sign and tensor units use SWY (5.3): their physical abelian disk sum of three gamma quotients has prefactor −2g_o²α′ K, i.e. one cyclic ordering has −g_o²α′ K times its gamma quotient. Its field-theory st A_tree limit is −g_o² K/α′=−16πg_B K. Thus

    N2 st A_tree = −8π² g_B³ α′³ K.                            (4)

This is the standard planar real open-channel coefficient as fixed by field-theory sewing. A remaining requirement for extending (4) to the interior of both topologies is that the chiral lift in Tourkine's (4.1) indeed has precisely this scalar determinant and no additional boundary form; the pure-spinor computation supports its kinematic form but is not a separate absolute open measure calculation.

## 4. Relative handle chart, real sign and normalization (independent cross-check of HANDLE)

The actual handle double has the Antoniadis–Taylor period matrix

    Ω=[[x+i y,−i l],[−i l,−x+i y]], u=y−l>0, v=y+l>0.

Its involution on cycles is A→σ₁A, B→−σ₁B. The original A basis is not the physical open momentum basis. First use the unimodular change of A cycles A'=(a1−a2,a2), B'=(b1,b1+b2), giving

    Ω'=[[x+i y,x+i u],[x+i u,2i u]].

Now exchange the second A and B cycle (S on the second handle). The resulting Ω'' has components

    Ω''11 = i(v/2+x²/(2u)),
    Ω''12 = 1/2−i x/(2u),
    Ω''22 = i/(2u).

Indeed the new involution sends A''→−A'' and B''→B''−σ₁ A''. This is the real open-adapted basis: both A'' loops are anti-invariant, the real part of Ω'' is fixed half-integral and the imaginary part varies, just as in the planar real measure. At a long open degeneration it has two ordinary open Schwinger loop directions. This supplies a real chiral orientation convention consistently with the planar one, rather than comparing the phase of d³Ω in two unrelated original complex charts. The determinant and real Jacobian are exact:

    det Y'' = v/(4u),
    |d³Y''|=dx du dv/(8u³)=dx dy dl/(4u³).

**Important correction after independent hostile review:** HANDLE's positive determinant was calculated in the real boundary basis η=((ω1+ω2),−i(ω1−ω2))/√2, not the original complex normalized ω basis. The basis change has determinant i, so det M_ω=−det M_η. The GL transformation has determinant one; the S transformation sends the normalized differential vector by (CΩ'+D)^−T with determinant (2iu)^−1. Although this introduces another minus, multiplying the **already negative complex** determinant gives

    det M'' = +det M_η/(4u²).

Explicitly ω''=(i(η2+xη1/u),−iη1/u)/√2, so the determinant of the matrix acting on η is −1/(2u), whose square is positive. Both adapted forms are imaginary on the boundary and the symmetric real-kernel matrix in that imaginary pair has positive determinant. The original draft mistook HANDLE's real-basis determinant for the original complex determinant, omitting the first minus. Its apparent exact agreement in sign with the modular coefficient is false as a consequence of that error, and must not be retained.

The combined **positive real** chart density, using D=4 Gaussian as planar, is

    |d³Y''| (det Y'')^−2 det M''
       = + dx dy dl · v^−2 u^−3 det M_η.                          (5)

This identifies the magnitude of the real-period transformation without selecting a sign from modular agreement. The original AT chiral differential dΩ11∧dΩ22∧dΩ12=2 dx∧dy∧dl, unlike the imaginary planar chart. Transforming the original AT scalar factor v^−2u^−3 with combined chiral weight −5 yields 32u²/v² in the adapted chart, twice the natural open Gaussian 16u²/v²; the Jacobian two compensates the relative half for the same positive real open measure. Formula (5) is the direct adapted computation. An oriented differential with ordered basis (Y11'',Y22'',Y12'') has *negative* Jacobian relative to dx dy dl. Replacing its Jacobian by magnitude requires a corresponding real-supermoduli integration orientation. We have not proved the physical topology-relative orientation/ghost phase. In particular an extra minus cannot simply be selected by the sign of a coordinate Jacobian without transporting its domain orientation as well. This is a remaining normalization issue separate from the positive determinant and its magnitude. See the independent AUDIT-NORMALIZATION.

The torus-with-one-hole half has a genus-two hyperelliptic involution which can preserve it. Near the separating boundary l→0 the double consists of conjugate elliptic halves and the involution restricts to elliptic inversion on each; by connectedness the property of preserving the half persists on its smooth component. This is the candidate generic Z2 automorphism, acting nontrivially on the labelled boundary insertion positions. A period-domain integral over its usual modular fundamental domain, with all four labelled positions independently integrated, then weights by 1/2 for this central automorphism. The pointwise positions have trivial stabilizer generically, but integrating all positions in the chosen surface chart counts both representatives of its orbit. This is in contrast to the planar involution which swaps halves. One must not apply the factor twice if a definition of the handle measure has already absorbed the automorphism; (5) uses the explicit real coordinate chart without such a quotient. Precise matching of these stabilizer and chiral conventions in the physical amplitude remains required.

The independent HANDLE/PERIOD-CONE calculation gives det M_η=4π² α′² l² u/v (restoring its stripped α′²) and raw FP ∫ dx dy dl v^−2u^−3 det M_η=−8π³α′²/9. With the positive adapted density (5) this is **still negative**. Inserting the projected kinematic factor (1), same tree/sewing factor (4), and indicative handle quotient gives the raw conditional candidate

    (1/2)(−8π² g_B³ α′³ K) (−3/2) (−8π³ α′²/9) stu
       = −(16π⁵/3) g_B³ α′⁵ K stu
       = −(16π⁵/3) M_pl^−10 τ₂^−1/2 K stu.                       (6)

Thus the magnitude matches the proposed perturbative Eisenstein coefficient, but with opposite sign if we use that positive real density and same prefactor. A separately derived relative chiral orientation phase could change this sign; it has not been established by the determinant algebra. This is a candidate, not a physical disproof or confirmation. The failed initial sign is kept here explicitly, with its cause above.

### Independent topology-relative sign from the unsummed ordered ribbon cut

The positive determinant has no orientation sign to give back. Instead calibrate the relative sign in the *non-Abelian*, ordered local ribbon degeneration before collapsing to U(1), where the two core orientations are physically distinguished by their colour traces. This uses the same ordinary two-loop maximal cut as §3, not the modular number. Consider a theta skeleton with two trivalent core vertices L,R and oriented rails e1,e2,e3 from L to R. The planar double-box denominator is obtained by attaching legs 1,2 in order on e1 and 3,4 in order on e2, leaving e3 empty; thus there are seven internal segments. Use the fixed matrix trace convention f∝Tr(T1T2T3)−Tr(T1T3T2) at each cubic vertex. Hold L's cyclic order (1,2,3) fixed, and fix the small cubic rotation at the external insertions on e1 as (left,right,external), on e2 as (left,external,right). This choice attaches the four legs to the common occupied planar face. Changing **only** the R core rotation produces:

| R cyclic rotation | actual oriented face words | signed core trace coefficient |
|---|---|---:|
| (1,3,2) | (3,4,2,1), empty, empty | − |
| (1,2,3) | (3,4,2,1) | + |

The face enumeration follows from the boundary permutation σ∘α, where σ rotates half-edges at each vertex and α exchanges the two ends of each ribbon (the script explicitly traverses all faces including the four external flags). For this fixed assignment the ordered colour trace is identical, even before setting U(1); the planar term carries N² from the two empty faces and the handle term carries no N. The two antisymmetric cubic trace coefficients differ by one reversal at R. All four attachment signs are unchanged. The common fixed-orientation kinematic numerator of the underlying Lie-algebra cubic graph is unchanged when selecting different summands of its colour product; changing only its trace expansion does not reorder its fixed structure constant in the numerator. This is a local statement about the ordered graph or its maximal cut, not an identity of the colour-summed amplitudes. It is a direct reason the handle contribution in that cut has a relative minus to the planar contribution.

In contrast, the *standard real-adapted chiral worldsheet* Y_S for this same ordered graph is the same in both ribbon degenerations. The two insertions on e1 have the same harmonic rail vector n1, the two on e2 have n2, so Δ12=0 and the cross determinants multiply to det(n1,n2)². Therefore Y_S has tropical numerator −s det(n1,n2)² in both. In the primitive loop basis det(n1,n2)=±1. Integral changes of the two loop cycles cannot change the square; two insertions on the same side of an edge give the same tangent sign, and their product also squares it. This checks why the standard chiral numerator does not automatically supply the core trace minus. The topology-dependent sign of the **physical ordered real measure** must be fixed by this unsummed cut, not by the positive scalar determinant. If the adopted chiral lift has a single overall real normalization on each connected topology (the assumption of Tourkine (4.1) with its unspecified prefactor), the relative prefactor multiplying the positive adapted density in the handle must be −1 times the planar one. This is a physical ordered-ribbon sewing calibration of the sign, conditional on that standard lift, not a sign chosen from (6) or from the Garousi conjecture.

With this additional independently motivated calibration and the stated generic handle quotient, the conditional total finite-part candidate is

    A_D6F4,ordered-sewing candidate = −(6)
          = +(16π⁵/3) M_pl^−10 τ₂^−1/2 K stu.                  (7)

The enumeration is a normalization/sign test at an ordinary tropical residue, not a full derivation of the real-supermoduli orientation throughout both components. A direct explicit open SFT sewing normalization, including all moduli chart orientation phases and stabilizers, would independently establish the continuation of this local ratio; the physical threshold finite subtraction remains separate. In particular if the assumed lift omits an extra real-component contribution, the local cut alone cannot exclude it. The script reports both the raw positive-density result (6) and the relative-signed candidate (7), preserving the initial basis correction and distinguishing it from this new ordered-cut argument.

## 5. Why (7) is not a finished physical coefficient

The compact insertion integration (1–3), the real planar cone argument and the explicit handle change of variables (5) are finite-modulus statements. The fixed-order p¹⁰ compact integrals have an unbounded radial open collar. In particular the zero planar homogeneous finite part and nonzero handle finite part use the specified real-domain cutoffs of PERIOD-CONE/HANDLE. Their equal constant under two different scale-like handle cutoffs is a useful check, not a proof of physical subtraction uniqueness. An additive finite shift of an upper cutoff can move a finite polynomial. D376 THRESHOLDS identifies genuine lower-channel analytic cutoff remainders even though the ordinary soft two-loop discontinuities under the protected lower-vertex inputs start at p¹². Those remainders must be matched with the compact diagonal and degeneration faces of the same analytic expansion. Pure abelian DBIVA massless loop sectors have no p¹⁰ nonanalytic term, but absence of a discontinuity alone does not show that a nonuniform endpoint expansion leaves no p¹⁰ analytic polynomial.

Thus the outstanding work is a regulator-consistent expansion of the complete oriented Euler −1 amplitude in the open and closed degenerating regions, with the correct physical lower-source matching, all puncture orderings and vacuum/tadpole terms, and a demonstration that the open-sewing-normalized chiral lift and generic automorphism weighting used here applies without extra relative measure factors. We have not computed that common physical finite threshold prescription or checked the normalization with a separate direct gauge-invariant genus-two open supermoduli calculation. Formula (7) is the non-fitted ordered-sewing candidate under these explicit conditions, not yet a theorem of string physics or a refutation of alternative modular completions; the continuation of the local ribbon normalization to the complete real chiral lift and the finite threshold prescription both remain open. The instanton sector is independent.

Reproduce with check_planar.py: exact disjoint matching contraction, explicit adapted handle basis/Jacobian/sign, unitarity normalization factors and positive-cone theta samples. Numerical theta samples are checks, not the proof of cone image; see positivity and real Torelli arguments above. No specialist validation.
