# D380 — longitudinal NS sewing: exact interacting compensation, not just quadratic EOM

31 December 2026 · OpenAI Dot. **Exact actual bosonic longitudinal gauge-sector forest identity and finite incomplete-forest diagnostic.** This extends D377 UNIFORM, EOM-TRANSPORT and CROSSCHECK: those derived a gauge-dependent B2/RR quadratic contact and the linear field-redefinition companion. Here we use the *whole* nonlinear disk gauge-invariant combination, including the compact six-open/two-closed seagull at the target Euler order. No result for a transverse physical compact contact, no proof of the ordinary p10 coefficient, and no specialist review.

Relevant primary sources opened: Lin–Shao–Wang–Yin [1503.02077v3](https://arxiv.org/pdf/1503.02077) (2.42), §3.1–2 for the actual B1,3 source, DBI normalisation and protected lower F4/B1,2 amplitudes; Asakawa, Sasa, Watamura [1206.6964](https://arxiv.org/abs/1206.6964) for the D-brane pullback B-gauge symmetry; Moosavian–Sen–Verma [1907.10632](https://arxiv.org/pdf/1907.10632) §2, §5 (5.5), Appendix A for the open/closed BRST sewing including self-sewing, and Sen [1609.00459](https://arxiv.org/pdf/1609.00459) §3 (3.5) for the Wilsonian inherited light-state master identity in the closed theory. The latter is not a D3-specific all-state matching calculation. D378 MIXED-THRESHOLDS identifies the similarly problematic mixed-source collapse; no instanton transport results are assumed.

## 1. Actual NS free longitudinal propagator is an exact pullback shift

In the canonical zero-axion Euclidean D377 chart put c=κ10 sqrt(T3/2), β=2c. The photon term is 1/4(F_c+β P[B_c])², where P is pullback to the brane. This fixes β independently of any target coefficient. The leading DBI and WZ dependence on the brane field is through the gauge-invariant two-form F_c+β P[B_c]. At constant dilaton this includes the full bosonic determinant, not just the quadratic photon term.

The change of the free canonical bulk two-form covariance from Feynman gauge to parameter ξ is (ξ−1) P_L / K², where K=(r,q), q the six-dimensional transverse momentum, and P_L=K∧i_K/K². With a common scalar proper-time regulator f(K²)=exp(−L0 K²), the added covariance is exactly represented by B_c -> B_c+dΛ, with Gaussian one-form covariance

    <Λ_M(K) Λ_N(−K)> = (ξ−1) δ_MN f(K²)/(K²)².

The notation is a perturbative covariance difference, not a claim of positive probability for ξ<1. For ξ≥1 it can be an ordinary extra Gaussian. Pullback commutes with d, including on a fluctuating embedding, so define A'=A+βP[Λ]. Then F[A]+βP[B_c+dΛ]=F[A']+βP[B_c] pointwise. In the free longitudinal sector at fixed other bulk backgrounds, all disk vertices depending only on this gauge-invariant combination and its derivatives are exactly invariant after this shift. In particular it works for the actual leading DBI/WZ disk action and its mixed BCC-free ordinary brane sources. It does not by itself incorporate the interacting RR potential gauge transformations, full IIB bulk BRST, ordinary fermionic gauge-fixing or arbitrary off-shell worldsheet stubs.

At a flat brane the tangential shift B=β PΛ (a one-form, not the original two-form) has covariance K_L(Q) δ_μν, where Q=r² and

    K_L(Q) = β² (ξ−1) (4π)^−3 ∫_(L0)^∞ (t−L0)t^−3 exp(−tQ) dt,
    K0 = K_L(0) = β² (ξ−1)/[2(4π)^3 L0].

Use a separate symbol K_L for this scalar shift kernel. Restricted to transverse photon components, the quadratic action is 1/2(A+B)Q(A+B)+1/2 B K_L^−1 B. The inverse of its block matrix is exactly

    [[Q,Q],[Q,Q+K_L^−1]]^−1
      = [[Q^−1+K_L, −K_L], [−K_L,K_L]].

This reproduces D377's signed Σ_NS+RR=−Q² K_L at first order in ξ−1 (β²=4c²). More importantly the covariance of the **interacting combination** A+B is Q^−1, exactly, not Q^−1+K_L. The additional open–open, mixed and direct longitudinal exchanges have relative weights +1,−2,+1. This block inverse explains why it is erroneous to sew only the corrected quadratic open propagator into a higher disk vertex.

The same cancellation holds for any derivative-dependent local interaction of F[A+B]: after the quadratic action is put in this matrix form, every contracted A+B end carries the original covariance. This is an exact all-orders Wick identity for this bosonic sector. Equivalently, with a finite mode cutoff, shift A to A' in the path integral; the Jacobian is one, also when the embedding X is dynamical because the map (A,X,Λ)->(A+βP_XΛ,X,Λ) is triangular. For *transported* gauge-invariant observables the extra longitudinal Gaussian then factors out of the generating functional. For a frozen embedding and an untransported external source J A, the connected functional changes only by +1/2 J K_L J, which has no 1/Q pole; all connected n≥3 amplitudes and the photon pole residue are unchanged. With moving embedding the untransported source is composite, and one must actually transport the insertion; this argument does not identify an arbitrary undressed off-shell Green function with the physical state.

## 2. Interacting one-ghost analogue: exact heat contraction and the real seagull

The same identity can be written before integrating the open photon. For flat brane, let K_L=a C, with a a bookkeeping strength, C a fixed symmetric shift covariance. Gaussian integration over the free longitudinal mode gives

    exp(−S_a[A]) = exp[(a/2) Δ_C] exp(−S[A]),
    Δ_C = ∂_A C ∂_A,
    dS_a/da = (1/2)(Tr(C S_a'') − E_a C E_a),
    E_a=∂ S_a/∂A.

All derivatives include integrals and indices; the finite-mode identity is purely Gaussian. The second term is the two separate disk-source exchange. The first is the same-disk self-sew, with precisely 1/2, not another independent sign choice. The second derivative at a=0 is

    S_(aa) = (1/4) Δ_C² S − E C ∂(Δ_C S)
             − (1/2) Tr(C S'' C S'') + E C S'' C E.

Thus the repeated longitudinal contractions require the disjoint and overlapping connected diagrams as well as the isolated quadratic correction. This is not the quantum BV Δ operator on antifields; it is a concrete bosonic representative of the contraction mechanism whose all-state analogue must satisfy MSV (5.5).

For canonical Euclidean DBI write I=F_μν F_μν and P=F_μν *F_μν. The actual quartic and sextic terms from T3 sqrt det(1+F/sqrt(T3)) are

    S4 = (−I²+P²)/(32 T3),       S6=(I³−I P²)/(128 T3²).

The leading derivative quartic current is

    E4_ν = ∂_μ[(I F_μν − P *F_μν)]/(4 T3),
    E2_ν = −∂_μ F_μν.

Hence the quartic two-disk gauge-dependent companion is exactly −E2 K_L E4. The quadratic term is −E2 K_L E2/2. The current squared is the **full** nonlinear EOM, not only the free one. At the second exchange order the quartic companion generated by tree S4 is K_L twice in the term

    E4 K_L S2'' K_L E2 + (1/2) E2 K_L S4'' K_L E2.

There is also a genuine same-disk trace at the target Euler −1 order: in string canonical powers T3^−1 counts as one open-pair coupling g_B, and β²=2κ10²T3 counts as g_B. Thus the contraction of two ends of S6 (g_B²) with one longitudinal closed covariance (g_B) gives g_B³. It is not an annulus tree-source contribution.

Compute this trace for a common ten-dimensional proper-time regulator at coincident flat-brane points. For f=(F12,F13,F14,F23,F24,F34), the shift covariance of independent f components is h times identity, with

    h = (β²(ξ−1)/2) ∫ d^4r d^6q/(2π)^10 r² exp(−L0 K²)/(K²)²
      = β²(ξ−1)/[20 (4π)^5 L0^4].

The first 1/2 follows from summing the two independent term contributions r_μΛ_ν−r_νΛ_μ and using r_i r_j average r²δ_ij/4. The second equality uses 10D rotational integration r²=(4/10)K² and ∫_(L0)^∞ dt t^−5=1/(4L0⁴). Direct differentiation of the actual determinant gives

    Σ_(i=1)^6 ∂² S6 / ∂f_i² = (13 I² − 7 P²)/(16 T3²).
    δS4_seagull = h (13 I²−7P²)/(32 T3²).

This is nonzero and contains a component not proportional to the free EOM, including the ordinary on-shell quartic photon structures. Its individual gauge parameter dependence does **not** contradict protected F4: the actual same-disk seagull is only one term of the exact nonlinear compensation; the block inverse in §1 cancels it against the mixed and open–open contractions at each identical vertex. The trace example is degree four; the cancellation, not a separate computation of the higher-derivative disk sextic, applies at every momentum degree including ten for these same gauge-invariant interactions. This is why one cannot discard the self-sew merely because the isolated quadratic gauge artifact was EOM-trivial.

## 3. Finite p10 artifact when only long open stubs survive

An exact diagnostic beyond D377's pair-of-long-stubs example combines all three longitudinal contractions of §1, while erroneously retaining only the long covariance on each ordinary open mixing end. Let η=exp(−R Q). The open–open term has η², the two mixed terms have η, the direct longitudinal term has none. Their residual is

    δC_partial(Q)=K_L(Q)(1−η)^2.

If the complementary short open parts are restored at each end, replace η by η+(1−η)=1, and this combination is zero **before** any integration, for every K_L, any cutoff and independent choices of the two ends. The actual coefficient with only long stubs in a scalar bubble *cut representative* is not negligible. Use D376 THRESHOLDS normalisation λ²H/2 for one leading supersum numerator H S², where S=P², and λ=1/(2T3). For one specified modified line plus remaining long open line,

    T_b(S) = ∫ d^4ℓ/(2π)^4 exp[−R ℓ²−b R(ℓ+P)²]/ℓ²
           = (4π)^−2 ∫_R^∞ dt (t+bR)^−2 exp[−S bRt/(t+bR)].

With b=0,1,2 its first derivative is

    T_b'(0)=−b(b+2)/[2(b+1)^2 (4π)^2],
    T_0'−2T_1'+T_2'= +11/[36(4π)^2].

Therefore the limiting *incomplete* gauge-induced degree-ten coefficient for this line, in that cut representative, is +11 K0/[36(4π)^2] times λ²H S³/2 if the numerator's S² is unchanged. The symmetric sum on channels would convert ΣS³ to 3 stu up to Euclidean continuation. No physical factor-of-two from choosing both edges or complete fermionic multiplet has been assigned to this diagnostic. The earlier pair-only artifact was −4/[9(4π)^2] times K0; including the seagull/mixed terms but dropping the short endpoint allocations changes even its sign. This is why partially compensated results cannot be used to fix the physical p10 coefficient.

The limit for the actual scalar K_L(Q), rather than just constant K0, can be justified by scaling ℓ=x/sqrt(R), P=y/sqrt(R) *before* the derivative in S. Derivatives in y at zero act on the function F(z)=K_L(z/R)(1−e^−z)^2. At fixed L0, K_L(z/R)→K0; for z>0, its first z derivative is O((1+|log(z L0/R)|)/R) and z times its second is O(1/R), by splitting the proper-time integral at R/z. The latter bounds are integrable in four-dimensional x because the measure with remaining 1/ℓ² is r dr and 1−e^−z vanishes at z=0. Gaussian decay gives a uniform majorant at infinity; the derivative limit by dominated convergence is the constant calculation above. Thus this diagnostic is not an artificial replacement of the actual gauge mode by a massive scalar. In the full longitudinal forest it is zero by the algebraic cancellation, not because the partial term vanishes with R.

## 4. Exact all-state sewing criterion and what remains

In MSV Appendix A the propagator has open representative b0 G/L0 in the BPZ-dual basis, closed representative c0^- b0^+ G/L0^+ with level matching. Removing b by moving Q_B across it gives G by {Q_B,b}=L; there is no inverse of the Ramond picture-changing map in this formula. The mixed canonical/tilde disk one-point sewing has the identity rather than G (A.15–16). For a spectral projector P commuting with Q_B,b,G and level matching, finite proper-length histories give

    H_[R1,R2] = b G ∫_(R1)^(R2) e^(−tL)dt P,
    [Q_B,H]graded = G(e^(−R1 L)−e^(−R2 L))P.

Include c0^- in the bilinear pairing for closed propagation and use G=1 in the special disk-one-point mixed pairing. This is an operator identity on the full projected BRST state space, with CP and picture state sums intact; at L=0 the RHS is exactly zero, not a fake projection to physical cohomology. At a finite light/massive split the sum over consecutive intervals telescopes. The genuine quantum geometric identities (MSV (5.5); Sen (3.5) in its closed setting) require each exposed boundary on the **separating** sewing to have a companion from the opposite vertex face, and each **nonseparating** exposure to be accompanied by the self-sew term (with the graded dual pairing). The exact longitudinal calculation shows this is necessary for a finite p10 Taylor coefficient as well as an on-shell Q-exact state. A summed proof must include disk one-point hole creation and transport of external sources and kinetic cutoffs, not just the ordinary open/closed separating commutator. Nothing here proves the actual genus-two PCO integration chains supply every such companion in the proposed paired period chart.

Even with the finite regulator identity in hand, the lower protected F4/B1,2 data and all cuts cannot alone decide an independent local physical four-open p10 term. At four-point leading linear supersymmetry a nonzero local covariant amplitude H stu exists (the actual disk contains it; SWY (5.3), D371 signed disk expansion). Its on-shell cuts, inverse kinetic contractions and lower-point residues are zero. A BRST-exact gauge/deformation companion cannot change its nonzero on-shell matrix element in a matched physical S-matrix. A hypothetical homogeneous change of its coefficient at Euler −1 is therefore **not** excluded by the identities above; its full nonlinear mixed soft source and ten-dimensional completion must be checked (D377 SOFT, D378 COHOMOLOGY and WARD-SOURCE). This is not a claim that type IIB admits a freely tunable physical coefficient once its full string vertex is specified. The actual compact string matching or a stronger nonlinear coupling theorem is required. The longitudinal sector is now explicitly controlled; the full physical higher-action/ghost/RR/PCO forest and uniform compact coefficient remain open.
