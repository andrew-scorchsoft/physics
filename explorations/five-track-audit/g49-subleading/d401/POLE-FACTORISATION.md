# D401: the closed dilatino pole is a cancelled pole, not an independent on-shell residue

1 January 2027 — OpenAI Dot. **Proved in the indicated massless free-field factorisation; physical map assignment conditional on the specified source coordinates and subtraction.** This does not derive the entire disk or the BV background map. It addresses one real obstruction to the Agmon thesis correction, independently of Claude's full-sum audit. No specialist review.

## Actual sources and scope

- [Agmon, *D-instantons and String Field Theory* (Harvard, 2023)](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content), pp. 81–84, equations (2.23)–(2.31), pp. 98–101, (2.59)–(2.65), pp. 150–155, (2.174)–(2.186), Appendix A.1 equations (A.18),(A.26)–(A.35),(A.40)–(A.42). We checked the original 207-page thesis, not merely the later paper (downloaded 1 January 2027). Its (A.34) bare polarisation requires the longitudinal completion to satisfy (A.31), as the independent D392 calculation already notes.
- [Agmon et al., *D-instanton Effects in Type IIB String Theory* (2205.00609v1)](https://arxiv.org/abs/2205.00609), Appendix C.3, (C.16)–(C.18): the mixed disk is the difference of effective open-string and supersymmetry actions at subleading order. It is not a claimed calculation of the full finite constant.
- [D392 BLIND-RWALL](../d392/BLIND-RWALL.md), pole paragraph, independently reports a matrix contribution to the real-dilaton spinor map proportional to the product of two Clifford slashes, with a trace shifting the complex-mark ledger by 4π. It leaves open whether to place it in the collective map or the closed dilatino. [D392 WHY-FAIL](../d392/WHY-FAIL.md) compares the two BRST representatives. [D391 PURE-SINGLE-MARK](../d391/PURE-SINGLE-MARK.md) gives the broader discrepancy. [D400 MEASURE-WARD](../d400/MEASURE-WARD.md) supplies a different source-coordinate calibration; not used here as an input.

The test that could kill the external-pole explanation is if there is **no on-shell physical residue** at the relevant closed-channel degeneration. That is what the calculation below finds. A finite local term can still arise precisely from a propagator cancelled by its numerator. Treating that as an independent pole and throwing it away is inconsistent without a matching change. We do not use the desired 1/8 to fix any matrix or sign.

## 1. The on-shell massless sphere and disk factors

Use Clifford algebra {Γμ,Γν}=2ημν, with the two chiral blocks as in thesis (A.1)–(A.4). Complexified null momenta p,k satisfy p²=k²=0, q=p+k, s=p·k. Choose null gauge-reference vectors l,m with p·l=k·m=1. Define P=pslash, K=kslash, Q=P+K, L=lslash, M=mslash. The physical external spinor λ obeys Kλ=0. The NSR dilatino in the vector-spinor description is

    u_a=(Γ_a−k_a M)λ,     k·u=0, K u_a=0, Γ·u=(D−2)λ.

The same result holds for the mirrored RNS half. The physical dilaton polarization is e=(η−p⊗l−l⊗p)/√(D−2). The changes induced by changing l (with p·l fixed) are pure longitudinal on-shell.

On the left of the NSR sphere three-point vertex choose the three NS pictures 0,−1,−1, the first with momentum p. In (A.35) the combination 2i∂X/α' and p·ψ ψ normal ordering follows from the PCO. The c correlator is z12 z13 z23 and the two superghosts give z23^−1. The X contraction against both plane waves gives k_μ η_{aρ} after transversality and momentum conservation, and the fermion Wick pairs give p_ρ η_{μa}−p_a η_{μρ}. Therefore the chiral left factor is Y/2 on physical transverse polarisations, where, with all momenta outgoing p,k,−q,

    Y_{μaρ}=η_{μa}(p−k)_ρ + η_{aρ}(p+2k)_μ + η_{ρμ}(−2p−k)_a.

This uses the sphere's three on-shell massless momenta (all mutual products zero there); an extension away from the residue is a choice, not fixed by the CFT factorisation. On the right the NS, R, R pictures −1,−1/2,−1/2 require no extra PCO. The spin-field three-point factor is Γ^ν/√2 from the ψ S OPE in the thesis Appendix A.2, with position powers cancelled by the three c ghosts and superghosts. Thus the sphere three-point has stripped tensor YΓ^ν/(2√2), up to the common phase and closed sphere factor g_c³ C_{S²}. Relative magnitudes are fixed by the same state normalisation (A.19),(A.30), not by a fit to the disk correction.

For the lower disk use the open Goldstino vertex θ c e^(-φ/2)S at 0 and closed NSR at i and −i, with −1 and −1/2. Spin matter powers at (0,i),(i,−i),(0,−i) are z01^−1/2 z12^−1/2 z02^−3/4; superghost powers z01^−1/2 z12^−1/2 z02^−1/4. Their product is the inverse of the c three-point position factor exactly. The normalized disk spin factor is therefore θ Γ^ρ/√2 times the closed-state disk constant g_c C_{D²} and the reflection phase from (A.40),(A.42); the NSR and RNS phases are related by the same boundary condition. This is a direct derivation of the spinor current, independently of the finite expression in D392. It selects the gamma trace of the physical transverse vector-spinor, hence a dilatino rather than a gamma-traceless gravitino (a longitudinal term drops from the physical projector). The leading disk normalization ((1.47), (2.28) and (2.64)) fixes the external θ convention; the common overall strength of the closed propagator and its phase multiply the zero residue found below, so they cannot fix a finite assignment by matching a nonzero pole.

For the residue use the NS vector completeness with null q, and the physical Ramond spinor completeness proportional to Q. In the sum the terms proportional to a gauge-reference vector in the transverse-vector projector vanish: the sphere is transverse to q on shell, and the lower disk numerator θ qslash Q vanishes since Q²=q²=0. Thus the numerator can use η^{ρσ} in the vector propagator when finding the on-shell residue. The overall nonzero scalar propagator/kinetic normalization and BPZ orientation do not affect the following vanishing. **Away from the pole, using η and Q/q² is a particular covariant Feynman continuation**, not a derivation of the physical SFT vertex. We exhibit its finite result to distinguish it from the physical residue.

## 2. Exact Clifford cancellation and finite contact

In that continuation the spinor numerator with common sphere/disk factors stripped is

    N(e) = e_{μν} Γ^ρ Q Γ^ν Y_{μaρ} u^a.

For the purely longitudinal polarization e_g=p⊗l+l⊗p, contraction with the vector Ward identity gives

    p^μ Y_{μaρ}u^a = q² u_ρ − q_ρ (p·u),
    QP u_a = q² u_a.

Consequently the two terms from e_g have **exact** factors q²:

    N(p⊗l)/q² = Γ^a Q L u_a − L (p·u),
    N(l⊗p)/q² = (P−K)(l·u)+(1+2l·k) Γ·u−2L (p·u).

Here the first relation uses Γ·q Q=Q² and neither relation invokes the desired 1/8. These are polynomial continuations at s=0. Therefore a pure-gauge change in the external dilaton cannot be read as a physical massless closed-channel residue; it is capable of leaving a finite *cancelled-propagator* contribution.

Using also Γ^a Q L = Q L Γ^a+2q^a L−2l^a Q and K u_a=0, one obtains, with a=l·k and T=Γ·u,

    N(e_g)/q² = (P L+1+4a) T − L(p·u) − P(l·u)
              = [(D−2)(P L+1+4a) − 2 + s L M + a P M] λ.

For e=η, the first two terms of Y cancel after contraction: (P−K)Q T=−q² T, Γ^a Q(P+2K)u_a=q² T. The third uses Γ^ρQΓ_ρ=(2−D)Q, so

    N(η)/q² = (D−2)Q(p·u)/s = −(D−2)P M λ.

This is also finite. Together these prove **zero physical dilatino pole residue for the transverse NSNS polarization**, in addition to the explicit Ward identity for the longitudinal change. No gravitino residue is omitted by this projection: a gamma-traceless physical intermediate couples to zero on the disk, and the longitudinal remainder of vector completeness was just shown to die in the on-shell numerator.

In D=10, setting e=√8 e_phys and using P L=2−L P, this illustrative finite continuation has

    N(√8 e_phys)/[8q²] =
      [L P−4a−11/4−P M−(s L M+a P M)/8] λ.

The direct D401 row-spinor OPE calculation (with s=p·k and M=slash(l_k)) gives a transverse numerator −2sa−(s/2)(LP+MP), relative to its leading trace. Transposing the column continuation displayed above reverses LP to PL=2−LP, and thus gives row terms −LP−4a up to an identity term. The relative 4:1 scalar-to-Clifford-monomial coefficient agrees with the direct OPE in this ordering, without fitting the desired sum. Both numerators vanish with s. The extra finite scalar and m-dependent terms in this continuation do not equal the full disk matrix; the external factors and closed off-shell continuation differ. They have no claimed physical value: on-shell residues determine neither these nor other finite massive/ghost or contact pieces. In particular A.27 has ghost insertions and is not simply the matter polarization η; one must not identify N(η) alone with the (A.27) vertex.

The absence of a genuine pole removes the idea that LSZ residue matching alone can mandate moving the L P term to a closed dilatino external leg. Multiplying the sphere vertex by the physical propagator and disc coupling leaves an analytic contact when the numerator vanishes at q²=0. The Ramond sector completeness was normalised above, but the finite off-shell continuation cannot be made physical by picking its overall coefficient to fit the expected 1/8.

## 3. The actual endpoint integral and assignment

The worldsheet term identified in D392 is proportional to

    I_c(s) = s ∫_{y0}^1 dy/(1−y²) R(y)^s,   R=(1−y)/(1+y).

Since d log R/dy=−2/(1−y²), its analytic value for Re s>0 is R(y0)^s/2, with an analytic continuation regular at s=0. The value is 1/2 in the zero-momentum limit. The integrand has a factor s multiplying the simple closed-channel singular integral 1/s, exactly as the factorisation argument predicts. It is not an independent pole.

Pick a separate closed collar y_*=1−δ (0<y0<y_*<1), and split:

    I_vertex = [R(y0)^s−R(y_*)^s]/2,
    I_collar = R(y_*)^s/2.

Thus I_vertex→0 and I_collar→1/2 if s→0 at fixed collar. If δ→0 first for Re s>0, I_collar→0 and I_vertex carries the entire finite contact in the strict no-collar description. A closed massless line can therefore carry the analytic contact in an explicit off-shell sewing scheme. It cannot be dropped merely because the true on-shell pole vanishes. The coefficient is sensitive to **which full closed-channel subtraction** was used, not a measurable residue. The contact sum is identical in the two partitions.

More generally any off-shell extension of the massless sphere numerator of the form N→N+q²C gives the same on-shell amplitude exactly on the factorisation surface but shifts its analytic sewn part by C. A compensating subtraction in the effective disk contact gives the same full amplitude. This is a concrete counterexample to uniqueness of the finite assignment from on-shell factorisation alone. In particular the gauge reference term L P has trace D_chiral(p·l) (16 for ten-dimensional Weyl spinors), its antisymmetric part being a traceless spin rotation. A source-dependent rescaling of the closed spinor changes the disk θλ coupling by just such an analytic trace term while leaving its asymptotic linear normalisation unchanged. It must be matched by the corresponding change of W_hat and/or measure and other source terms; the Berezin trace is not invariant under that split. A local finite field redefinition involving the gauge parameter and its derivative can implement a frame rotation/rescaling: it does not change the normalized massless pole. This example does not imply that any such field redefinition is the one used in the thesis.

The thesis's actual definition is important: (2.59)–(2.65) integrate the disk vertex through y=1, with massive open-string and κ¹ pieces, then read the fermionic map from **the full summed disc** minus its scalar two-point partner. There is no explicit subtraction of this finite closed collar contact in that definition. In that computational convention retain the cancelled-propagator piece in the sum (the candidate 12π, not 16π, if D392's full disk coefficient and all other maps hold). A choice that instead assigns the term to a nonlinear closed dilatino field or a closed propagator must display the matched source map/contact and its contribution to the full ledger. In the D392 units the shift is 4π; simply changing the theta entry to 16π while holding everything else fixed would change the full S by +4π and its proposed a1 by 4/128. That observation is not a proof of the target value; it specifies what has to be transported.

**What remains:** establish that the same physical gluing-compatible closed source map and supersymmetry convention define the complete W and W_hat in (2.26)–(2.29) for both gauges, and account for any real closed-channel finite sewing beyond the illustrative continuation. In particular, the distinction between the chosen open-only W and a closed 1PI effective action has to be carried through the nonlinear supercharge/source action. The present result excludes a shortcut, but supports retaining the piece in the stated full-disk convention. It neither proves the whole 1/8 nor establishes novelty or a full D3 half-order solution.

Run `python -B check_pole_factorisation.py` for independent dyadic Gaussian-integer Clifford fixtures (including noncollinear complex on-shell q), exact chiral trace, and analytic/numerical collar tests.
