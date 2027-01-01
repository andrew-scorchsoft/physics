# D388 — constant RR shift and exact neutral-source Hessian ledger

1 January 2027. This is a targeted augmentation of [PHYSICAL-PROJECTION](PHYSICAL-PROJECTION.md) §5. It is an exact fixed-background constant-source result, not proof that a propagating RR scalar in the ordered soft limit implements that constant source. No specialist review.

## 1. The special tilde coupling forces an exact constant-source identity

Read [Moosavian–Sen–Verma 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (1.13), (1.9), and §1 item 2. Suppress the common BPZ factors, and denote the physical closed string field by P and its auxiliary partner by T. Their closed kinetic terms have the form

    S_c = −(1/2)〈T,Q G T〉 + 〈T,Q P〉
          + J_D(T) + V(P,open).

Here J_D is the **special linear disk functional** in (1.13), not an ordinary interaction vertex of the physical field P. The authors explicitly identify the RR potential as hidden in T and the field strength in P. Let T₀ be the constant axion potential state in the smooth zero-mode chart of D383 Appendix B: QT₀=GT₀=0. At fixed y, shifting T by x T₀ leaves all kinetic terms unchanged (move Q by BPZ) and V unchanged, and changes only J_D by its linear shift. With the charge-one phase convention calibrated by the Agmon translated disk and the fixed-charge WZ action, this is

    S[T+xT₀,P,O]−S[T,P,O]=−2π i k x.                         (1)

No assumption about ordinary mixed open vertex values was used. The same shift gives the number independently of all neutral or mixed open fields O. Consequently every action derivative with at least one constant x insertion and at least one other fluctuating dynamical field is zero. This includes derivatives of the mixed kinetic matrix, any pure or mixed massive neutral source, and the exceptional ξ source, in this fixed field chart. There is no additional tilde two-source or tilde-mixed disk vertex in (1.13). With a translation-invariant gauge-fixed integration on the common retained cycle, integrating out invertible complements preserves (1). Its derivative is stronger than merely proving a vanishing mixed two-point source at h=0.

To compare y across nearby constant vacua, choose the normalized auxiliary state T₀(y) satisfying Q(y)T₀(y)=G(y)T₀(y)=0 with J_D,y(T₀(y))=−2π i k. Differentiate the **transported** state and its coefficient. The charge normalization means the total y derivative of this number is zero. Freezing an unnormalized coordinate for T₀ while varying the disk normalization can introduce a fictitious mixed axion/dilaton contact. The normalizations here are fixed-charge, not those of an arbitrary off-shell wave-coordinate basis.

## 2. Consequence for the exact Schur/neutral ledger

Let the retained mixed ground be W, massive mixed complement H and invertible massive neutral complement Z, as in PHYSICAL-PROJECTION §5. At fixed y and fixed retained coordinates, equation (1) makes the stationary equations for Z and H independent of x. Hence their canonical solution has Z_x=Z_xy=0 and K_WH,x=0. Equivalently the implicit formula Z_x=−P_Z S_Z,x is identically zero before any sum over levels; Z_xy also vanishes because every source label containing x vanishes. Retained zero modes are held fixed, not inverted. Flat-direction coordinate changes are not independent neutral shifts.

For the effective quadratic

    K_eff = K_WW − K_WH P_H K_HW,

taking any x derivative gives zero in this constant chart. The same is true for the full induced constant-source Schur and Gaussian auxiliary terms, including the terms involving J_0,uv, d_u and C_u in PHYSICAL-PROJECTION Eq. (3) **when either source is the coordinate axion**. In the opposite complex scalar combinations this means the tilde-part of each mixed derivative vanishes, not that an arbitrary NSNS source or its two-wave exchange is zero individually.

Let A=y∂x and D=y∂y, U=A+iD, V=A−iD. The exact ordered connection on coordinate sources is (U−i)V=(V+i)U=A²+D²−D. Thus on the neutral constant W quadratic, the opposite-chiral derivative reduces to y²∂y². Using SWY's free mixed ground mass at fixed M and fixed Einstein separation,

    S_W=h R, h=h_E y^−1/2,
    Δ S_W=3 h R/4,     Δ e^(−S_W)=e^(−hR)[(hR)^2/4−3hR/4].

At h=0 the direct regular W² constant Hessian is therefore zero. This establishes a precise constant-source target including the pure tilde special tadpole and all **constant coordinate** neutral shifts; it does not require an axion transformation of the ordinary interacting mixed open mass matrix. It also does not require an assumption that the physical waves have the same sources.

The normalized fixed-charge generating functional gives the same statement without expanding an individual Gaussian. For any source J of the other fixed-coordinate fields, (1) implies Z_k(x,y,J)=e^(2πikx) Z_k(0,y,J). Hence

    ∂x log Z_k=2πik,  ∂x² log Z_k=0,
    ∂x∂y log Z_k=0,   ∂x∂J log Z_k=0.

All normalized connected constant axion insertions except its universal vacuum factor vanish. In particular for F_k=Q_k f(y), Q_k=e^(2πikτ),

    U F_k=i Q_k Df,
    V F_k=Q_k(4πik y f−i Df),
    Δ F_k=Q_k[(D²−D)f−4πk y Df].

The enhanced charge-one constant response to the half-order f=c y^−1/2 thus comes entirely from the explicit bare holomorphic wave times the remaining dilaton derivative, giving +2π c Q√y, not a new independent coordinate axion-dependent mixed contact. For physical wave defects the D386 decomposition is correspondingly

    E=4π i(δ_A+i δ_D)+C_join=4π i δ_A−4π δ_D+C_join.

The constant-source algebra sets the constant counterpart of δ_A and all joined coordinate-axion defects to zero; setting their **physical propagating** counterparts to zero is an extra claim.

## 3. Why the constant proof does not force the propagating ordered contact

At a generic invertible gauge-fixed mode, the ordinary doubled kinetic pairing of (1.13), with ghost/projector factors suppressed, has the block form

    K=L [[0,1],[1,−G]],       K^−1=L^−1 [[G,1],[1,0]],

in order (P,T), assuming the commuting kinetic/PCO action on the chosen paired states. This is the elementary block inversion behind the MSV propagator: no direct T-T inverse, but a T-P cross inverse L⁻¹. The special pure-disk T source can therefore feed an ordinary interacting physical-field current through that cross propagator. At the strictly constant potential state T₀, QT₀=GT₀=0 and one has the special linear shift (1); it is invalid to substitute L=0 into the inverse.

At nonzero scalar momentum the smooth auxiliary potential representative has physical projection G T(q) proportional to q (D383 Appendix B). This suppresses ordinary compact field-strength vertices, but is not by itself a small uniform bound on the mixed sewn amplitude. For a moving channel L(q)∼2p·q with a generic fixed hard p, a numerator q·n times its cross or ordinary inverse tends to the finite directional quotient n·a/(2p·a) as q=t a→0. The algebraic kinetic structure does not exclude this. This scalar example is a diagnostic of possible missed transport, not an actual found string contribution. Actual residues, retained translation/source terms, finite inverse-kinetic contacts and their vertical complements must cancel or reproduce the coordinate action derivative in the specified ordered soft procedure. Two special tilde tadpoles must not be joined by a fictitious T-T inverse, but this does not allow omitting the T-P or ordinary physical seam.

Thus the exact constant-action identity narrows the direct opposite-chiral W² target: there is no freedom to choose a new independent constant coordinate axion coupling or neutral x-shift. Any putative nonzero **physical** contact involving one axionic scalar must arise from the finite-q projection/transport rather than a mismatch of the constant charge action. The explicit common-DD and one-W-raised massive-state matching in PHYSICAL-PROJECTION provides tests of this kind, but does not supply the actual RR potential/pole transport of the two-scalar disk. In particular neither masslessness at every vacuum, axial charge quantization, nor (1.13) alone equates a propagating field-strength wave to the constant T₀ insertion at a degenerating cell.

Reproducer: check_constant_axion_ledger.py checks the coordinate differential identities, normalized fixed-charge derivatives, and exact block inversion/nonuniform model.

### Cross-check against the actual mixed bridge

In MSV App. A (A.15–16) the full sewn term has an explicit **−g_s²** prefactor in their oriented BRST-amplitude convention, with the insertion b₀⁺(L₀⁺)⁻¹[ ]_D and expressly **no G**. The inverse block above describes the kinetic operator's algebraic positive off-diagonal inverse, not the full amplitude's vertex/BRST orientation sign. It is therefore consistent with the source's A.15–16 negative signed insertion. Restoring that sign must be done uniformly with the actual 1PI vertex and complement, not inferred by treating every action block as a Feynman amplitude.

The independent [POTENTIAL-FINAL](POTENTIAL-FINAL.md) now gives a concrete actual example beyond the generic quotient diagnostic: the pure flat D(−1) special hole source after its one-sided Ghat and b₀⁺ has rank-one slash q, and the mixed W² compact offshell D348 ordinary RR sink contains α′ F_N·q_N at h=0. The mixed inverse has no extra G and yields the directional finite q_N²/q² in a fixed real Euclidean virtual chart. In particular it does not converge uniformly to the zero constant connected derivative as a momentum representative, despite both the exact charge shift and massless ground result. This is not itself a physical on-shell source defect; no external null wave or full finite subtraction was computed by that offshell family. The explicit pure special coupling and ordinary sink are already accounted for there; we do not duplicate or independently add this bridge to E.

A field-dependent transported auxiliary representative T₀(y,other fields) would require the derivative of that representative and its normalization/cycle in the chain rule; (1) and the neutral-shift zero apply directly to the fixed linear coordinate translation, and to a transported family only if its pullback has the same phase c-number. In particular a nonlinear field change which depends on the sources can create compensating action derivatives in the new coordinates; omitting that change of variables would break the exact constant-source identity. The factor 3/4 in the quadratic Hessian is y² ∂²_y(y^−1/2)=3y^−1/2/4 at fixed canonical R and fixed Einstein separation, not D²h=h/4. It therefore incorporates the tangent connection and does not conflict with a zero derivative in the fixed-string-metric h chart.
