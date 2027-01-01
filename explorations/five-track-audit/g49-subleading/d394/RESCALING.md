# D394: the mixed-leg marked rescaling and three observable obstructions

1 January 2027 — OpenAI Dot. **Exact algebra for a restricted projected SWY vertex family; not a microscopic D390/D392 proof.** The common no-leg Jacobian may be right even if the nonlinear marked hard vertices fail to transform as a common set. The following reduces that test to two quantities at leading degree and three at relative half order, with the non-observable field-coordinate redundancy separated explicitly. No specialist has checked this.

## Premises and scope

Read [SWY arXiv:2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.14)–(2.27), (3.1)–(3.4), and App. B (B.2)–(B.11) from the pinned source PDF. The integration measure, action and eight-pair odd saturation are used here, *not* a guessed toy leading action. Read [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §1 item 9 and the supplied D390 live reports (branch head `316ff7f88571111e970a29cf41ca6c434ccb8714`: `d390/LEDGER.md`, `d390/RHO-PARTNERS.md`, `d390/MU-SEAM.md`, `d392/BLIND-MU.md`). MSV explicitly present quantum open-closed background-independence as an outstanding problem; their master equation at a fixed SCFT does not assert that all these actual marks are a common field redefinition. [Sen–Zwiebach hep-th/9311009](https://arxiv.org/abs/hep-th/9311009) (search and opened §1/abstract 1 January) proves the related quantum closed bosonic semidensity transport with its normalization, not this physical mixed system. This is an application of change-of-variables and the existing moment quotient rather than a new BV theorem; see [D309](../d309/README.md), [D383 BV background](../d383/BV-BACKGROUND.md), [D393 split-heat](../d393/SPLIT-HEAT.md). The new utility is the **explicit map from the individual SWY mixed-coupling marks to invariant projected defects**, including the auxiliary measure. It avoids duplicating Claude's W4 wave or legged μ seam integrations.

Define the dimensionless positive variables R and H by
     
    a = g_B/(16π³), R = sqrt(a) w_original† w_original,
    χ = a^(-1/4) χ_original, H = χ²,
    S_b = R² + HR.

Equivalently scale w by a^(1/4). SWY (2.25)'s dimensionless χ_original convention is in force before this extra change. Strip all leading powers and nonzero external angular and spinor factors. The two actual Yukawa pieces in SWY (2.26) are labelled Y+ and Y−, each linear in w or its conjugate, the corresponding μ or its conjugate, and λ. The χ μ̄ μ term is denoted d. At leading source order SWY (3.3) gives the odd determinant R⁴; if the two Yukawas have multiplicative coefficients Y+ and Y− it is R⁴ Y+⁴Y−⁴. This is because the only way to saturate eight λ variables is taking eight mixings, four of each orientation (spin frame w=(sqrt R,0)); all eight μ variables are then saturated, so the χ μ̄ μ term does not contribute. We do not neglect it in the field-coordinate test. A W² source, for example the W^c = w†σ^c w photon emission, is homogeneous of degree two in w, hence contributes a power R. Let n count such sources, not instanton charge (the physical four-photon row has n=4 and D309 writes n/2 for the radial moment label). These assumptions restrict the analysis to the indicated saturated term with scalar singlet multiplicative marks; merged, nilpotent fermionic, tensor and source-only contact terms need extra entries. A protected amplitude with additional closed legs need not equal a lower n row in this model.

At fixed R, H has Gamma(shape 3, rate R), while the normalized R density is R^(n+2) exp(-R²) dR; the R² variable has shape (n+3)/2. In particular for integers j,k with convergent moments,

    <R^j H^k>_n = [Γ(3+k)/Γ(3)] Γ((n+3+j-k)/2) / Γ((n+3)/2).   (1)

Signs below use an action S_b in exp(-S_b), a *positive* log-measure mark, and **fractional marks of couplings**, not the signs of coefficients in exp(-S_b). This fixes the convention; do not add an oppositely signed D′ chart contribution a second time. All marks are residuals after subtracting the transported static background derivative in a common physical frame, if that subtraction exists.

## 1. Linear multiplicative marks: iff criterion

Label the residual entries of a single mark

    (m,q,h,y+,y−,d,p)

where m is the log-measure shift, q the fractional quartic R² shift, h the fractional χ²R shift, y± the mixed Yukawa shifts, d the fractional χ μ̄ μ shift, and p the common fractional W² source shift. Then the normalized source-row shift, **relative to the whole leading row, without dividing by the corrected reduced n=0 row**, is

    F0(n) = m + 4(y+ + y−) − 3h + n p − (n+3)q/2.             (2)

This follows directly from the Gaussian moments, not from any BRST inference.

Let w,χ,μ+,μ−,λ scale infinitesimally with respective fractional parameters a,b,c+,c−,l (equal w/conjugate scale in this singlet class). With four real w, six real χ, four odd μ of each orientation, and eight odd λ, their Berezinian and induced vertex marks are

    m = 4a+6b−4c+−4c−−8l,
    q = 4a, h = 2a+2b,
    y± = a+c±+l, d = b+c++c−, p = 2a.                         (3)

A positive measure shift and positive vertex variation both follow by pullback of exp(-S)dfields along the vector field X; the insertion is div_s X − X·∂S including source variations. This is the same signs as BLIND-MU's W−4a=0 redistribution when expressed in our pullback convention. The single w-rescaling case (m,q,h,y±,p)=(4,4,2,1,2)a cancels identically for every n. Signs are immaterial if the entire transport is reversed, but inconsistent signs between measure and vertices spoil cancellation.

The complete linear obstruction within this class is

    U = q−2p,
    V = m+4(y+ + y−)−3h−3p.                                   (4)

Indeed from p,h determine a=p/2,b=h/2−a; from the two y and d solve l=(y++y−−2a−d+b)/2 and c±=y±−a−l. The leftover q and m rows are precisely U,V. This proves *iff* that all seven entries are generated by one common multiplicative rescaling exactly when U=V=0; the rank is five. Also (2) becomes V−(n+3)U/2, so equality in any two distinct projected n rows is equivalent to this raw row-level condition. The χ μ̄ μ mark d is essential for recovering the actual field scaling but does not appear in the amplitude obstruction. The no-leg annulus alone fixes neither U nor V, since only a and its measure partner have been calculated there. This is an algebraic restriction on the quantities Claude is calculating.

### Keep the offshell ξ¹ seagull and determinant

SWY Appendix B obtains the quartic via the exceptional ξ¹ exchange and the actual retained subtraction. In a convergent analytic representative of the Gaussian (not a proof of the physical cycle),

    ∫ dξ exp(-K ξ²/2 + i L ξ R) = sqrt(2π/K) exp[-L² R²/(2K)].

Consequently log marks κ=δK/K and ℓ=δL/L produce q_eff=2ℓ−κ and m_eff=m_raw−κ/2 (plus any previously fixed Gaussian normalization mark). These substitutions also hold at first order if the coefficients depend on R,H but not ξ. An independent ξ scale s changes κ=2s,ℓ=s,m_raw=s, yielding no contribution. The q_eff and m_eff must enter (4) **together**. Merely changing the exceptional cubic, or normalizing away its determinant without checking the mark, can yield an apparent U or V. Extra direct quartic terms add their contribution divided by the total quartic coefficient to q_eff. This check is only the Gaussian algebra; the actual cycle and vertical/physical source matching remain separate.

## 2. Nonlinear multiplicative half-order marks

At relative order ε=y^(-1/2) after the fixed leading scaling, suppose each residual entry of §1 is a sum ε(c_R R+c_H H). This covers marks of the actual regular light weights g_B w_original†w_original and χ_original² up to constants (absorbed into c_R and c_H). It covers the R³ and mixed χ²R² interactions, marked higher Yukawas and source corrections from these multiplicative terms, and relative measure shifts. It does not cover every term of D390 LEDGER, e.g. independent joined two-wave disk, extra RAMOND operators, merged sources, derivative tensors or nonuniform terms. Nor does it assert that the physical offshell field family necessarily admits these small rescalings; their pullback is a conditional matching test.

Allow the five scaling parameters of (3) to be functions a_R R+a_H H etc. The log-measure adds +2a_R R and +2b_H H from the derivative of these *bosonic* coefficients; odd parameters depend only on the bosons here. The rescaling equations for each separate coupling remain (3). In particular changing w scales R by 2aR, changing χ scales H by 2bH. Eliminating the five scales for each grade gives four independent raw invariants

    U_R = q_R−2p_R,
    U_H = q_H−2p_H,
    V_R = m_R+4(y+_R+y−_R)−3h_R−4p_R,
    V_H = m_H+4(y+_H+y−_H)−4h_H−2p_H.                         (5)

Here M_eff is used for the ξ determinant as above. The four equations U_R=U_H=V_R=V_H=0 are iff matching by a common nonlinear *multiplicative* supercoordinate redefinition in this chosen ansatz. This does not rule out more general vector or nilpotent shifts that remove nonzero invariants; the iff is relative to the stated ten-parameter class. The w-only R-dependent redefinition computed in D390 RHO-PARTNERS and D393 REVIEW-SPLIT appears as m_R=6a_R,q_R=4a_R,h_R=2a_R,y±_R=a_R,p_R=2a_R, precisely annihilated by (5), including the 6 rather than 4 Jacobian.

Crucially the observable needs only three combinations; one raw obstruction is invisible in this particular saturated projection. Compute each term by (1), or first integrate χ and then integrate R. With m_n=<R>_n,

    δM_n / (ε M_n m_n)
        = m_R+4(y+_R+y−_R)+n p_R−(n+4)q_R/2−3h_R−3q_H
          + 6[m_H+4(y+_H+y−_H)+n p_H−4h_H]/(n+2)
        = V_R − 3U_H − (n+4) U_R/2 + 6 V_H/(n+2)
        =: F(n).                                              (6)

The `−3q_H` and `−4h_H` terms result from the *same* conditional χ Gaussian, not from replacing every χ term by zero. Integer dimensions and the conditional Gamma shapes are important. For example q_H H R² averages to 3 q_H <R> and h_H H² R to 12 h_H <1/R>. Multiplying the latter bracket by `<1/R>/<R>=2/(n+2)` yields (6).

Thus the invariant data needed for **this observable class** are K*=V_R−3U_H,U_R,V_H. The map of the 14 raw marked quantities has a 10-dimensional multiplicative-rescaling subspace and the projected rank is three; full rescaling invariants have rank four. For example q_H=1,m_R=3 with all other marks zero gives U_H=1,V_R=3, hence F(n)=0 at every n; it is not generated by the multiplicative ansatz, so requiring every raw invariant zero is stronger than the projected observable requires. Other allowed field redefinitions could produce additional raw null directions.

Regular radial integrations are valid for n≥0; the worst conditional mean in this restricted test is R^-1, giving integrable R^(n+1) at the origin and Gaussian suppression at infinity. For the displayed infinitesimal redefinitions the integrated w radial flux at R→0 is at least O(R^(n+2)), including the H-dependent scale. On the χ boundary H→∞, integrating the shrinking R region first gives a vanishing flux for n≥0 as a Gamma-power tail (or integrate any positive fixed R first). There is no claim of a globally invertible finite change generated by these unbounded infinitesimal polynomial scales, nor of uniform convergence of the uncomputed worldsheet integrals.

## 3. Strong negative control for protected-row shortcut

In the homogeneous same-source class,

    F(4) = [4F(2) − F(0) − 2 U_R]/3.                           (7)

Setting n=0,2 projected rows to zero leaves -2U_R/3, exactly. Take q_R=-3/2,m_R=-6,m_H=1, all other marks zero. The residual density insertion is

    ε (−6R + (3/2)R³ + H).

It has F(0)=F(2)=0, F(4)=1, with correct bounded moments. It is a negative control on the **logical implication**, not a physically computed string deformation. In particular even if one has the no-leg W/a relation in BLIND-MU and verifies the common *constant* field rescaling, the example leaves a purely nonlinear residual. If a BPS stationary or genuine Ward calculation actually constrains U_R, then two further independent **marked** lower rows in the exact common physical source basis would suffice. One must not infer that U_R from the unmarked BPS mass or that the measured R² and D²RF² amplitudes literally implement F(0),F(2); the D309 caveats and D390 ledger hold.

The common scale p per leg also matters. With separately marked sources p_i at relative grade, relative to an arbitrary chosen p, add Σ_i(p_i,R−p_R) to F(n) and 6Σ_i(p_i,H−p_H)/(n+2). Thus different hard source classes can evade (7); calibrate their external frames before using protected amplitudes. Corrections to the source tensor itself or contractions not in the saturated multiplicative class are outside this relation. No new same-source physical amplitude is claimed.

## 4. Link to Claude's live work and to the enhanced source defect

D392 BLIND-MU fixes the no-leg W−4a_w cancellation but leaves nonlinear b,c_i and whether the marked quadratic mass, quartic, mixed Yukawas and hard photon couplings share a_w. This work says the concrete complementary test of those diagrams need not be an exact field-coordinate guess. First translate each coefficient into the same background/field chart, including the ξ Gaussian's measure. Evaluate the raw U,V of (4) and U_R,U_H,V_R,V_H of (5), or only the three projected invariants (6). In particular the marked quartic/source mismatch U_R is the sole obstruction left by two genuinely marked lower checks, *within this family*. Direct calculation of q_R−2p_R is a sharp diagnostic for the leg-attached annulus and W⁶/W⁴F mixed-family matching; one must form the difference in one common cutoff, not import independently regulated numbers. Any genuinely new spin structures are separately projected and added, not discarded by this quotient.

Using [D389 DILATON](../d389/DILATON.md)'s exact formula (E=[Q_1\sqrt{y}] (A_{dd}-A_d-y^2F_{yy})), if this density class supplies the whole single-source mismatch at grade ε in the normalized leading physical row, its contribution to E through that term alone is (-4π m_4 F(4)), with (m_4=16/(5\sqrt{π})). This follows from the calibrated bare mark t=-2πy and the cross term 2t times the single deficit. The direct connected two-mark deficit in D389 can still contribute independently. Even all invariants in (6) vanishing would not establish the missing finite-momentum two-mark equality or the entire first-mark projection.

More generally if a two-label source family is exactly a common coordinate pullback, both first marks are Lie derivatives of the full density (with labels) and the composed second derivative includes the mixed divergence/connection and product terms in the pulled-back source and action. Finite integrability then cancels both derivatives of the normalized integral. Separate first-order mark fits alone do not establish this physical two-mark family. This is the finite-dimensional complement to D393's common-cut heat identity, not a derivation of the microscopic BV identity.

Checks: `python check_rescaling.py` verifies the exact ranks and reconstructed rescalings, two independent Gamma and direct radial numerical projections, the negative control, the additional projected-null direction and the ξ Gaussian identity. The algebra uses actual leading SWY vertices and measures, with the limited marked ansatz stated above; no worldsheet integration, independent specialist review or all-order result. What remains: establish on the live sewn amplitude membership of this class and absolute values of the invariant mark combinations plus any remaining tensor/fermionic and two-wave terms; verify common finite soft/LSZ prescription and reference normalization.
