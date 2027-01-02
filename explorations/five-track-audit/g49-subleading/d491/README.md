# D491 — actual exceptional gauge-row chart variation and its auxiliary BV source companion

2 January 2027 · native OpenAI Dot, independently hostile-checked. **The raw ξ¹-linear ghost-spectator row of D487 can be varied by an actual compact local PCO deformation, with cubic and sewn endpoints fixed. A corresponding quartic EOM canonical generator and an exact conditional scalar-ghost quantum auxiliary companion can be identified.** Neither establishes the physical gauge-period map, full common charge, nor the charge-one half-order coefficient. D484 computed a separate auxiliary-radius map; D485 gave the scalar covariance identity; D486 found nontrivial actual heavy ghost dependence which obstructs using the scalar model without additional transport. This note does not replace that heavy-mode calculation or claim novelty of general BV canonical/Schwinger–Dyson identities.

Primary conventions: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.4–14), A.24–29, B.1–4; Sen [1408.0571v4](https://arxiv.org/pdf/1408.0571v4) §§2–3, MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §2 (closed decorated forms/BRST descent), Sen–Zwiebach [hep-th/9301097v2](https://arxiv.org/pdf/hep-th/9301097v2) (geometric canonical deformations in the closed formalism). D452 fixes the actual local NS quartet and imaginary auxiliary Gaussian, D461 the physical/raw Schiffer sign, D463/D469/D481/D487 the compatible cyclic chart and ghost-proxy normalization. We use the finite local geometric deformation and ordinary odd-cotangent BV algebra, not a global quantum background-independence theorem.

## 1. Direct variation of the actual raw exceptional row

In D487 take the literal pure-DD states D=c∂cη (gh3), Ys=c∂ξe^-2φ (gh0 spectator), Yg the same gauge state (gh0), and B=c∂c∂ξe^-2φ (gh1, ξ¹). D,Ys,Yg are Q_B-closed at coincidence, while Q_B B is the nonzero multiple of C=cη in the corresponding literal/oscillator sign (D452; |coefficient|=1/2). The ordered quartic words D,Ys,Yg,B and D,Ys,B,Yg enter the action with relative minus. Their bare φ charge −6 requires both horizontal PCOs to have their +2 ghost branch. With one PCO replaced by a ξ difference the φ charge is at most −4, not −2, so the bare vertical form on these external states vanishes identically. This is **not** horizontal section invariance for B off shell.

Keep exactly D487's compact quartic chart (x0≤y≤1−x0), local radius derivatives dlog a_D=dy/y and dlog a_B=0 for word1 or −dy/(1−y) for word2. The radial chart parameter is denoted α in that note; y is moduli here, reserve x for ξ¹ below. Replace the compact PCO seed (−1,2) by (a,b) and average its four actual cyclic images (the same crossing map y→1−y, p→1−y/p). Keep endpoints and all ordinary sewn tails fixed. The exact signed raw one-b integrand for the action sum is

    G(y;a,b) dy = average_cyclic [(F1_y−F2_y)
                    +(F1_D−F2_D)/y+ F2_B/(1−y)]dy,

where the F's are D487's explicit ordered split-ghost rational determinants, not physical coefficients after the Schiffer orientation sign. At y=1/2 and (a,b)=(-1,2), the four terms in their actual cyclic order are

    −17/8, 67/432, 107/72, 191/16.

Their mean is 1237/432. Differentiating the entire orbit, including the transformed PCO positions, gives exactly

    ∂a G(1/2;−1,2) = −62635/10368,
    ∂b G(1/2;−1,2) = +28885/10368.                 (1)

check_local_generator.py independently reconstructs the same split-ghost determinant and differentiates the rational orbits (not a finite difference). The independent reviewer also reproduced (1) from the stored rational coefficients. A smooth symmetric nonnegative bump supported sufficiently near y=1/2 in seed a→a+δρ(y), with its cyclic images, maintains the original sewing collars and all puncture/PCO margins for small δ. By continuity (1) gives a genuinely nonzero first variation of the actual summed compact coefficient. Physical one-b orientation is minus raw, so δA4 has the opposite sign to δG. The denominator cubic T0=1/4 and both full retained inverse subtraction slopes are unchanged. Thus the raw ratio a_z*=A4/T0 itself varies in such a compatible family, not only because one changes α or fits a subtraction constant.

The origin is standard off-shell descent, concrete in this case. Replacing B by Q_B B changes its −2 φ contribution to zero, so the degree-two transgression with one ξ difference, one +2 ghost PCO and one base b now has the correct φ charge −2 and total ghost number 5−1−1=3. The bare external vertical component was zero; this higher-form component is **not** excluded and its integral is nonzero by the explicit variation above. In the compatible infinitesimal family this is precisely the B-slot term of the BRST descent, not an uncounted physical boundary amplitude. No cubic, collar or physical Ward discontinuity has been introduced.

## 2. Actual EOM generator of that degree

Let x denote the retained **unrescaled** literal ξ¹ coordinate (even), x* its odd canonical dual, c the odd raw rigid gauge ghost, z the odd spectator ghost and z* its even canonical dual. Fix the ordinary action convention e^(−S), S2=−C_D x²/4, C_D=π³/g_B, and in a chart with the mixed auxiliary cubic write S3=κxu with u=bar w w using the SWY normalized mixed collective coefficients w (raw worldsheet W=C_D^−1/2 w), |κ|=1/4 in the SWY attached convention; use the actual κ of the chosen section, not the attached value in the cyclic section whose leading orbit average is zero (D463). The canonical quartet in D452 fixes this free inverse. Relative ghost degrees are gh(x*)=−1, gh(z*)=−2, gh(c)=gh(z)=+1. The degree-two form in §1 with B→C has exactly the component

    F4 = f z* z c x*.                              (2)

Its ghost degree is −1, parity odd, actual CP word permitted, and its coefficient f is fixed in the local family by the worldsheet BRST descent. We do not set a new absolute inverse BPZ normalization by a fitted value; in the chosen action-coordinate convention the following exact EOM identity specifies the component's relative map. For (A,B)=Σ[∂_r A/∂q ∂_l B/∂q*−∂_r A/∂q* ∂_l B/∂q] and the left-derivative Δ=Σ(−1)^parity(q) ∂q∂q*,

    (S2,F4)=−(C_D/2) f x z* z c,
    (S3,F4)=κ f u z* z c,
    Δ_z F4=−f c x*.                              (3)

The first is exactly the slope variation probed in §1. The second states what happens to the ghost generator when the auxiliary has its leading nonzero source: the induced u term is the opposite of evaluating the first at the shifted-mean x=m=2κu/C_D. Thus the raw gauge coefficient linear in an auxiliary is not separately an invariant of changing the local section. In addition the quantum BV transformation contains −Δ F4 in this convention. For this one spectator orientation that trace is nonzero **in the enlarged BV chart with the spectator canonical pair included**. It must not be counted as a physical charge-one density term if the spectator is only an external probe and not an integrated field. In a full conjugate charged pair with genuinely opposite coefficients the traces can cancel, but the selected proxy alone neither proves that full trace nor determines the transformed gauge/source law. Other ordinary action terms and the rest of the proper BV generators likewise transform. This is an explicit EOM/canonical mechanism, not a physical gauge anomaly or an instruction to discard the quartic.

## 3. Conditional scalar-ghost auxiliary Ward companion

D370 AUDIT-EFFECTIVE-TRACE verified the magnitude 1/4 of a one-chiral projected free matter-current branch raising the exceptional x state to a possible physical λ insertion. This does not establish the true common reflected/doubled charge, whose coefficient may differ or cancel. In this section use k for the putative completed coefficient in Qλ=k x plus other terms, on an actual common leading auxiliary Gaussian with S_x=S2+κxu (ξ¹ sign consistent throughout). γ is the even bookkeeping ghost of degree+1 of the scalar charge, λ the odd retained physical fermion and λ* its even canonical dual. All signs use (2),(3)'s BV convention; an individual chiral branch is not substituted for k. We work to first order in this external γ source, with all antifields kept until the projected coefficient is extracted.

A **Haar-coordinate** canonical generator

    K=2k/C_D,   F_H=K γ λ* x_H*                 (4)

has ghost degree −1, odd parity and ΔF_H=0. Its ordinary bracket with the actual auxiliary action is

    (S_x,F_H)=−γ λ* k(x−m),   m=2κu/C_D.        (5)

Therefore (4) converts the candidate antifield-linear γ λ* kx row into γ λ* km, inducing the source term from the same action which fixes the mean, not a zero-mean shortcut. Other λ-dependent ordinary action terms produce x_H* companions through (S_other,F_H); higher source/antifield terms also transform. This is the cotangent version of the fact that the free quartet's B→λ matrix element, if present, is homotopy trivial on the contractible B/C block (Q_B B=−C/2, Q_B λ=0). It neither constructs the full Q nor asserts that discarding other blocks preserves nilpotency.

Now assume additionally the specific strict scalar ghost/body transport hypothesis of D485, c_H=a(x)c with even regular scalar a (other body coordinates held fixed for this calculation). The D487 number might be the raw slope of this a **only if** the actual physical map has been established; it is not asserted here. The cotangent lift is

    c_H*=c*/a,   x_H*=x*−ell' c c*,   ell'=∂x log a.

These signs follow directly: (c_H,x_H*)=a'c−a ell'c=0 and (x_H*,c_H*)=0. The odd ghost coordinate Berezinian is 1/a, so on the same body slice e^(−S_R)=e^(−S_H)/a, or S_R=S_H+log a, including the appropriate semidensity. **Transport (4), not just its leading field term:**

    F_R=K γ λ* [x*−ell' c c*],
    Δ F_R=+K γ λ* ell'.                          (6)

The second term in F_R is the precise higher-antifield ghost companion. In the quantum canonical variation δS=(S,F)−ΔF (action convention includes the coupling),

    (log a,F_R)=+K γ λ* ell'=ΔF_R.               (7)

The cancellation of (7) is algebraic, not a prediction of the scalar ghost normalization. Ignoring the induced ghost companion but keeping a source-dependent measure generates a spurious extra term. Equations (5)–(7) show the transformed raw action is the transformed Haar action plus the same pulled density in these coordinates. First-order γ and field antifields are retained; no assertion of strict full nonlinear closure from (4) alone.

## 4. Exact shifted Gaussian crosscheck and scope

Use the same oriented imaginary auxiliary contour and normalized expectation as D484/D485. Its Haar mean m and covariance −2/C_D follow from the entire quadratic and source. For regular analytic a with no poles on the common contour and matching endpoint decay, the raw density is ρ_R=ρ_H/a. Integration by parts gives exactly

    ∂x log ρ_R=(C_D/2)(x−m)−ell',
    ⟨x−m⟩_R=(2/C_D)⟨ell'⟩_R,
    Q_H λ−Q_R λ=−K ⟨ell'⟩_R.                   (8)

No positivity is assumed. For a=e^(βx), e.g., R/H=e^(−βm−β²/C_D) and the raw mean is m+2β/C_D exactly; the sign follows from the rotated variance, not a real-contour Gaussian. With ξ¹=ε²z, C_D=π³/ε⁴, the scaled covariance is −2/π³, precisely D485. At leading small slope ell'=a_z one gets the same source-dependent correction as in (6) before density compensation. A formal linear map a=1+a_z x is sufficient for the coefficient at zero, but global finite manipulations require the stated invertibility and contour conditions. In a chart with κ=0 set m=0 only after the same section is used for all action rows. No actual physical β or k is fixed by this check.

D487 now calculates a_z* in a specific **raw ghost spectator** chart, and §1 proves its actual compact section variation; its value may therefore be transported into other action/source terms (3). Equations (6)–(8) identify the required conditional auxiliary and ghost companions if a genuine scalar Haar map is obtained. The operator k still lacks the full reflected/doubled physical Ward calculation, and the raw ghost proxy is not itself the physical source map (D482). In particular D486 explicitly finds an ordinary massive mixed antighost coupling to cW, and a complementary common-charge lower disk: the ghost-dependent heavy fibre is not generically the scalar ghost-independent fibre assumed here. Its connected contractions and the simultaneous heavy Lagrangian/source transport are additional real terms, not accounted for by (7) or by a single Gaussian. Neither nonzero a_z* nor its canonical redistribution decides c_half. No contact with specialists, novelty or physical theorem claim.

Reproduction: `python -B check_local_generator.py` (actual ordered ghost determinant, cyclic compact variation); `python -B check_auxiliary_companion.py` (explicit exterior-algebra canonical brackets, Δ signs, (3),(5)–(7), exact exponential-map Gaussian). Independent hostile reviews verified the actual rational PCO derivatives and every canonical/density sign, with the above physical limitations.
