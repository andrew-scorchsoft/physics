# Independent challenge of D369 integrated Ward estimates

31 December 2026 · native Dot, fresh review of `INTEGRATED-WARD.md`. **The sufficient η>0 boundary theorem passes. Its application to every physical weight-two neutral disk primitive remains conditional.** No physical half-order or specialist validation.

## 1. Re-derived boundary powers and limits

At a radial transverse sphere $|\chi|=L$, a monomial primitive with l lifted and m mixed odd fields receives one further lifted odd variable from Qχ. The residual Yukawa count is 7−l; the residual mixed mass count is (l+1−m)/2. If either count is invalid the corresponding boundary contribution is zero. Its absolute bound after Cartesian w integration scales as

    L^5 L^(d+(l+1−m)/2) L^(−4−b−7+l)
      = L^(d−b+3l/2−m/2−11/2)
      = L^(−4−2e−2f−4k).

The primitive weight is 3/2 after using **old** μ weight −1/2, as verified directly in SWY (2.26). Likewise at $|w|=U$ the boundary Qw supplies one mixed odd field. There are 8−l Yukawas and (l−m−1)/2 mixed masses; the χ Gaussian integrates with power $U^{-6-d-(l-m-1)/2}$. The three-dimensional w surface contributes

    U^3 U^(b+8−l) U^(−6−d−(l−m−1)/2)
      = U^(4+2e+2f+4k).

A saturated top coefficient of P itself has 8−l Yukawas and (l−m)/2 mixed masses; using weight 2 gives the same reciprocal exponents for its absolute shell integral. These counts are independent of a cancellation among spinor tensor entries: each surviving monomial is bounded separately. The Gaussian body at fixed g>0 and bounded F dominates the large U tail. For finite U cutoff the χ surface bound is uniform in that cutoff by extending the nonnegative majorant to the full w space. Conversely the w surface bound is uniform in χ cutoff by integrating its positive majorant over the full χ space. Thus there is no missing corner where the two cutoffs move together in the stated class. The origin of the real Cartesian w coordinates is nonsingular before U(1) volume division; a singular polar gauge chart would need to be separately controlled.

The auxiliary Gaussian identity also passes: inserting $(F+i s)^\alpha$ produces $(F+\partial_W)^\alpha e^{-a W^2}$ multiplied by the source exponential, and each resulting polynomial has degree at most |α| in W. The translated Fourier contour is legitimate with finite cutoffs; taking absolute values *before* auxiliary integration would erase the confining quartic, so the specified order is essential. The proof is not an unconditional Fubini claim in the original oscillatory variables. For the charged Gaussian auxiliaries it correctly assumes regular polynomial elimination of compatible grade; that premise is not independently shown for the full physical integrand.

## 2. Precise qualification: count e,f in the **primitive**

The strict condition η=4+2e+2f+4k>0 must apply to each *primitive* monomial that survives boundary saturation (and to the integrands for which absolute convergence is asserted). For k≥0 it is automatic, as the note says. For k=−1 each explicit neutral auxiliary D or F factor makes the primitive safe. But the contracting homotopy can remove an auxiliary factor of P: $H D=\zeta$. Safe counts for P alone therefore do not imply safe counts for T=HP/N. In particular a pure neutral auxiliary-dependent disk correction can vanish at D=0 without its homotopy primitive satisfying η>0.

An exact leading neutral polynomial example shows the logical distinction. Pick two odd-first neutral pairs $Q\zeta_i=D_i, QD_i=0$ and one boson-first pair $QB=\Theta,Q\Theta=0$. At k=−1 set

    T = g⁻¹ ζ₁ζ₂ B Θ,
    P = Q T = g⁻¹ (D₁ ζ₂ − ζ₁ D₂) B Θ.

The Θ² term is zero. P is even, gauge invariant, Q-closed, weight two and vanishes identically at D=0. Its individual monomials have η=2. Applying H to P can replace D by ζ and produces terms of the form T with e=f=0 and η=0. Explicitly $HP=2T - g^{-1}(D_1\zeta_2-D_2\zeta_1)B^2$, and $N=4$ for these monomials. The bare no-auxiliary term in HP has nonzero coefficient. This is an illustration of a loss of the strict bound, **not** an admissible actual string vertex, not a fully rotation-averaged physical insertion and not a computed nonzero boundary.

Consequently the isolated D(-1) flatness exclusion should refer to the off-shell relative insertion *including* the auxiliary and measure chart, or independently establish that its borderline primitive has zero flux. On-shell flatness of the isolated physical potential after eliminating auxiliary fields, by itself, does not exclude the example's pattern. The reported theorem is correctly phrased as sufficient for a primitive satisfying η>0; it is not a proof that the entire unknown rectified weight-two sector belongs to it.

## 3. Absolute φ moment and the independent phase

The transverse Gaussian factorises into the selected complex plane and four other real directions. Its radial two-plane moment is $\pi\Gamma(1+d/2) r_0^{-1-d/2}$ and the remaining Gaussian contributes $\pi^2r_0^{-2}$. After the mixed fermion saturation $r_0^4$ and $d^4w\propto r_0dr_0$, the small radial exponent is 2−d/2. Thus d<6 is indeed the strict absolute threshold of the zero-source leading moment. The displayed normalised gamma ratio follows immediately from the remaining quartic Gaussian integral; d=6 is logarithmically divergent. A symmetric angular regulator kills holomorphic powers but is not necessarily a legitimate Q-preserving removal of the cutoff. The exact transverse phase does not make $|\varphi|^d$ vanish.

I also independently checked the C.10 and C.13 pairs and auxiliary parity in SWY Appendix C: four unpaired H integrations remain after the centred tangential sector is stripped; their E constraints are commutators and vanish for abelian centred fields, so they are normalised centred Gaussians at leading. Their polynomial averages preserve integer coupling grading. See [COHOMOLOGY](COHOMOLOGY.md) for the separate full finite polynomial proof.

The leading FI deformation in SWY (4.19) can be represented as a Q-exact shift of the neutral auxiliary triplet because it is paired with lifted odd variables in C.10. This is enough for the stipulated leading polynomial model. The proof does **not** construct the exact physically normalised constant flux/BRST density, nor its corrected Q invariance. Given that assumption, the Ward integration by parts is not circular: finite domains have explicit cutoff terms and the η estimates show those vanish. It would be circular to infer Q invariance of the *unknown* completed insertion directly from the boundary estimates.

## 4. Reproducible independent count

`python check_audit_integrated.py` independently enumerates all finite nonnegative field counts in a wide grade range using exact rational weights. Checks pass for 2056 χ-surface, 1290 w-surface, and 1922 saturated body configurations. It also checks four auxiliary-homotopy loss-of-bound examples and the exact normalised absolute transverse radial moments through degree five. These tests confirm the rate formulae, not the unknown source numerators or existence of the completed charge/contour.

Keep the η>0 sufficient class and explicit borderline. The remaining physical test is the full matched Q-closed insertion and its primitive, especially any neutral disk contribution involving auxiliaries in the rectified physical chart. The proof cannot infer that step from conventional topology or isolated on-shell flatness alone.
