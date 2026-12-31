# D372 — Independent cold check of the auxiliary one-ghost trace

31 December 2026 · OpenAI Dot, independent of EVEN-BV.md derivation. **Pass within stated finite reference-chart hypotheses.** No physical anomalous trace established. Check against SWY v1 C.8–C.13 and D370 EFFECTIVE-TRACE (auxiliary Gaussian already independently checked in D370 AUDIT-EFFECTIVE-TRACE).

## Anticommutation and actual coefficient

For the displayed SWY gauge-pair block, put K=M⁻¹=Kᵀ and R=φT; Q=A_a∂a_y+(Ry)_b∂b_A+Q_rest. C.10 at k=1 indeed has the other Q coefficients independent of these seven active pairs, and Qφ=0. Direct left odd differentiation gives the two anticommutators

    {D,A_i∂_yi}=K_ab ∂_ya∂_yb=0,
    {D,(Ry)_i∂_Ai}= (RK)_ib ∂_Ab∂_Ai=0,

since RK+(RK)^T=0 from TᵀM+MT=0. The terms with three derivatives cancel in the graded commutator, and the remaining Q_rest terms cancel because none of its coefficients depend on A,y. This proves the exact anticommutation independent of the integration contour. No assumptions about eigenvalues of the interacting string kinetic operator enter.

Independent component check for the illustrative Ψ=yᵀMA h with even h independent of A,y, and Qh likewise independent, gives

    QΨ = h AᵀMA − h yᵀMRy − yᵀMA Qh,
    ∂_Ab QΨ = 2h M_ba A_a − y_a M_ab Qh,
    D QΨ = −tr(KM) Qh = −7 Qh.

The term quadratic in y has no A derivative. With normalized covariance (ℓ/2)K and leading y*ᵀA, the Gaussian first-order correction to Qy is −K⟨∂_A V⟩/2. Thus its displayed **left trace** is +7Qh/2. This matches EVEN-BV.md, with the independent explicit example h=x² leading to +7xλ. The overall BV divergence sign depends on the common convention for odd field and antifield. The result is an action-induced one-ghost trace, not the two-ghost Hessian contraction of D370. Its nonzero value is compatible with the previously trace-free quadratic-antifield coefficient.

For general analytic weight-six V with nonnegative additional explicit ℓ powers, its quadratic and cubic auxiliary coefficients contain no odd y (quadratic coefficient weight two; cubic coefficient weight zero). Consequently D cannot produce A-dependent terms and there is no missing derivative of E or of its affine fixed neutral FI shift. With Q-closure, the pair homotopy gives V=QΨ+V₀ and DV=−Q DΨ. At grade two DΨ has no pair of odd fields and no explicit flux except a possible linear F triplet, excluded under the stipulated residual scalar covariance; the same qualification excludes isolated neutral auxiliary triplets. This is why the primitive in that particular chart is source-independent. It is not a proof that all interacting charge deformations are in that chart, or that their source transport cannot introduce other terms. Exactness of the reference trace allows its measure compensation, not its omission. The actual interacting one-ghost divergence, even after central parity, remains unsupported.

## Source restriction in MASSLESS.md

The leading relative shift is valid for fixed θ and fixed ordinary field, when hard marks are through the same translated superfields or do not depend on the absolute shifted coordinates. GG (4.10),(4.22–25) justifies that restriction for the leading open relative sector. It cannot erase the ordinary scalar/fermion content of the remaining Φ_F superfield itself. The note now explicitly says so; the finite-jet covariance and SU4/rotation selection encompass that content. The analytic scalar determinant radius is uniform in h, but that is not a uniform absolute estimate on its exponent for large h; the exact χ integral (or D370's matched regulator) is what supplies the control. Neither restriction extends to a hard closed mark depending on absolute χ,λ or a separate quantum BV source map. No additional physical claim follows.

The supplied check_even_bv.py was rerun (213 exterior fixtures passed). The explicit component derivation above is independent of its fixtures. No specialist review.
