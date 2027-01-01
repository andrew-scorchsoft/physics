# Independent check of the marked SWY row reduction

1 January 2027 — independent native Dot hostile check. I derived the retained moment rows directly from the pinned [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.23)–(2.27), (3.2)–(3.4), before opening the candidate file for comparison; I had seen its headline formulas in the parent context, so this is an independent calculation, not fully blind. Script [check_rescaling_review.py](check_rescaling_review.py). No specialist review.

**Verdict.** Equations (1)–(7) of [RESCALING](RESCALING.md) survive within their stated multiplicative, saturated source sector, including the sign of the Gaussian determinant, the n=4 moment and the two lower-row obstruction. This does not establish the physical sector exhaustion or the D390 source equality. An additional concrete negative control below shows why the stated exclusion of merged sources matters.

## 1. Leading radial and odd measures

In SWY (2.26) the only retained action dependence on each of the eight lifted λ variables is through the two Yukawa terms, each linear in the corresponding mixed μ or μbar. With four flavours, each pair λ₁,λ₂ has two independent coupling rows; their 2-by-2 determinant is, up to the common phases already fixed by (3.3),

    Y+ Y− (w₁ wbar₁ + w₂ wbar₂).

Multiplying all four blocks gives exactly Y+⁴Y−⁴R⁴; the pure μbar μ insertion cannot survive the eight lifted λ saturation since its μ variables have already been used up. Independently the Pfaffian of a full skew block [0,B;−Bᵀ,D] with 8 lifted and 8 mixed odd variables is independent of D, and its determinant is det(B)² (checked with a nonzero antisymmetric mixed μ block and four different orientation factors). This applies only when external source and residual insertions do not otherwise carry lifted or mixed Grassmann variables.

Four real w variables have radial measure proportional to R dR, the six real χ variables to H²dH; the n homogeneous W² sources supply Rⁿ. The odd factor R⁴ yields the positive joint density proportional to R^(n+5) H² exp(−R²−RH). Hence the unnormalised monomial integrals are

    I_n(r,h)=Γ(3+h)Γ((n+3+r−h)/2)/2.

In particular n counts actual source factors, not pairs. The four-photon row is n=4; its ⟨R⟩=Γ(4)/Γ(7/2)=16/(5√π). An angular factor which vanishes for a selected physical external state would invalidate dividing by its leading amplitude; the calculation is the nonzero leading scalar radial projection.

## 2. Direct independent row table

I did not use the candidate's rescaling-invariant elimination to obtain the table. Directly insert, for each of the R and H grades, the terms m, −q R², −h HR, +4y+, +4y−, 0 d, +np and use I_n above, dividing by I_n(1,0).

| n | m_R | q_R | h_R | y+_R | y−_R | d_R | p_R | m_H | q_H | h_H | y+_H | y−_H | d_H | p_H |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|0|1|−2|−3|4|4|0|0|3|−3|−12|12|12|0|0|
|2|1|−3|−3|4|4|0|2|3/2|−3|−6|6|6|0|3|
|4|1|−4|−3|4|4|0|4|1|−3|−4|4|4|0|4|

This agrees with the candidate equations. All rows lie in the span of 1,n,1/(n+2) in this class; direct matrix rank is three (also checked through n=10). The combination F(4)−4F(2)/3+F(0)/3 is exactly −2q_R/3+4p_R/3. Therefore two lower zeros leave the counterterm U_R=q_R−2p_R.

I also independently checked the candidate's coordinate-measure sign without relying on its matrix G. For the reduced density the divergence of infinitesimal flows δR=2 a(R,H)R, δH=2b(R,H)H, a,b linear in R,H, gives the insertion

    ∂_R δR + ∂_H δH + (n+5)δR/R + 2δH/H
        − δR ∂_R(R²+RH) − δH ∂_H(R²+RH).

Every basis flow integrates to zero by direct gamma moments. The boundary is actually controlled here: at R→0 the integrated R-flux scales as R^(n+4) for a_R and R^(n+2) for a_H, while the large-H face, after integrating the shrinking R region, scales at worst H^(−n−2). Gaussian decay controls large R. The remaining independent odd rescalings are algebraic and cancel the odd measure against the saturated Yukawa powers. This confirms the 6 rather than 4 Jacobian for the R-dependent w scaling, and the analogue in the H-dependent χ scale; it does not prove that the worldsheet source is such a flow.

The exceptional Gaussian check uses a convergent analytic representative, log Z = const−log K/2−L²R²/(2K). Hence δ log Z=m_raw−δK/(2K)−[2δL/L−δK/K]L²R²/(2K). Both measure and quartic enter with the candidate's signs. This check does not choose the real string integration cycle, prove that marked exceptional exchange has this entire form, or exclude direct additional vertices.

## 3. New explicit merged-source negative control

A stronger attempt to extend the protected-row shortcut outside the candidate's multiplicative ansatz fails, even with U_R=0. Use only the existing D315 [radial generating family](../d315/README.md), the isotropic average of exp(j·W) with |W|=R, namely sinh(jR)/(jR). At actual even n, its coefficient is Rⁿ/(n+1)!. A merged-source formal mark R j², rather than a product of separately marked W² legs, contributes

    F_pair(n)=n(n+1)⟨1/R⟩_n/⟨R⟩_n = 2n(n+1)/(n+2).

Now take the complete *formal* residual insertion ε(−6R+2H+R j²). In the independent multiplicative entries this corresponds to m_R=−6,m_H=2 with all other marks zero; include the merged source separately. Then U_R=0, but

    F_total(0)=0, F_total(2)=0, F_total(4)=8/3.

All these integrals converge. The example is a concrete failure of using U_R as the sole diagnostic once a merged source is admitted, not a physical claim that this particular combination is generated by the D3 string amplitude. The candidate already excludes merged sources, and its restricted formula is unaffected. The source contact's affine n term modifies the effective obstruction despite the raw U_R being zero; this illustrates why the protected lower amplitudes and source-only hard vertices need a common physical normalization and a complete independent census before using the shortcut.

## 4. Physical E connection

I read [D389 DILATON](../d389/DILATON.md), in which t=−2πy and R_d−Q Df is the *normalized, matched* single-mark deficit after subtraction of the known background derivative. If—and only if—the candidate's entire single-mark mismatch contributes ε m₄F(4) in that normalized leading sector, the cross term 2t multiplies it to give −4π m₄F(4) in E=[Q₁√y] (A_dd−A_d−y²F_yy). The prefactor and sign are consistent. This is one term, not the full E, because direct joined two-mark terms C_d, a negative-grade contribution and transfer from physical θ-dependent, merged, tensor or cut-dependent sources have not been established.

Thus the next useful actual string test is the invariant combination of the common marked quartic and common per-leg coefficient, *alongside* an explicit test for merged-source terms in the same projection. No new physical half-order coefficient or complete background identity emerges from this algebra.
