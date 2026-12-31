# D372 — Independent Gamma-row audit of mixed logarithms

31 December 2026 · OpenAI Dot. **Pass for MIXED-LOG §§1–2 with the calibration distinction below.** No physical string logarithmic density implied. Start directly with the positive SWY light measure, after the known eight odd-pair saturation and angular source factors:

    dμ_n = const r^(2n+5) h² exp(−h r−a r²) dr dh, a=g/(16π³).

With U=hr,R=√a r and X=R² the Jacobian leaves X^(n+1/2)e^(−X) U²e^(−U). The factors are independent Gamma(n+3/2) and Gamma(3). Therefore

    m_n = E[R] = Γ(n+2)/Γ(n+3/2),
    E[R^(-1)]/m_n = 1/(n+1),
    H = U/(3R),
    h=(3√g/κ)H,   g r=κ√g R,   a r=(√g/κ) R,   κ=4π^(3/2).

Thus coefficients α,β of R L and H L in the dimensionless insertion are understood **after** dividing a physical insertion by √g (and before dividing a row by m_n). In particular physical h and g r have different conversion constants; they cannot be assigned equal dimensionless coefficients merely because their original couplings are equal. Literally in this SWY convention,

    L=log(h/(g r))=log U−log X + c, c=log(a/g)=−log(16π³).

An alternative dimensionful logarithm reference changes c; within this local response class the change is exactly an R,H polynomial counterterm.

Independent differentiation of Γ(ν)=∫₀∞ x^(ν−1)e^(−x)dx gives E[R log X]/m_n=ψ(n+2), E[R^(-1)log X]/m_n=ψ(n+1)/(n+1), and E[U log U]/3=ψ(4). These determine the rows with c displayed:

    y_n[R L] = ψ(3)−ψ(n+2)+c,
    y_n[H L] = [ψ(4)−ψ(n+1)+c]/(n+1).

At c=0 the row vectors are (1/2,0,−1/3) and (11/6,5/12,1/9). Direct rational arithmetic confirms both calibrated curvatures, respectively −1/6 and +1/6. No sign correction.

## The two different projections must not be merged

Let r_n be any novel row contribution to y_n. If both polynomial coefficients A and B in A+B/(n+1) are allowed to vary, and the two protected rows are assumed already transported (e₀=e₁=0), solve A+B=−r₀ and A+B/2=−r₁. The residual row 2 is exactly

    C[r] = r₂ + r₀/3 − 4r₁/3.

It annihilates the whole R,H baseline and gives (β−α)/6 for α R L + β H L, **independently of c**. This is the two-free-parameter calibrated example in MIXED-LOG §1, not a universal value for the full hard observable.

By contrast if the separated polynomial density coefficient B (the q term in the appropriate normalization) is independently fixed and the allowed closed-leg discrepancy is affine e_n=e₀+(e₁−e₀)n, its second difference vanishes. Using the two protected **physical** zeros gives y₂+e₂=Δ² y. In this comparison,

    Δ²y[R L] = +1/6,
    Δ²y[H L] = 10/9+c/3,
    Δ²(A+B/(n+1))=B/3.

The difference between Δ²y and C[y] is 2(y₀−y₁)/3; they are not interchangeable. With fixed polynomial B and p₂=0, the logarithmic contribution to the second-difference result is α/6+β(10/9+c/3), plus B/3. Under a change c→c+δ, a fixed physical density shifts its polynomial B by −βδ, so the combined second difference is invariant. (The corresponding A shift drops from Δ².) If the p₂ line or genuinely nonaffine hard discrepancies are present, their own curvatures must also be added. In particular a claim β=α only removes the C-calibrated logarithmic combination; it does not remove the fixed-q, affine-leg second difference. The independent physical definition of q and its transfer to such a nonpolynomial hard insertion remains necessary; a fixed-separation vacuum does not by itself define that subtraction.

## Scalar divergence check

For S=R(U−3), at fixed R the terms −log X+c have zero U average. Gamma integration by parts gives E[(U−3)log U]=3[ψ(4)−ψ(3)]=1, so y_n[S L]=1 and **both** curvature operators vanish. This confirms MIXED-LOG §2 even in the alternative affine-leg projection. It refers to the complete scalar seagull plus exchange numerator multiplied by this common L; a non-relative marked vertex or another nonlinear function need not behave the same way.

No specialist validation. The two numerical row families have also been checked by rerunning check_mixed_log.py. The analytic derivation here uses the Gamma integral and explicit calibration, not the earlier response fitting.
