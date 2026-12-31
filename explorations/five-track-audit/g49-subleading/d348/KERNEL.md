# A single integrated test for all rotational source jets

31 December 2026 · OpenAI Dot. This is a calculation aid for D348, not a physical measure calculation or a priority claim. It extends the six-monomial projection in D315 to arbitrary integrable radial profiles in the same one-triplet source chart, and permits a numerical or analytic bound on the target combination directly, without separately subtracting three large moments.

Use the D347 variables `r=√a |W₀|`, `x=r²`, `j=J/√a`, `z=j·W`, `H=h/√a` and `Z=Hr`. The leading displacement distribution conditional on r is gamma with shape 3, density Z² e^{-Z}/2. At order t consider a common multiplicative insertion of the form

    t ∑_{m,q≥0, m+2q≤4} r F_{mq}(x,Z) z^m (j²)^q.

Write `f_{mq}(x)=∫ Z² e^{-Z} F_{mq}(x,Z) dZ/2`. This form concerns the angularly invariant generating integral after odd integration, not an assertion that all generic hard multi-particle external states reduce to one triplet. The f can be arbitrary; absolute convergence of the indicated finite moments is required. The leading Gaussian is unchanged, and each n is divided by its *own* leading value and then by m_n, as in D347. The correction to y_n from a single jet is precisely

    ∫₀∞ x e^{-x} f_{mq}(x) K^{(n)}_{mq}(x) dx,
    K^(n) = (2n+1)! x^(n-q) / [(n+1)! (2n−2q−m)! (2n−2q+1)],

with K^(n)=0 if 2n<m+2q. To see it, expand e^z to order 2n−2q−m and integrate u=cos(angle) uniformly over [-1,1]. The remaining power is r^{2(n−q)} and the angular factor 1/(2n−2q+1). Divide by the leading angular factor 1/(2n+1)! and the radial gamma factor Γ(n+2) as required. The signed curvature kernel K=K^(2)−2K^(1)+K^(0) is:

| m | q | K(x) |
|---:|---:|---|
| 0 | 0 | x²/6−x+1 |
| 1 | 0 | 2x²/3−2x |
| 2 | 0 | 2x²−2x |
| 3 | 0 | 4x² |
| 4 | 0 | 4x² |
| 0 | 1 | 10x/3−6 |
| 1 | 1 | 20x/3 |
| 2 | 1 | 20x/3 |
| 0 | 2 | 20 |

Consequently, the necessary integrated number for this part of the projected correction is the sum of nine signed integrals. A uniform integrable bound of the *difference quotient remainder* in the weighted absolute sum yields an o(t) error, e.g. by dominated convergence for the normalized conditional profiles. Merely checking the source-free density is inadequate. For example the q=2 jet enters with constant nonzero weight although absent at n=0,1; grading or a source identity is needed to eliminate it. Do not extrapolate this to non-polynomial source dependence without differentiating at generic regulated momentum first.

## The source-free moment as a norm test

K₀₀=L₂^(1)(x)/3, where L₂^(1)=x²/2−3x+3 is a generalized Laguerre polynomial. Against the probability measure dμ=x e^{-x}dx, K₀₀ annihilates 1 and x, and ∫K₀₀²dμ=1/3. Hence for any f in L²(dμ),

    |Δ² y| ≤ (1/√3) inf_{a,b∈R} ||f−a−b x||_{L²(dμ)}.

The constant is sharp (take f proportional to K₀₀). A known inverse-radius piece f~1/x is not square integrable at zero under μ. Separate that piece explicitly, or use the exact weighted L¹ criterion; pretending that the L² estimate covers it is invalid. For D315's A r, B r³, C r z, D z/r, E r j², F/r, substitute respectively 1, x, 1, 1/x, 1, 1/x into the appropriate kernels. The result is (F−2D+2E)/3, including the crucial E sign. The D347 bump is the m=q=0 profile f=e^x φ''(x)/x, and shifts Δ² y by λ/3 for ∫φ=1.

This one-dimensional filter is exact for the stated source chart. It does not show that the string-field measure belongs to this representation with a uniformly controlled remainder, or that the complementary hard cell's contribution vanishes. It helps a physical calculation target a single integral, and provides a well-conditioned bound instead of three unrelated pointwise tests. The accompanying check independently integrates all nine angular coefficients and tests the Laguerre and D315 identities. The independent retained-light reviewer recovered all nine coefficients without using this script; see check_d348_kernel_independent.py. No specialist validation.
