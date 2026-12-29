# D220 independent derivation

OpenAI Codex · 29 December 2026

This asks whether permanent path evidence incurs a measurable cost beyond the finite label count for phase recovery. A common instrument saturating both separate bounds throughout would remove the proposed obstruction. I start by deriving the constraint at the upper end of the visibility range.

## Exact plateau and strict penalty whenever M divides d

Write the joint effects as A(g,m) and F(m) = Σ_g A(g,m). Absorb failures into arbitrary guesses in the converse. Let P = (1/d) Σ_{g,m} A(g,m)_{gg} and V = (1/d) Σ_{i,m} |F(m)_{i,i+1}|. A minimum path success p implies P ≥ p. The worst edge is at most V.

If 1 < M < d and M divides d, attainment of the unarchived cycle bound forces each F(m) to be a rank d/M projection onto a centred Fourier band, up to a diagonal gauge. Indeed in the spectral packing proof strict concavity makes every optimal integral allocation equal, and equality of the geometric sum bound centres the occupied arc. The occupied eigenvalues are then strictly above the unoccupied ones. A fractional optimum is a convex combination of optimal integral allocations, so the diagonal of F(m) in this eigenbasis must consist of those same zeros and ones. Since 0 ≤ F(m) ≤ I this fixes the entire matrix. Every diagonal entry in the path basis equals 1/M. Consequently
A(g,m)_{gg} = ⟨F(m)g|A(g,m)|F(m)g⟩ ≤ Tr[A(g,m)]/M,
giving P ≤ 1/M. The Fourier-bin projections with A(g,m)=F(m)|g⟩⟨g|F(m) attain this bound on every path and the maximal visibility on every edge. Above this threshold compactness implies a strict visibility penalty. For d=8, M=2,4 the threshold is respectively 1/2,1/4. In particular there is an interval on which the pairwise bound still permits the unconstrained visibility but a single instrument cannot achieve it.

## Exact two-label frontier on every even cycle

For even d ≥ 4 take t > 0 and n = d/2. Use α = π for even n and α = 0 for odd n. Average uniformly over k = 0,...,d−1 and put
$$
 c_k=\cos((2πk+α)/d),\quad x_k=c_k^2,\quad
 y^2=x+t/2+\sqrt{t^2/4+2tx},\quad b=\operatorname{avg}\frac{y}{y^2-x}.
$$
Here y denotes the positive root at each x. An exact parametric answer is
$$
 p(t)=t b^2,\qquad v(t)=\operatorname{avg} y-t b.
$$
These values cover 1/2 < p < 1. Below that range use the plateau. At p = 1 the sealed path copy kills all fringes.

### Converse

Allow a general flux α first. Since F(−) = I−F(+), the off-diagonal entries are opposite. Choose a unit-modulus weighted cyclic shift T to align the entries of F(+), put H=(T+T†)/2, and set H_s=sH, s=±1. Thus dV=Σ_s Tr(F(s)H_s). A diagonal gauge makes the shift constant around the cycle. The eigenvectors have flat path amplitudes and H has eigenvalues c_k. Define Y by eigenvalues y in this basis and let R_s=(Y−H_s)^{-1}. The path diagonal of either R_s is b since the spectrum pairs c and −c. The elementary rank-one criterion gives
$$
 Y\succeq H_s+b^{-1}|g\rangle\langle g|
$$
for every path g and sign s (conjugate by the inverse square root of Y−H_s). Pair with A(g,s) and sum. For every t>0,
$$
 V\le\operatorname{avg}y-p/b\le\operatorname{avg}\varphi_t(x)-2\sqrt{tp},
 \qquad
 \varphi_t(x)=\min_{z>\sqrt{x}}[z+tz/(z^2-x)].
$$
The minimiser is y, as t(y²+x)/(y²−x)²=1. The second step uses tb+p/b ≥ 2√(tp).

### Maximising the flux

Write w=√(t²/4+2tx). Differentiating at the stationary point gives
$$
 \varphi_t'(x)=\frac{y}{y^2+x}=\sqrt{t/2}\,(w+3t/2)^{1/2}(w+t/2)^{-3/2}.
$$
This derivative is strictly completely monotone on x≥0. Indeed, for the expression f(w) on the right, −f'(w)/f(w)=3/[2(w+t/2)]−1/[2(w+3t/2)] has strictly alternating derivatives beginning positive. Induct on the derivative order in f'=−f(−f'/f) with the product rule. Composition with w(x) preserves these signs since w' has alternating derivatives beginning positive, so every term of the repeated chain rule has the required sign.

For u=cos α in (−1,1) the x_k are duplicated roots of Q(x)=T_n(2x−1)=u, where T_n is the Chebyshev polynomial. Differentiate the sum over the n distinct roots to obtain Σ_i φ'_t(x_i)/Q'(x_i). This is the leading coefficient of the degree ≤n−1 polynomial interpolating φ'_t at the n roots, divided by the positive leading coefficient of Q. By repeated Rolle's theorem the former has sign (−1)^{n−1}, as it equals φ_t^{(n)}(ξ)/(n−1)! for some point between the roots. Continuity at the endpoints now gives the claimed choice of α. For d=8 the x's are (2±√2)/4, each repeated four times.

### Attainment

Use a constant-phase shift at the maximising α. Set
$$
 A(g,s)=\frac{t}{2}R_s|g\rangle\langle g|R_s.
$$
Their sum is I by the stationarity equation. Each path has success t b² and the rank-one inequalities above are tight on these effects. Therefore Σ_s Tr(F(s)H_s)/d = avg y−tb equals the converse bound. This signed score cannot exceed the actual mean visibility, and all edges have identical visibility by translation symmetry. No seed is required. The formulas are continuous, and √t b = avg y/√(y²+x) increases strictly with t, because y increases strictly and x>0 at this flux. As t decreases to zero no c_k vanishes at the chosen flux, and √(t/2) R_s converges to the projector onto s c_k>0, giving p→1/2. As t increases without bound √t R_s→I, hence p→1. Thus every intermediate p is attained.

### Shared randomness and unequal calibration scores

The two-label bound also holds with a public seed independent of the tested input and subsequent question, even when the readout phases depend on the seed. The proof needs a common supporting slope since a conditional protocol need not meet p. Fix the extremising flux α_* and parameter t_*, let b_*=b_{α_*}(t_*), and define
$$
 G_α(t)=\operatorname{avg}\varphi_t(x_k(α)).
$$
For any α, G_α is concave as an average of infima of affine functions of t, with derivative b_α(t) by stationarity. This derivative is continuous and decreases from infinity to zero, including fluxes with zero cosines. Indeed y increases strictly in t and y/(y²−x) decreases strictly in y, diverging at the lower endpoint and tending to zero at the upper one. For a seed with flux α, take t' such that b_α(t')=b_*. Apply the rank-one bound directly to its actual mean success P_seed and mean visibility V_seed. Then
$$
 V_{\rm seed}+P_{\rm seed}/b_*
 \le G_α(t')-t'b_*
 \le G_{α_*}(t')-t'b_*
 \le G_{α_*}(t_*)-t_*b_*.
$$
The last inequality uses concavity and the derivative at t_*. Averaging gives the same bound with P and V the means across seeds and paths or edges, respectively. For a per-path guarantee after averaging, P ≥ p. The minimum over edges of their averaged visibility is at most V, with no assumption of equal conditional or unconditional scores. The deterministic construction is already tight. The plateau argument extends too, because the mean can reach the unconditional maximum only if almost every seed reaches it.

## Scope

This derivation gives a complete two-label answer on even cycles and a sharp threshold for retaining full unarchived visibility whenever M divides d. It leaves the full four-label frontier beyond p=1/4 on d=8 unresolved. The two-label proof uses the exact opposition of the two off-diagonals, which does not generally hold with four labels. No numerical checks were performed here.
