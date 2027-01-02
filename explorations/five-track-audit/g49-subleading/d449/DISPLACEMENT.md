# Exact normal common-DD displacement envelope

## 1. Classical worldsheet action: local half-disk proof

Consider one real flat target normal coordinate, or a vector of such coordinates, with Dirichlet values 0 and χ on alternating D3/D(-1) boundary arcs. The four tangent DN/ND twists are separate matter factors. In this normal sector the boundary-changing operator is a DD step; SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.2),(2.16) gives h=|χ|²/(4π²α'). Consider any nondegenerate bordered surface and disjoint admissible upper half-disks in local coordinates w about each jump. These are coordinates for **ground** operators before finite additional stubs. Exclude small semicircles |w|<ε. The harmonic solution on each half-disk decomposes
```
X = X_left + (±χ/π) arg w + v,
```
where v is smooth harmonic, zero on the two real diameter pieces. Its odd reflection is regular at the puncture; standard finite-energy ground asymptotics are understood. In polar coordinates, the cross integral of ∇arg w·∇v equals ∫ dr/r [v(r,π)−v(r,0)]=0. The step energy on the truncated half-disk is |χ|²/π log(1/ε). In the action (4πα')⁻¹∫|∇X|² it is exactly h log(1/ε). Ground normal ordering multiplies by ε⁻ʰ; hence the classical renormalised action is
```
Sren = (4πα')⁻¹ ( ∫complement |∇X|² + Σ_i∫half-disk |∇v_i|² ) ≥ 0.
```
All terms are nonnegative for real Euclidean χ. Thus the normal-DD ground classical factor exp(−Sren)≤1, including annuli with two jumps. For no jumps the ordinary positive harmonic action applies. Changing each *already admissible* local coordinate disk by a stub of length L>0, i.e. old w=e^(-L) new w, changes the subtracted ground action by hL per BCC. The factor is then ≤ exp(−2PLh) for P pairs. This is uniform in the shape of the surface and real χ; it does not require a comparison of growing arbitrary C(L) coefficients. This does not assert that removing existing stubs leaves disjoint disks or that adding a stub leaves the QME decomposition unchanged: common boundary transport is required.

## 2. Independent disk Green-energy check

Reflect the disjoint half-disks to full conformal disks D_i around real x_i in the plane with conformal radii r_i=|f_i'(0)|. Alternating neutral signs σ_i=±1 have Σσ_i=0. Free boundary DD separation by T-dual momentum σ_iχ/(2πα') has ground exponent hF,
```
F = Σ_i log r_i + 2 Σ_(i<j) σ_iσ_j log|x_i−x_j|.
```
Let u=Σσ_i log|z−x_i| and g_i be the positive Dirichlet Green function of D_i with a unit logarithmic singularity (extended zero). Then v=u+Σσ_i g_i is regular and harmonic inside each disk. Integration by parts therein gives ∫∇v·∇g_i=0; g_i=0 on the boundary and the shrinking inner-circle term vanishes. Neutrality controls infinity. Renormalise each energy by subtracting 2π log(1/ε) per pole. Inner circle flux gives Eren(u)=−4πΣ_(i<j) σ_iσ_j log|x_i−x_j| and Eren(g_i)=2πlog r_i. Consequently
```
0≤∫|∇v|²=Eren(u)−Σ Eren(g_i)=−2πF.
```
This gives the classical bound independently (P=1 is the classical conformal-radius inequality r₁r₂≤d²). For P=2 at x=(0,1,2,3), all radii 1/2, exp F=(1/2)^4(4/3)^2=1/9. The inequality is not claimed novel. This disk proof uses reflected disjoint admissible coordinate disks and ordinary real spacelike transverse momenta, not a complex contour.

## 3. All-mode real DD Gaussian envelope

The preceding proof also controls the separation dependence of oscillator insertions, not just the ground term. Finite derivatives of a regular harmonic v at a puncture are bounded by C_j sqrt(Sren) on an inner half-disk (odd reflection and harmonic expansion). Their polynomial products can be absorbed into exp(−η Sren) at any fixed positive η. The coefficient norm of the sine expansion in the full coordinate half-disk is itself controlled: for v=Σ_{n≥1} a_n r^n sin(nθ), ∫|∇v|²=(π/2)Σ n a_n². This yields a useful all-mode bound without a factor exp(C(L)|χ|²) from the classical normal field.

For clarity cut out each disjoint upper coordinate half-disk and use its sine modes. At a finite mode cutoff choose oscillator-normalised real interface variables φ and ω=diag(n), n≥1. In the complement the positive Dirichlet energy after enforcing boundary values is a quadratic
```
S_comp(φ)=1/2 φᵀDφ−Jᵀφ+S₀,  D≥0;
```
D is the Dirichlet-to-Neumann matrix, with real source J linear in χ. The half-disk regular ground energy is 1/2 φᵀωφ in consistent oscillator units. Completing the square gives μ=(D+ω)^−1J and the minimum Sren. Because S_comp is nonnegative at its actual minimiser, Sren≥(1/2) μᵀωμ. Projection against the Hermite generating function exp(−zᵀz/2+√2 zᵀω^1/2φ) yields the generating vector
```
C exp(1/2 zᵀBz+lᵀz),
B=(I−Dtilde)(I+Dtilde)^−1, Dtilde=ω^−1/2 D ω^−1/2;
l=√2 ω^1/2 μ,  C=C_geometry exp(−Sren).
```
Thus ||B||≤1 and ||l||²≤4Sren. Geometric determinant C_geometry is independent of χ (the quadratic part of a free action does not depend on constant Dirichlet values); its uniformity over compact regular charts is the separate ordinary BCFT issue. This finite-mode computation uses positive real bosonic geometry, not an indefinite superghost norm.

Apply a positive additional stub S_L=diag(e^(−Ln)). Then ||B_L||=||S_LBS_L||≤e^(−2L), ||B_L||_HS≤||S_L||_HS, finite uniformly in the number of retained modes, and ||l_L||²≤4e^(−2L)Sren. The Bargmann Gaussian integral for a symmetric squeezed vector gives squared norm
```
≤ det(I−B_L† B_L)^−1/2 exp(||l_L||²/(1−||B_L||)).
```
For example choose L≥1 so 4e^(−2L)/(1−e^(−2L))<1. The coherent factor is absorbed by exp(−2 Sren) from |C|² with a margin, leaving the ground BCC stub factor e^(−2PLh) in the norm. The determinant bound follows by diagonalising the real Gaussian in a finite cutoff (or Takagi factorisation), and det(I−B†B) remains uniformly bounded below by the HS/op bounds. The same argument with a fixed fraction of action left over controls any finite derivatives. This is an all-level **normal-DD matter** estimate; other matter sectors, ghosts, PCOs, loop momentum integration and physical chain/normalisation still have their own estimates.

## 4. Far connected graph criterion

For |χ_phys|≥δ, the mixed ground L₀ weight has positive gap h. Mixed internal hard edges with a fixed positive stub yield Gaussian suppression in χ; complementary massive closed edges have a positive mass gap and the fully matched ordinary short massless kernels have bounded Schwinger length. For a real Euclidean edge
```
K_m(z;t)=(4πt)^(-d/2) exp(−|z|²/(4t)−m²t)
```
(use the appropriate tangent or bulk dimension), choose exponential weight 0<a<m_* for a massive edge. The inequality a|z|≤η|z|²/(4t)+a²t/η with η∈(a²/m_*²,1) gives finite weighted L∞ and partial L¹ for t≥t₀>0, integrating t to infinity. The analogous short kernel is integrable for t in a bounded interval with t₀>0 regardless of m. Derivatives through finite order and polynomial distances absorbed by slightly reducing a. A finite connected cluster with such weighted kernels admits a direct spanning-tree bound: choose a path from fixed instanton anchor to the brane, distribute e^(a|χ|) along its edges by triangle inequality, choose spanning tree containing that path and integrate leaves by the applicable partial L¹, remaining edges by L∞. This yields Ce^(−a|χ|), even for hard graphs with loops. A pure instanton source-free factor is separate. Do **not** use a naked short massless ∫₀^L kernel as bounded: at coincident points it is singular; fixed positive coordinate stubs (or a proved common compact smoothing) are required to use this norm argument. It also assumes the actual multi-string vertices admit the corresponding weighted position kernels, not just a real-momentum bound. All-level mass and ghost summation must obey the collar estimates and gluing conditions.

For the finite unscaled source polynomial class, the exterior |χ_phys|≥δ is particularly harmless if these bounds, the physical measure and the stipulated weak-coupling expansion are uniform. In D447 notation ε=g_B^(1/4), the bare physical measure here is ε^14 (the six transverse, four real fundamental, eight dotted and eight mixed integrations give the leading ε^8 after scaling). On a fixed gap the actual w,μ,λ measure is unscaled; with r_total≥6 a far monomial has order at least ε^20 instead of ε^12. This is a *conditional* gap-expansion count: inverse powers from resumming unexpected interactions or a nonuniform measure would invalidate it. The normal DD envelope is a concrete input towards controlling those vertices, not proof of the whole physical far integral.

Prior sources include SWY (2.2),(2.16),(A.36–39), Sen's common Wilsonian stubs (1609.00459 §4) and the free BCFT setting of D447. The conformal-radius and elementary Gaussian half-disk machinery are standard and no priority assertion is made.

The DtN sine oscillator argument specifically treats common-DD open legs; closed punctures and tangent NN legs have continuous zero-mode kernels, handled separately if the weighted graph hypotheses apply. The finite Galerkin estimates are uniform relative to the geometry Gaussian, not an absolute normalization or assertion about every degeneration. The limiting relative Gaussian form on a compact smooth chart uses the elliptic boundary H^(1/2) form and dense sine approximation, with stub smoothing; no limiting noncompact geometry determinant is implied.

In the stipulated physical polynomial class D447 also gives a more modest adequate far test without demanding strict Gaussian damping: at the worst E=−2, j≤7, ρ=χ_phys/ε, the bound ε^j∫_(δ/ε)^∞ ρ^(−9+j)dρ=O(ε^8 δ^(−8+j)). If exact physical coefficients and measure maintain this tame envelope (not known), it suffices. Off-shell **external** mixed fields have h>0 at χ≠0; changing the chart to add stubs could transform source coordinates with inverse e^(+Lh) leg factors. Such inverse factors are not asserted to occur, but must be checked; the added-stub Gaussian is not a physical invariant without transporting the source/measure and controlling the BV boundary. Internal residual stub smoothing and the nonnegative original classical action are separate facts.
