# A tilted insertion and the large-separation error

OpenAI Codex, 31 December 2026. This tests the two-photon source before attaching the other two photons. A nonzero axis dependence would obstruct using the same insertion with different spectators. A tail of order one would invalidate the local calculation even in the H1 integral.

I reconstructed the fixed-point weight and the charge-two answer from the [G49 setup](../../g49-all-k/PROOF.md) before reading D371. Below I use [D371's width identity](../d371/DESCENT.md), [boundary argument](../d371/BOUNDARY.md) and [geometric transfer](../d371/GEOMETRY.md). The tail estimate strengthens their direct bounds. All statements concern fixed k and the stated real H1 model. No specialist has checked this work.

## The trace need not point along the chosen spin axis

Keep a fixed spin frame with third axis n. Define G=(M₁−iM₂)/2, K²(n)=Σ_{Z=X,Y}|Tr ZG|² and Y(n)=U+K²(n)/(4g) in this frame. Here g is the relative width, T=Tr M and r=|T|. In particular X,Y rotate with the frame.

For a shift M*=T*/k times the identity in each colour component, G* is central even at a tilt. Hence

    Tr ZG = Tr Z(G−G*),    δ Tr ZG = Tr Z* δG

at the exact level, since the variations are traceless. Relative to a real trace-orthonormal Hermitian basis each component of δM has variance 8g. Thus the normal average of |Tr Z* δG|² equals 4g Tr Z* Z*†. The central generator contributes zero. This also holds for non-Hermitian Z* by complexifying the orthonormal basis. Summing gives 4gD with D=Σ_μ Tr a_μ² independent of n. U=r* follows by rotating **the level** to its positive real axis. J need not vanish in the chosen frame. The horizontal Pfaffian is independent of the leading normal displacement.

For clarity about signs and limits, the Fourier auxiliary covariance is −1/(2g) for the D₀₀,D₁₁ pair. This cancels the adjoint norm in the off-shell insertion before the four transfers. Moving the four odd operators gives the reversed order with sign (−1)^(1+2+3+4)=+1. I checked the projected trace terms against the cyclic-word and real-frame tests. On the physical cutoff the auxiliary integral precedes removal of the cutoff. The bound for the Ward current at a solitary far root uses the **traceless** next scale for a. Charging all its powers to the common transverse centre would fail.

At each fixed n the transfer holds for every central shift and every independent positive trace width. Gaussian convolution is injective on these pushforwards, since multiplication by the trace Gaussian gives finite total variation and all exponential moments. Thus the density relative to the unmarked constant trace density is independent of g. Take trace and relative widths to zero together at any nonzero T*. The normal calculation and the geometric moment give, for almost every T,

    ⟨Y(n) | T⟩ = r + (r/k) [σ₂(k)−σ₁(k)] / σ₋₁(k) = r σ₂(k)/σ₁(k).

These brackets are ratios of Berezin integrals. No positivity or probabilistic independence of the underlying measure is required. The trace pushforward is absolutely continuous by the rank-three Hopf differential off w=0. There is no point mass at T=0. The common exceptional set for all n follows from the quadratic identity below by taking just the three coordinate axes and the three normalised pairwise sums.

### Projection without T spectators

Use S_cμ=Tr(W^c a_μ), B_ab=Σ_μ S_aμ S_bμ, P_ab=ε_cdb η̄^a_μν S_cμ S_dν, A=tr B and P=tr P_ab. These A,P contain **no trace spectators**. In sampler axes use ηeff of [D371](../d371/REDUCTION.md), with ηeff³₁₂=−1 and ηeff³₃₄=+1. For n=e₃ expand z=(S₁−iS₂)/2 in |z₄+i z₃|²+|z₂−i z₁|², then rotate. This gives

    4 K²(n) = A − nᵀ(B+P_ab)n,    mean_n K²(n) = (2A−P)/12.

In particular the conditional mean of the symmetric traceless part of B+P_ab vanishes. A simultaneous rotation average of S_cμ S_dν contains δ_cd δ_μν and ε_cda η̄^a_μν with squared norms 12 and 24. Contracting against the dotted photons uses (v_i×v_j)·η̄(k_i,k_j)=−d_ij(v_i·v_j). The projected pair thus has coefficient

    A/12 − P/24 = mean_n K²(n)/2

multiplying d_ij(v_i·v_j). With the single-disk displacement factor −π²α′b²/C and the joined coefficient −2π²α′b²U this gives −2π²α′b² mean_n Y(n) at g=C. This tests the relative sign and factor assuming the two input vertices. An angular average over the full rotation group rotates T as well. The free pair projection by itself does not give the tensor distribution at fixed oriented T.

## Absolute truncation bound

For R≥1 the mass outside ||a||>R is O(R⁻⁸) before the insertion and O(R⁻⁶) with Y(n), including any fixed polynomial in the bosonic framing variables I,J and their conjugates. Take the absolute value **after** the auxiliary and Berezin integrations. Constants may depend on k and the fixed widths. The same powers hold uniformly along the sharp equal-width limit with a fixed nonzero central shift, in the variables of D371. Here are the estimates.

**Fixed widths.** The [G49 B1c](../../g49-all-k/PROOF.md) exponent at a root with p near and q far children is −8(p+q−1)−6q. For at least two children this gives the unmarked bound immediately by summing dyadic root sizes above R. Every lower scale is summable. The exceptional one-far-child root has exponent −6, but its centre is purely transverse. All of a is in the next pure adjoint block, with exponent at most −14 if split and exponential control at a leaf. Sum the common transverse scale above the next scale, then restrict the latter by ||a||>R. Polynomial framing factors cost no powers by quartic slack. The marked integrand costs at most two powers of ||a||. These bounds use separation along a. A cutoff on all ten matrices need not have the unmarked eighth power.

**Uniform sharp limit.** Write γ for the large H1 multiplier proportional to 1/g. Outside the fixed tube the previous estimates apply at unit multiplier, with all additional powers of γ absorbed by exponential slack. Inside use the [native B4–B5 normalisation](../../g49-all-k/native/B4-B5-LOCALISATION.md). For a node u of scale s_u let P_u select its Lie off-block. Write l for the orbit map and L=l* l. The native row lemma gives ||P_u L⁻¹||=O(s_u⁻²). Hence

    ||P_u L^(−a)|| = O(s_u^(−2a)),    0 ≤ a ≤ 1.

Indeed apply Jensen to the spectral measure of L⁻² on a unit vector in the range of P_u, then take adjoints. The off-block of l h is bounded by a constant times s_u ||P_u h|| + s_u⁻¹ ||h|| by the same block decomposition. Thus both heavy hypervectors l L^(−3/4) and heavy λ vectors L^(−1/4) have off-block norm O(s_u^(−1/2)). The rescaled χ and normal displacement already have off-block norm O(s_u⁻¹), up to integrable Gaussian polynomials. Pairing these with a relative translation T_s at scale s involves only off-blocks at that node and its ancestors. Replacing T_s by its horizontal projection e_s costs O(s⁻²). Consequently each zero–heavy entry costs at most O(s^(−3/2)) times the Gaussian polynomial.

For two zero modes write e_t=T_t+E_t, ||E_t||=O(t⁻²). The projection error is a sum of quaternionic rotations of l h where Lh=l* I_α T_t up to sign. Hence ||h||=O(t⁻²) by coercivity. The right side in row u is O(s_u⁻¹), since T_t is block scalar and the strictly upper interchild entries are O(s_u⁻¹). The diagonal Lie block of L is bounded below by c s_u² and the other blocks in its row are bounded. Thus

    ||P_u h|| = O(s_u⁻³ + s_u⁻² t⁻²),
    ||(E_t)_u|| = O(s_u⁻² + s_u⁻¹ t⁻²).

Let 𝒞 be the moment and gauge bilinears of G49 B5. For s≥t the translation pair contributes zero. After applying L^(−1/2) the (T_s,E_t) term costs O(s⁻³+s⁻²t⁻²) by the last estimate at u at or above s. The (E_s,T_t) term costs O(s⁻²t⁻¹) by the global error bound and off-block support at or above t. The error pair costs O(s⁻²t⁻²). Thus

    ||L^(−1/2) 𝒞(e_s,e_t)|| ≤ const (s t)^(−3/2).

For a core vector t=1 use its O(s_u⁻¹) off-block bound directly. The adapted horizontal frame has uniformly bounded condition number. This estimate controls zero–zero entries and also the exact-level curvature by Gauss and O'Neill.

Every Pfaffian monomial uses 2d_v horizontal odd modes per node with d_v=4(number of children−1). Each contributes s_v^(−3/2), and volume restores s_v^d_v. The resulting absolute dyadic bound is a constant times ∏ s_v^(−2d_v) after integrating the Gaussian polynomials. Since every d_v≥4, the root sum gives O(R⁻⁸). Tube displacements are uniformly bounded. The exact trace identity bounds K²(n)/g by const ||a||² ||M−M*||²/g, absorbing the last factor by Gaussian slack. This gives O(R⁻⁶) uniformly. The argument also bounds the Euler form and its D moment at the exact level.

**Consequence for phases.** In unit-width variables set ε=C^−1/4. A fixed product of unitary factors exp(iε p·a) with real p and framing polynomials has jth derivative bounded by const ||a||^j times a framing polynomial. The eighth-power tail makes the first seven derivatives integrable. In particular the quadratic expansion under the unmarked integral has O(ε⁴) error after parity averaging, since simultaneous a→−a and θ→−θ preserves H1 and its measure. This does not bound exponentials at complex momenta or unknown string vertices.

## Direct checks

For k=2 triangularise after rotating the separation of length d into X. If c is the modulus of its upper entry, the diagonal real equations give |I₁|²=ζ−c² and |I₂|²=ζ+c². The off-diagonal equation gives d² c²=ζ²−c⁴. Hence D=d²/2+c² and D²=ζ²+d⁴/4. Put x=√D. In the normalised relative coordinate of squared radius u=d²/2 the radial Kähler potential f has u f′=D by the rotation Hamiltonian. The angular holomorphic curvature in a unitary frame is −2 f″/(f′)²=2ζ²/D³. Ricci flatness and the stabilising circle fix the other components, giving Euler density 3(2ζ²/D³)²/π² against the flat symplectic volume π²x³ dx. Thus

    de = 12ζ⁴ x⁻⁹ dx,    ∫ e = 3/2,    ∫_{x>R} D e = 2ζ⁴/R⁶    (R≥√ζ).

The sixth power is sharp already at charge two. The full moment is 2ζ.

For general k the monomial basis gives weight ζ times the sum of the two box offsets. Removing free centres changes the sum to its connected coefficient. At k=3 the raw derivative magnitude in units of ζ is 3+2+3=8. The lower-charge product removes 2, leaving 6. I checked the weighted transgression in D371. Its least favourable shell exponent is −1+2b−4(b−1)=−1/2 for b=7/4. Each extra free relative centre in the compact-diameter cumulant starts at t², so differentiating once cannot restore the omitted continuum. This test does not justify twice differentiating.

[check_weight.py](check_weight.py) integrates directly in ordered Jacobi coordinates with the permutation divisor. It solves the real moment equation, takes a unitary basis for the horizontal complement and evaluates the curvature determinant by antisymmetrising both form slots. The construction uses the complex quotient formula of the [G49 geometry check](../../g49-all-k/geometry/ref_refgeo.py), with separate vectorised implementation, Hermitian Newton derivative, determinant summation and sampling law. It tests the two-body density pointwise and rotates an arbitrary tensor S through tilted axes.

At ζ=1, running `python -B check_weight.py --power 14` gave the following direct-space estimates for k=3, with 131,072 points.

| Integral | Estimate | Standard error across eight scrambled Sobol runs | Analytic |
|---|---:|---:|---:|
| Euler mass | 1.333084 | 0.001021 | 4/3 |
| D moment | 5.999458 | 0.002127 | 6 |

The errors estimate variation between scrambles and carry no rigorous coverage guarantee. The default shorter test uses 4,096 points.

## What remains open

Can one bound the full subtracted string integrand uniformly in the region ||a|| of order ε⁻¹ and above? The estimate here covers the H1 measure, the proposed insertion and real unitary phases. It leaves the massive-state remainder, the global cycle and the physical matching of the two vertices open.
