# Independent review and an endpoint estimate, 28 December 2026 (workspace date)

I tried to break the example by checking smoothness at the origin, conservation, conservation in the *curved* example, normalisation, angular aliasing, the dominant energy condition, the Einstein sign and the constant subtraction. The counterexample and finite-probe conclusions survive with the stated scope. The estimates after the review are my own extensions, without an independent referee or specialist review.

## Checks

Write P_ij = S_ij + ρ δ_ij, ρ = S_00. For the proposed matter P_ij = ε(r² δ_ij − x_i x_j)/(r²+d²). Direct differentiation gives ∂_i P_ij = −2ε x_j/(r²+d²) = ∂_jρ. Its spectrum is 0,a,a with 0≤a≤ε≤ρ, so the principal pressures all lie between −ρ and 0. The null contraction is a sin²θ. The centre and edge densities are ε+1 and ε. Constant subtraction cannot reduce their oscillation. The example is local on the ball. Extending it by zero through the edge would violate conservation.

In the metric version m/r³ = (1/2)∫₀¹u²ρ(ru) du is smooth in r². The Cartesian spatial correction (f⁻¹−1)x_i x_j/r² is therefore smooth too. Using G^t_t = G^r_r = −2m'/r² and G^θ_θ=−m''/r gives the claimed eigenvalues with signature −+++. The additional term (ρ+p_r) f'/2f in the hydrostatic equation vanishes. Static observers are valid since f stays positive. R_kk = G_kk and (G+Λg)_00 = ρ−Λ in that orthonormal frame. This defeats any uniform modulus tending to zero based just on the defect and fixed frame normalisation. The density derivative peaks at ε/d. Neither example has uniform control of those derivatives. Exact Jacobson balance, a physical equation of motion for the matter, finite horizon measurements with controlled expansion remainders, and estimates uniform in every observer are different questions.

The six independent even components and three odd components give nine by rank-nullity. On the icosahedron the second moments are δ_ij/3 and the fourth moments have diagonal 1/5, mixed 1/15 and odd entries zero, directly from permutations of (0,±1,±φ) with cyclic positions and φ²=1+φ. Hence the RMS formula in the scout's notes holds. Cauchy–Schwarz with weights 1,1/3,2/15 gives squared dual norm 1+3+(15/2)(2/3)=9 since ‖nnᵀ−I/3‖²=2/3. The great-circle restriction has frequencies at most two, so Bernstein gives the stated perturbation estimate. Add any amplitude error to the measured maximum before applying the factor. An upper bound on a signed sample alone does not control absolute values without a sign condition. The nine-probe GitHub source exhibits sufficiency, while its six-axis counterexample by itself does not prove minimality.

## Closest prior work

I searched for almost-Schur, trace-dev-div, BMO and pressure endpoints, logarithmic anisotropic vacuum, Kiselev stress, null closures, Einstein error estimates, finite probes and designs, including arXiv, GitHub and Zenodo. The following are the substantial overlaps from opened sources.

* [Dymnikova (16)–(17)](https://arxiv.org/pdf/gr-qc/0010016#page=5) gives exactly the radial differential identity and the mass integral. [Visser §4](https://arxiv.org/pdf/1908.11058#page=5) gives the arbitrary mass-function version. Substituting a logarithm uses known freedom. No microscopic model follows.
* [Jacobson (2)–(6)](https://arxiv.org/pdf/gr-qc/9504004) passes from exact null equality to a single constant. [§6b](https://github.com/rhovision-org/quantum-logical-framework/blob/main/Einstein_Equations.md) gives the nine integer null readings. [Haines](https://arxiv.org/pdf/2411.13356) treats spherical harmonics regression designs. I could not inspect [Zenodo 22714326](https://zenodo.org/records/22714326).
* [De Lellis and Topping, Thm 0.1](https://arxiv.org/pdf/1003.3527) and [Cheng, Thm 1.7](https://msp.org/pjm/2014/267-2/pjm-v267-n2-p03-s.pdf) control integrated oscillation for closed Riemannian geometry, the latter including general symmetric tensors with divergence proportional to the trace gradient. [The recent fixed-manifold paper, §6](https://hexagonmath.org/pdf/2612.09120v1#page=10) also discusses sup-small traceless Ricci on degenerating geometries. No unrestricted Lorentzian endpoint inference follows.
* [Carstensen and Heuer, Thm 1](https://arxiv.org/pdf/2403.01291) with s=0 on each rescaled Euclidean ball, after subtracting the mean scalar part from the mixed matrix, gives L² mean oscillation bounded by a dimensional constant times the null error. This immediately gives a local BMO bound and a logarithmic loss by comparing dyadic averages. [Tao §3, Propositions 3.4–3.5 and Problem 3.2](https://www.math.ucla.edu/~tao/247a.1.06f/notes4.pdf#page=12) explains the singular integral endpoint, log |x| example and exponential tail. [Kozono–Taniuchi, abstract](https://doi.org/10.1007/s002200000267) gives a related logarithmic Sobolev inequality. Logarithmic loss in itself is standard.
* The closest formula to the calculation below is [Constantin, Lemma 1 (4)](https://web.math.princeton.edu/~const/presf.pdf#page=3). He differentiates a spherical pressure average corrected by the radial velocity square, with a 3 radial minus trace integrand divided by radius, for the pressure Poisson equation of an incompressible fluid. Our identity follows by the divergence theorem for general conserved matrices. I found no earlier example in this search combining these normalised null tests with the static sharp coefficient below. This is limited evidence and does not establish priority.

## Sharp bound in the radial ansatz

If 0≤ρ+p_t≤ε, p_r=−ρ and |ρ'|≤L, then 0≤−ρ'≤min(L,2ε/r). Thus the exact supremum of ρ(0)−ρ(R) is LR for LR≤2ε and 2ε[1+log(LR/(2ε))] otherwise. The best constant error on the density is half this. To approach the supremum with smooth Cartesian tensors, approximate the minimum from below by nonnegative smooth functions vanishing near zero, integrate backwards and choose ρ(R)≥ε. This keeps the dominant energy condition. A bound on the Hessian instead gives min(Hr,2ε/r) since smooth radial symmetry sets ρ'(0)=0, with integral HR²/2 below crossover and ε[1+log(HR²/(2ε))] above. The latter upper bound does not require any claim of attainment.

## Static, no spherical symmetry, sharp leading coefficient for one constant

On a Euclidean spatial ball in a static Minkowski problem let ∂_i P_ij=∂_jρ as above. Assume all normalised null contractions lie in [a,b] and put w=b−a. Taking antipodal means gives aI≤P≤bI. Write M_x(r) for the ball mean of ρ−tr P/3. Applying the divergence theorem to (P−ρI)(y−x) gives M_x(r)=sphere mean of ρ−P_rr. Differentiating the *ball* mean therefore gives

    r M'_x(r) = sphere mean of 3P_rr−tr P,     |r M'_x|≤2w.

This is exact and sharp on shells, including the sign-changing case [−ε,ε] with w=2ε. For the ordinary density ball mean U_x(r), U−M lies in [a,b]. Consequently |U_x(r)−U_x(R)|≤w+2w log(R/r). Shifting a ball centre costs |∇_x U_x(R)| ≤ 3w/(2R) by the divergence theorem on P−(a+b)I/2. On any convex set K of diameter D whose R-neighbourhood is available, use the midpoint c of the range of U_x(R) on K. For |∇ρ|≤L,

    sup_K |ρ−c| ≤ (3/4)Lr + w + 2w log(R/r) + 3wD/(4R),   0<r≤R.

Choose r=min(R,8w/(3L)) for positive L,w. Taking w=0 gives exact constancy. If one only needs resolved means U_x(r), drop the first term with no derivative hypothesis.

The coefficient 2w of log(LR/w) cannot be reduced for fixed D/R, even with one freely fitted constant. Place two disjoint spatial balls of radius R centred in K. Write h=(a+b)/2 and choose a smooth radial cutoff χ supported in (δ,R), equal to one on [2δ,R/2], with derivatives O(1/δ) and O(1/R) on the respective transitions. In one ball set P=hI+(w/2)χ(I−2nnᵀ), n radial, and in the other reverse the sign of the perturbation. Outside take P=hI. Take ρ=C outside and inside define

    ρ = C ± [−(w/2)χ(r) + 2w ∫ᵣᴿ χ(s) ds/s].

Indeed ∂_rρ=P_rr'+2(P_rr−P_tt)/r, with tt denoting one tangential spatial entry. The tensor is smooth, has zero flux, and all readings lie in [a,b]. For a=0 a large enough C enforces dominant energy. Choosing δ=constant·w/L with a sufficiently large fixed factor enforces the gradient bound. The two central values are C±[2w log(LR/w)+O(w)], forcing the stated leading coefficient. For the full tensor replacing the density by one constant leaves bounded P and flux corrections, so the leading logarithm persists.

## Time-dependent extension, non-sharp

On a flat four-dimensional coordinate ball put A=S^μ_ν+ρI, with entries (0,−vᵀ;v,P), v_i=S_0i. Conservation implies ∂_μ A^μ_ν=∂_νρ. The same proof in four Euclidean coordinate dimensions gives rM'=sphere mean of 4nᵀAn−tr A for M the ball mean of ρ−tr A/4. The skew part cancels. If |q|≤ε then ‖P‖≤ε and |v|≤ε/2, so ‖A‖≤3ε/2. With spatial part z of the unit Euclidean normal, the integrand pairs P against 4zzᵀ−I₃ whose nuclear norm is ≤5. Thus |rM'|≤5ε. The preceding interior bound becomes (4/5)Lr + 3ε/2 + 5ε log(R/r) + 3εD/R for a spacetime Lipschitz density. Such balls can be inscribed in a diamond away from its boundary. It does not give a frame-independent global result. The static example establishes logarithmic order here too. No sharper dynamical coefficient is claimed.
