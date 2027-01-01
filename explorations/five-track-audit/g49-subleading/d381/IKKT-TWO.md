# Exponential growth after the mixed integral at every k ≥ 2

31 December 2026 · OpenAI Codex. This strengthens the conditional contour test in [IKKT](IKKT.md). No specialist review.

Take the same H1 action, Euclidean mixed fibre, angles and holomorphic continuation as there. Let c=cos(2t), s=sin(2t), δ=cos(4t) and 0≤t≤π/8. **For every fixed k≥2 and δ<1/2, the adjoint integral is not absolutely convergent even after integrating all odd and mixed coordinates first.** This holds unmarked, with the radial four-photon mark (T·T)², with the D371 projected D⁶F⁴ mark and with the D375 axis average. At k=2 the complementary interval δ≥1/2 transports the Euclidean period absolutely, including the equality case. The direct absolute convergence estimate uses the Euclidean mixed fibre. For homologous mixed fibres the statements refer to the adjoint integral of the already evaluated period. It does not determine the physical OSFT cycle, exclude a different joint rotation or evaluate an oscillatory prescription.

## The convergent sector at k=2, including its edge

With the mixed bosons kept Euclidean, **δ≥1/2 is sufficient at k=2**. The period, including its holomorphic volume Jacobian, agrees with the Euclidean one. Thus the precise interval of absolute transport along these planes is 0≤t≤π/12 at k=2.

Use the real moment U=P(A) before the phases and write W⁰ for the traceless parts of W. View U and W⁰ as real three by three arrays in the colour basis σⱼ/√2. Both determinants are nonpositive. For U rotate the four rows A by SO(4) to set A₄=0, possible since the colour space has dimension three. The induced rotation of the self-dual triple has determinant one. If Aᵢ=xᵢ·σ, the resulting array is −4√2 times the cofactor matrix of the rows xᵢ, whose determinant is the square of the original determinant. For W use a singular value decomposition of w. Both unitary rotations act by proper rotations on the triplets, including in the transposed spin basis. For w=diag(l,m) with l,m≥0 the array is

    diag(√2 lm, −√2 lm, (l²+m²)/√2).

Write N=l²+m², q=l²m², Q=Σ Tr Wᵢ²=N²+2q, |T|²=N²−4q. For δ≥1/2 put D₀=(2c/√3) U and H=−√3 W⁰. Let α,β be the smallest singular values of D₀,H respectively, so β²=6q. Since det D₀≤0≤det H, the joining segment crosses a singular matrix. Its distances from the ends are at least α and β, by testing on a unit kernel vector. Thus ‖D₀−H‖≥α+β. Here and below the norm is Frobenius. Using Re P=c U and the Jacobi cancellation in the pure cost gives

    Re Σ Tr(Pᵢ+Wᵢ)² = M + (2δ−1) ‖U‖²/3,
    M = ½ ‖D₀−H‖² + |T|²/4 − β²/2 ≥ |T|²/4 + αβ + α²/2.            (1)

The remaining commutators and the χ²w² term have positive real factors δ and c. For δ>1/2 the expression controls ‖U‖² separately and hence Q by the square in M and |T|². The bound deteriorates near equality. The following argument is uniform all the way to equality.

### Away from the potentially bad face

Fix a sufficiently small constant η>0. Where M≥ηN², (1) controls Q and ‖U‖², since ‖H‖=O(N). Where M<ηN² and N≤1, those two terms are bounded. Either region therefore permits [G49 B1](../../g49-all-k/PROOF.md) in real preimage coordinates, with exponential slack and any polynomial in w. The odd row estimates are unchanged since the phases multiply entire matrix components by unit scalars, leaving commutation with block centres, off-block bounds and fundamental suppression intact. These estimates use absolute bounds on individual pencil entries after the colour decomposition. There is no need to bound the rotated Pfaffian by the Euclidean Pfaffian.

### The face with N>1 and M<ηN²

Take dyadic shells with ‖w‖ comparable to L and largest singular value of the real four by three coefficient matrix of A comparable to R. We have β comparable to N and ‖D₀−H‖²≤β²+2ηN² by (1). The second largest singular value of D₀ must exceed β/4. Otherwise on two orthonormal right singular vectors the sum of the squared displacements would be at least 2(3β/4)², a contradiction for small enough η. Also ‖D₀‖=O(N).

If the other two singular values of A are u≥v, the singular values of D₀ are comparable to Ru,Rv,uv in that order, by the cofactor description. Thus u,v are both comparable to N/R and R is at least a constant times L. In particular αβ is bounded below by a positive constant times L⁶/R². The rank-one part of A has size O(R), with remainder O(L²/R). The volume in A is at most a constant times L¹². Indeed the rank-one part has six parameters (one radius and directions on the three- and two-spheres). It is covered by O((R²/L²)⁶) balls of radius O(L²/R), each of ambient volume O((L²/R)¹²). The volume of the w shell is O(L⁸).

Rotate colour so the leading singular direction of A is diagonal. Decompose the six real transverse matrices B into diagonal and off-diagonal parts in this frame. The mixed term controls L² ‖B‖² since the smaller singular value of w is comparable to L. Projecting the commutators [A,B] along the leading left singular direction in four-space controls R² ‖B_off‖². The transverse integration therefore costs O(L⁻¹² R⁻¹²), with polynomial slack in L B_diag and R B_off. These are pointwise estimates at fixed A. No derivative of the colour frame is used.

For the odd pencil the eight trace λ rows must use all eight mixed odd rows. This costs at most O(L⁸). The remaining sixteen traceless diagonal rows of θ and λ must pair with off-diagonal rows by the commutator structure. Each costs at most O(L²/R) with the stated polynomial slack. Of thirty-two off-diagonal rows sixteen now remain, giving at most eight factors O(R) with the same slack. The resulting bound for the Pfaffian is O(L⁴⁰ R⁻⁸) times a polynomial in the rapid variables.

Altogether the dyadic bound, also with the radial mark absorbed using (1), is

    const L⁴⁸ R⁻²⁰ exp(−b L⁶/R²),     b>0.

The sum in L is O(R⁻⁴), summable in dyadic R. This gives uniform absolute tails, since bounded R also bounds L and the transverse tails there are Gaussian. Pull back the holomorphic top form to the homotopy with a smooth cutoff at real radius R_cut. Its Stokes error is bounded by a constant times this tail, since the angle velocity is O(R_cut) on the cutoff annulus and the cutoff derivative is O(1/R_cut). Taking R_cut to infinity gives equality of periods. This estimate uses the absence of extra odd masses.

## A two-colour saddle

Write σ₁,σ₂,σ₃ for Pauli matrices. For 0<h≤1/4 put

    a = √(h/(1+h)),     b = √(h(1+h)),      d = √((1+h)/h),
    A⁰ = (−d σ₃, 0, a σ₁, b σ₂)/2.

Here h is a shape parameter only. Embed this triple in the first two colours and pad by zeros. Start with A=√p A⁰, p large and real. Use the phases of IKKT and χ₁=m 1ₖ with m=exp(−it)/p, all other χ zero. The leading moment maps on the two colours obey

    P/p = −((1+h) e^(2it) σ₁, e^(−2it) σ₂, h e^(2it) σ₃),
    Σ Tr(Pᵢ²)/p² = 4(1+h+h²) δ + 4i h(1+h) sin(4t).

Put w=√p Z. Write its two active rows as the matrix

    Z₂ = (z₀ σ₁ + z₁ i1₂ + z₂ σ₃ + z₃ σ₂)/√2,

and the remaining rows as Z′. This basis is unitary for the Frobenius norm. Let N=Σ|zⱼ|². Then det Z₂=−Σ zⱼ²/2. For Z′=0 the Z-dependent part of the action divided by p², apart from the small mass, is

    F = N² + ½|Σ zⱼ²|² + 2 Σ Eⱼ |zⱼ|²,
    E = c(−2, −2h, 0, 2+2h) + i s(0, −2−2h, 2, 2h).

This uses the action of σᵢ Z₂ σᵢᵀ on the displayed basis. Adding Z′ cannot improve the minimum of Re F. It adds to the norm square and to the sum of squared two-row minors in det(Z†Z) and leaves the cross term fixed.

For N>0 let v=Σ_{j>0}|zⱼ|²/N. The real part for the two active colours is bounded below by

    [1 + ½ max(1−2v,0)²] N² − 2c [2−3v/2] N.

For 0<v≤1/2, (8/3)[1+½(1−2v)²] − (2−3v/2)² = (2/3)v + (37/12)v² > 0. For v≥1/2 the second square is at most 25/16 < 8/3. Thus the unique minimum modulo the common phase is

    x=|z₀|²=x₀=4c/3,     z₁=z₂=z₃=0,     Z′=0,     F_min=−8c²/3.

The imaginary part of F and its gradient vanish there. Remove the common phase, use x rather than the modulus and put zⱼ=uⱼ+i vⱼ for j=1,2,3 in this frame. The quadratic terms of F−F_min including the spectator rows are

    3(x−x₀)²/2 + Σ [(3x₀+2Eⱼ) uⱼ² + (x₀+2Eⱼ) vⱼ²] + 3x₀ ‖Z′‖².

Indeed Z₂†Z₂=x₀ 1₂/2 at the minimum. Every real part is positive. Hence the exponential rate of the integral, provided its prefactor is nonzero, is

    Λ = (4/3)[1−(2+3h+3h²)δ] − 4i h(1+h) sin(4t).                    (2)

For every δ<1/2 choose h sufficiently small and positive so Re Λ>0.

## A zero of the trace insertion

Use the central-χ Pfaffian from [IKKT §2](IKKT.md), proportional to

    (det D)⁴ m^(4k−4) (T·T)².

Here D is the adjoint Weyl matrix acting on the traceless colours. The saddle has T=0. Write G=Z†Z, so T·T=p²[(Tr G)²−4det G]. On the active rows the bracket is N²−|Σ zⱼ²|². Its quadratic term is 4x₀ Σ vⱼ². The spectator correction to the triplet itself starts at second order and does not change this jet. With Vⱼ=p vⱼ the leading rescaled trace factor for the two tests is therefore (4x₀ Σ Vⱼ²)ⁿ, n=2 or 4 respectively.

The three V precisions divided by c are, with r=s/c,

    B₁ = 4/3 − 4h − 4i(1+h)r,
    B₂ = 4/3 + 4i r,
    B₃ = 4/3 + 4(1+h) + 4i h r.

The normal Gaussian is nonzero. Relative to it the n-th moment of Σ Vⱼ² is

    n! / [(4c)ⁿ (B₁B₂B₃)ⁿ]  ×  Σ_{l₁+l₂+l₃=n} ∏ⱼ binom(2lⱼ,lⱼ) Bⱼ^(n−lⱼ).

The sum is a polynomial of degree 2n in h. Only l₂=n can contribute its leading coefficient, which is binom(2n,n)[−16(1+i r)²]ⁿ ≠ 0. Thus for each fixed t both tests are nonzero for all sufficiently small positive h. There is no claim of uniformity at h=0. A single explicit choice h=1/4 also works for δ<16/47. At this shape the real and imaginary parts of each moment numerator are coprime over the rational polynomials in r, as checked in the script.

## The remaining rows and the integral

At k=2 no perturbation is needed. In the Pauli basis of traceless matrices, the determinant of

    σ₁ ⊗ ad(u σ₃) + σ₃ ⊗ ad(v σ₁) + i1₂ ⊗ ad(w σ₂)

is 256 u²v²w². Hence det D=4h(1+h) exp(2it) p³ in this Weyl frame. A reversal of the fourth Weyl sign leaves the formula unchanged.

For k>2 take A=√p (A⁰+p⁻³ J), using the Hermitian irreducible spin-(k−1)/2 triple and J₄=0. After removing p^(k²−1), det D is a polynomial in p⁻³ of degree 2(k²−1) with nonzero top coefficient. The traceless endomorphisms decompose into spins l=1,…,k−1. On coupling with spin 1/2 the eigenvalues of σ·ad J are l and −l−1, neither zero. Write e≤2(k²−1) for the order of the polynomial at zero, taking e=0 at k=2. The perturbation and m² term change the action by O((1+‖Z‖²)/p).

The 4k−1 real normal coordinates scale by 1/p. The phase integrates to a constant since the full integrand is invariant under the common phase. After that scaling the integrand near the circle, with its constant exponential and powers removed, is bounded by a polynomial times a real decaying Gaussian. In particular the trace bracket has a second-order zero, so the p² multiplying it is absorbed by two normal coordinates. Outside this neighbourhood there is a strict gap on compact sets and quartic growth at infinity. Gaussian integration and the nonzero moments above now show that the fibre is asymptotic to

    nonzero constant × p^(4k²−6k+1−12e) exp(Λ p²).

The factors are p^(2k) from the mixed volume, p^(1−4k) from the normals, p^(4k²−4−12e) from the determinant and p^(4−4k) from the mixed mass. Neither trace factor adds a power. In particular the power is five at k=2.

To obtain positive adjoint measure take disjoint balls of radius p^(−M) around these points at large integer p, M=64k². On them the action changes by O(p^(3/2−M)(1+‖Z‖²)). The Pfaffian has degree L=8k²+4k−4, so its change is bounded by a polynomial in ‖Z‖ times O(p^(L/2−M)). Even allowing p⁵ for the degree-ten insertion below and using the crude whole-polynomial bound for the change of exponential, the error after stripping the common measure factor p^(2k+1−4k) is bounded by

    O(p^(L/2+7−M)) exp(Re Λ p²)

after Gaussian and quartic domination in the scaled normal variables. This is smaller than the leading power with that factor stripped, p^(4k²−4k−12e). The balls lose only a polynomial in p, proving absolute divergence. Compact gauge division does not alter it.

## The projected D⁶F⁴ insertion

The same threshold test applies to the **polynomial itself** in [D371 REDUCTION](../d371/REDUCTION.md). Return to the real definitions before bilinear continuation. Put Sᵢμ=Tr(Wᵢ aμ), U_f=Tr(w†w), A_s=Σ Sᵢμ² and

    P_ij = Σ ε_cdj ηᵢμν S_cμ S_dν,
    F_s = A_s (T·T) − Σ_μ (Σᵢ Tᵢ Sᵢμ)² − Σ_ij Tᵢ P_ij Tⱼ.

Use the antisymmetric η tensors of the source in the same frame. In D371 units the mark (T·T)Y∥ is U_f(T·T)+F_s/(16C). The direction-averaged [D375](../d375/WEIGHT.md) insertion is U_f+(2A_s−tr P)/(48C). The constant rescalings in IKKT preserve the nonzero coefficients of the two summands. The argument below is insensitive to the convention for η because the entire antisymmetric term is subleading in the shape limit. No rotational averaging on the anisotropic contour is assumed. This tests transport of the reduced Euclidean polynomials, without identifying them there with an unprojected physical integrand.

At the k=2 edge, on the face of (1) the extra power is bounded by a constant times L²+L⁴R², after absorbing the polynomial in T with exponential slack. The worst shell now costs L⁵² R⁻¹⁸ exp(−b L⁶/R²), summing to O(R^(−2/3)) in L. Off this face two longitudinal matrix powers are harmless in G49 B1, whose weakest shell exponent is −6 before these powers. Thus absolute transport through t=π/12 includes both marks.

For the divergent side take p to infinity first at fixed h. At the saddle one has

    (W₁,W₂,W₃)/p = (x₀/2) (σ₁,σ₂,−σ₃),
    Tᵢ → −2√x₀ Vᵢ

in the scaled normal coordinates, with the first formula restricted to the active colours. The first column of S/p^(3/2) at this point is (0,0,d x₀ exp(−it)/2). The remaining columns are O(√h) as h tends to zero. Thus only one column is large, and antisymmetry in μ,ν makes every P_ij/p³ bounded. In the successive limits p→∞ then h→0,

    F_s/(p³ d²) → x₀³ exp(−2it) (V₁²+V₂²),
    (2A_s−tr P)/(p³ d²) → x₀² exp(−2it)/2.

These are limits of the normal polynomials. The joined terms with U_f have only one power of p. For the first expression the trace Pfaffian also contributes (4x₀ Σ Vᵢ²)². In the h→0 limit the three Gaussian coefficients cBᵢ, up to the common factor 4c/3, are (1−3i r,1+3i r,4). In this last normalisation direct Gaussian moments give

    ⟨(Σ Vᵢ²)² (V₁²+V₂²)⟩ = −(1053 r⁴ + 4986 r² − 419) / [64 (1+9r²)³].

This is strictly negative for r²>1/3, exactly the δ<1/2 range. The coefficient remains nonzero for sufficiently small positive h by continuity. The second mark uses just the n=2 moment already proved nonzero for sufficiently small h and a nonzero constant at the saddle. The same Gaussian domination and ball estimate apply. Indeed the total degree of either additional mark is at most ten, costing at most p⁵ in the crude error estimate against p³ in the main term. Thus the asymptotic power becomes 4k²−6k+4−12e for either reduced insertion, eight at k=2, with the same exponential (2). This calculation retains the full antisymmetric term. Its suppression here follows from the shape of this particular ray.

## Regulators and scope

Two qualifications about this test are useful.

* A fixed bosonic regulator adding a quadratic in the adjoints and a constant multiple g Tr(w†w) with g≥0 still leaves exponential growth. The adjoint term is O(p) at the central point. The mixed term contributes g p x₀ there and adds g p(x−x₀) in the rescaled radial Gaussian, multiplying its integral by exp(g²/6). All other new normal terms tend to zero there. Gaussian and quartic domination still apply, using a linear exponential allowance in the radial Gaussian. No odd mass has been added.
* For a compact rotation profile t β(R_adj/R), take β smooth, equal to one through 1 and zero past 2, with R_adj the real adjoint radius. There is a fixed positive-width interval of radius ratios in the transition with Re Λ>0 and all the required Gaussian coefficients nonzero. Shrink it so the leading nonvanishing adjoint determinant coefficient is bounded away from zero. This is possible by analyticity in the angle, taking the first coefficient not identically zero there. The estimates are uniform on that subinterval. For any sufficiently large R choose p of order R² so the central point lies inside it. The angular change on a small ball costs O(p^(−M)/R) and hence does not worsen the preceding errors. The radial deformation Jacobian after removing the diagonal unit phases has the form 1+iα with α real by the rank-one determinant identity. Its modulus is at least one. Thus even the transition region by itself cannot be discarded using an absolute bound uniform in R. This leaves signed cancellations possible.

[Exact checks](check_ikkt_two.py) include the endpoint bound, mixed operator, gap, Hessian, trace zero, Gaussian moments, projected mark, adjoint determinant and powers. A [separate test of the full D306 pencil](check_ikkt_pencil.py) compares its central-χ Pfaffian to the reduced expression on ten integral backgrounds each at k=2,3,4 modulo two primes. The conclusion concerns the projected H1 integral only. Choosing a physical contour and proving regulator removal on it remain open.
