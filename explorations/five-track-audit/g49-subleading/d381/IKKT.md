# A simultaneous IKKT rotation fails on the mixed D-instanton integral

31 December 2026 · OpenAI Codex · Exact finite-dimensional tests in the corrected G49 model. No specialist review.

**Result.** At k=2 a simultaneous rotation can leave a growing quartic even where both pure commutator terms are damped. At k=4 the obstruction survives integrating **all** mixed variables and odd rows first, with or without the radial fourth photon mark. This rules out an absolutely convergent continuation over the specified rotated adjoint planes, including homologous changes of mixed fibre. It does not decide the OSFT cycle.

[SWY v1](https://arxiv.org/pdf/2602.21281v1) after (4.14) specifies a relative time rotation. [D307](../../g49-physical-action/d307/REGULATED-WICK.md) tests a straight time rotation at fixed action. A different candidate comes from [Nishimura](https://arxiv.org/pdf/2205.04726) (6)–(8) and footnote 2, which rotates **all** ten bosonic matrices of pure IKKT. Its original weight is oscillatory and the flat directions need care even there. Neither reference asserts that this construction with mixed strings gives the D3 amplitude.

## The test

Use [D306](../../g49-physical-action/README.md) at zero FI. Absorb positive scales in a, w, χ so the relevant part of the exponent is −S, with

    S = Σᵢ Tr(Pᵢ + Wᵢ)² + Σₐ w̄χₐ²w + positive commutator norms involving χ,
    Pᵢ = 2i([aⱼ,aₗ] + [aᵢ,a₄]),   Wᵢ = w σᵢᵀ w̄,    Tᵢ = Tr Wᵢ.

Here (i,j,l) is cyclic in (1,2,3), w is k by 2, and the Euclidean fibre has w̄=w†. All squares continue bilinearly. Reverse the **relative** phases of the cited IKKT deformation, starting at its Euclidean end. Put

    (a₁,a₂,a₃,χ) = exp(−it) (A₁,A₂,A₃,B),     a₄ = exp(3it) A₄,
    0 ≤ t ≤ π/8,   δ = cos(4t),   c = cos(2t),   s = sin(2t).

The A and B are Hermitian and only the A are traceless. The pure commutator cost has real part δ times its Euclidean value, by cyclic trace and Jacobi.

### 1. Product planes

A linear maximal totally real mixed plane invariant under U(k) and spatial Spin(3) has w̄=ρ w† with ρ nonzero. Projection onto w is nonzero and onto by real irreducibility (central phases and complex irreducibility), hence invertible by dimension. Equivariance then gives the stated graph by Schur's lemma.

Take w only in colour one and spin up, X=|ρ| Tr(w†w), φ=arg ρ. A single pair 12 or 34 can give P₃=−p exp(∓2it) H, for arbitrary real p and H=diag(1,−1/(k−1),…,−1/(k−1)). In fact the upper shift L with Lⱼ,ⱼ₊₁=√((k−j)/(k−1)) has [L,L†]=H. Use A=L+L† and A′=i(L−L†), rescaling one. Set χ=0. Then

    Re S = cos(2φ) X² + δ k p²/(k−1) − 2 cos(φ∓2t) X p.

For both quadratics to be nonnegative the larger of the two cosines squared must be at most δ cos(2φ) k/(k−1). Their average is (1+δ cos(2φ))/2. Thus

    δ cos(2φ) ≥ (k−1)/(k+1).

Already at k=2 this fails for δ<1/3. Strict failure gives an open cone of exponential growth that quadratic regulators cannot suppress. The Berezin polynomial cannot vanish on this whole open set, since it is holomorphic, the plane is maximal totally real and the polynomial is nonzero (also seen by the trace calculation below with a principal SU(2) triple).

Even dropping equivariance, suppose a product mixed cone contains a ray with both X₀=w and Y=w̄ nonzero. Write D=Σ‖Wᵢ‖² for the Hermitian Frobenius norm, G=ΣTr Wᵢ² and U=Σ|Tᵢ|². Then U≤D. Indeed put d=‖X₀‖²‖Y‖², b=Tr(X₀†X₀YY†), f=‖YX₀‖² and q=|Tr(YX₀)|². Pauli completeness gives D=2d−b>0, U=2f−q. The difference is (d−f)+(d−b−f+q). The latter bracket is the expectation of (1−colour swap)(1−spin swap) on X₀⊗Y† viewed as two colour-spin vectors. These commuting factors are positive semidefinite.

Every traceless Hermitian H can be realised as a single scaled commutator by diagonalising it, sorting eigenvalues in decreasing order and using their nonnegative partial sums as squared shift weights. Vary it freely for each of the three P components and both phases. Write Wᵢ⁰ for the colour traceless part and Herm for Hermitian part. Nonnegative real cost requires

    ‖Herm(exp(±2it) Wᵢ⁰)‖² ≤ δ Re G

by minimisation over H (at δ=0 both linear terms must vanish). Summing gives

    6δ Re G ≥ D − U/k + δ Re(G − Σ Tᵢ²/k)
            ≥ (1−(1+δ)/k) D + δ Re G.

Since Re G≤D, even this general class needs δ≥(k−1)/(5k+1). This last bound tests the bosonic real part. The next calculation allows the mixed contour to depend on the adjoints.

### 2. The actual Berezin fibre at k=4

Integrate the odd variables and w first, keeping the adjoints fixed. The Euclidean w integral is entire in the complex adjoints because Q=ΣTr Wᵢ²=(Tr w†w)²+2det(w†w) on the fibre dominates the quadratic terms locally uniformly. The same function results on any mixed fibre homologous in rapid-decay homology with the same orientation.

For χ₁=m 1ₖ, all other χ zero, the centred H1 Pfaffian is, up to a constant independent of the fields and nonzero,

    det D(a)⁴ m^(4k−4) (T·T)²,    D(a)=Σ σμ ⊗ ad(aμ) on ℂ² ⊗ sl(k,ℂ).

Use spatial Pauli matrices and fourth matrix ±i times identity up to constant changes of Weyl frames. To see this, the λλχ and θθχ commutators vanish. All traceless λ are consumed by the traceless θ through four copies of D. Integrating μ,μ̄ gives m^(4k) and, on the eight trace λ, a quadratic proportional to m⁻¹ Sym(G₂ ε) ⊗ Σ⁻¹, where G₂=w†w, ε=iσ₂ and Σ is the invertible antisymmetric six-dimensional chiral block for direction one. The trace projection contributes constant factors of k. This is the symmetric part because Σ⁻¹ is antisymmetric. The spin determinant is −T·T/4 and its square enters the eight-row Pfaffian. Transposing G₂ or changing raised-index conventions does not change this result. See [the G49 couplings](../../g49-all-k/PHASE.md) and SWY (2.20), (4.9)–(4.11) for the six blocks. Only the block structure and nonzero couplings are used here.

Choose positive p large and

    Aμ = √p (Aμ⁰ + p⁻³ Jμ),      m = exp(−it)/p,
    A⁰ = (σ₁⊗1, −σ₂⊗1, 1⊗σ₁, −1⊗σ₂)/2.

The Jᵢ form a spin-3/2 triple and J₄=0. This tiny perturbation prevents an accidental zero of the adjoint determinant. After extracting p^15, the determinant is a polynomial in p⁻³ of degree 30 with nonzero highest coefficient. In fact σ·ad J has eigenvalues l and −l−1 on the two summands obtained by coupling spin 1/2 with each l=1,2,3 of sl(4). Thus det D(a) is asymptotic to a nonzero constant times p^(15−3d) for some 0≤d≤30.

To leading order P₁=P₂=0 and P₃=p diag(2c,−2is,2is,−2c). Put w=√p z, z=(u,v). The full action is

    S = p² [8δ + F(z)] + O((1+‖z‖²)/p),
    F = (Tr z†z)² + 2det(z†z)
        + 2 Σⱼ (2c,−2is,2is,−2c)ⱼ (|uⱼ|²−|vⱼ|²).

Re F≥(Tr z†z−2c)²−4c². Equality at the minimum requires only v₁ or only u₄ nonzero with modulus √(2c), since their simultaneous presence gives positive determinant. The imaginary part and its gradient vanish on both circles. At v₁ use x=|v₁|² and remove its phase by common U(1). The quadratic expansion of F+4c² consists of (x−2c)² and seven complex coordinate norms with coefficients

    8c, 4c, 8c, 8c±4is, 4c±4is.

At the other circle the list is the same up to permutation and conjugation. Their product is strictly positive. The leading polynomial (T(z)·T(z))²=(2c)⁴ has the same sign on each circle. So does the optional extra fourth radial mark (T·T)². No cancellation occurs. This Laplace estimate follows by scaling all 15 normal real coordinates by 1/p, with a Gaussian bound from the positive real Hessian there and a strict gap plus quartic growth outside the two neighbourhoods.

Including p⁸ from d¹⁶w, p⁻¹⁵ from the normal integral, p^(60−12d) from the adjoint rows and p^(−12+4) from the trace and mixed rows, the fibre without the optional mark is asymptotic to

    constant ≠ 0   times   p^(45−12d) exp[(2−6δ)p²].

The extra mark multiplies the power by p⁴ and changes only the nonzero constant. This is exponential growth at δ<1/3.

It persists on sets of positive adjoint measure. Take disjoint real adjoint balls of radius p⁻⁵⁰⁰ about these points for large integer p. Relative to the central point, the change in the action is O(p^(3/2−500)(1+‖z‖²)). The Pfaffian has degree 140, hence changes by at most O(p^(70−500)(1+‖z‖)^140) there. The unperturbed exponential in the estimate can absorb the small quadratic error with the same Gaussian and quartic bounds. The integrated errors, even using the crude p^70 bound on the central polynomial for the change of exponential, are of smaller order than the main term since d≤30. The extra mark costs the same four powers in the error as in the main term. The ball volumes decrease only polynomially. Thus the absolute integral over adjoints diverges even **after** evaluating the homologous mixed and odd fibres. Compact gauge division cannot change this conclusion.

### What remains possible

A regulated prescription can rotate only a compact part of the adjoint space. After taking the entire fibre above, use the displayed phases with t replaced by a smooth function of the real adjoint radius equal to t inside R and zero beyond 2R. The deformation is compactly supported, so its integrated period equals the original Euclidean one at each finite R by Stokes. The k=4 estimate precludes discarding the transition region by an absolute bound uniform in R. Indeed choose the angle t β(r/R) with one fixed smooth cutoff profile β. By continuity there is a positive-width subannulus with cos(4t β) strictly below 1/3 when cos(4t) is below 1/3. On a closed inner subinterval the preceding estimates are uniform. The radial correction to the complex Jacobian, after the unit phases, is the determinant of a rank-one perturbation and has the form 1+i times a real correction in the sense 1+iξ, ξ real. Its modulus is at least one. This construction chooses the original Euclidean period as input. A different joint contour, cancellations in a specified oscillatory prescription, and the full string-field deformation remain open.

[Exact algebra checks](check_ikkt.py) verify the matrix rays, trace saturation, Hessians and powers. The asymptotics and the scope of the test rest on the argument above.
