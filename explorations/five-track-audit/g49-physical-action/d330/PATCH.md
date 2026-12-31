# D330 finite defect-retaining spectral charts and a collision crossover

31 December 2026; complementary leading-order work on D330, not D315's half-order source matching. The results are exact finite-matrix statements for the actual AMO affine rectangular tachyon profile, not a derivation of its global physical OSFT integration class, BV measure, or heavy kinetic operator. The point is to replace an invalid fixed-rank polar chart by a quantitative local chart that keeps the defect modes, and test that construction on the collision limit that threatens uniformity in D308.

**Source and scope:** Asakawa–Matsuura–Ohta, [Construction of Instantons via Tachyon Condensation, hep-th/0604104v3](https://arxiv.org/pdf/hep-th/0604104), Eq. (4.3) and §4.4 (4.29)–(4.33), use the rectangular profile and identify the small-instanton obstruction to polar diagonalisation. In their example with H=0 and commuting positions the D(-1) pairs are decoupled; the unrotated block is already valid. They also exhibit the non-Abelian finite-size case with polar inverse proportional to 1/sqrt(|x−φ|²+ρ²) and a Gaussian core of width 1/u. The following off-ADHM rank-changing estimates use elementary standard spectral perturbation theory, not a claim of discovery of spectral projectors or a contradiction of AMO. D308 TACHYON-CHART.md proved the finite one-D3 rank obstruction and generic simple defects; D308 NORMAL-FORM.md identified the separate weighted and level-uniform BV estimates. Any proof of a physical charge-one or all-charge amplitude still needs those physical inputs.

## 1. Exact defect-retaining block with fixed complement gap

Let m=2k, Δ(p,x): C^m→C^(m+1), with p=(H,Φ), and T=uΔ. At a reference point z0=(p0,x0) suppose dim ker Δ0=r, so the left nullspace has dimension r+1. Assume there is a nonempty complementary positive singular spectrum and let γ>0 be its smallest singular value. (If the complementary rank q=m−r is zero, retain everything; no elimination theorem is needed.) Let ε=||Δ−Δ0||op<γ/4. The full Hermitian dilation

    D = [[0, Δ†], [Δ, 0]]

has eigenvalues ±σ_j(Δ) and one additional zero. At z0, 2r+1 eigenvalues are zero; the rest lie outside [−γ,γ]. Since ||D−D0||=ε, Weyl's inequality puts the 2r+1 retained eigenvalues in [−ε,ε] and every other eigenvalue at |λ|≥γ−ε. A single Riesz projection on |ζ|=γ/2 is smooth wherever Δ is smooth and stays in this neighbourhood:

    P = (2πi)^(-1) ∮ (ζ−D)^(-1)dζ = diag(P_R,P_L).

The last equality follows because D anticommutes with diag(1_m,−1_(m+1)) and the chosen symmetric spectral cluster is invariant under sign reversal. P_R and P_L are the right/left low-singular spectral projectors, of ranks r and r+1. Exact commutation gives Δ P_R=P_L Δ. In particular, no division by a *retained* singular value appears.

The resolvent norm on the circle is at most 4/γ in the neighbourhood and 2/γ at the reference point. By the resolvent identity,

    ||P−P0|| ≤ 4 ε/γ < 1,       ||∂P|| ≤ 8 ||∂Δ||/γ.

Both hold also for its two diagonal projector blocks. Each projection's direct unitary rotation from its reference projection P0 is

    U(P,P0) = [P P0+(I−P)(I−P0)] [I−(P−P0)^2]^(-1/2).

Multiplication checks that X†X=I−(P−P0)^2 for X=P P0+(I−P)(I−P0), and X intertwines P0 with P. Hence U is smooth and unitary, maps the reference low and high subspaces to the current ones, and requires no singular-vector choices inside a degenerate low or high cluster. Applying the rotations U_R and U_L and ordering the bases by low/high yields the *exact* orthogonal block decomposition

    U_L† Δ U_R = [[ S, 0 ], [ 0, A ]],

where S is complex (r+1)×r and A is square q×q. At a simple defect r=1, S retains precisely a column mapping C to C², not a scalar radial coordinate. At z0 S=0, and its first derivative in a fixed reference frame is

    dS(z0) = P_L0 (dΔ(z0)) P_R0   (restricted to their images).

Both moving-frame derivative terms vanish: Δ0 P_R0=0 and P_L0 Δ0=0. Thus the simple-defect Jacobian is the actual cokernel projection of the derivative, not the norm of the unprojected derivative. The eliminated complement obeys

    σ_min(A) ≥ γ−ε,    σ_max(S) ≤ ε.

More generally each ordered singular value of A differs from its reference value by at most ε. Consequently

    (1−ε/γ)^(2q) ≤ det(A†A)/det(A0†A0) ≤ (1+ε/γ)^(2q).

For example, **if** a finite-dimensional positive complex Gaussian is genuinely controlled by A†A, its normalised determinant-inverse factor lies between the inverse of these bounds; a real Gaussian square-root factor has the corresponding q powers. These statements are about A†A only, not a string-field kinetic Hessian or a BV superdeterminant. No level-uniform determinant bound follows merely because an individual gap is bounded.

For the algebraic tachyon T=uΔ, its scaled heat trace splits exactly by this chart:

    tr exp(−a T†T) = tr exp(−a u² S†S) + tr exp(−a u² A†A).

The latter is ≤ q exp(−a u²(γ−ε)²) on this neighbourhood. Thus a fixed complement can be dropped in this specific heat trace on a compact neighbourhood; this estimate does not establish uniform suppression of fields with prefactors or of other OSFT modes.

### Compatible overlapping frames and gauge action

On an overlap using the same spectral partition, the right and left moving frames differ by block-diagonal unitaries, because both sets span the same low/high bundles. The S and A blocks transform by left and right unitaries in the corresponding bundles; their singular spectra, determinant moduli and heat traces agree exactly. If two threshold choices enclose different clusters, the common refinement must retain the union of low clusters; one may move a block from retained to eliminated only where a new positive gap is established. In particular a change in nullity cannot be hidden by a singular coordinate rotation. The local matrices are sections of bundle homomorphisms, not global CP component coordinates.

A coefficient gauge G∈U(k) acts by Φ→GΦG†, H→H(G†⊗1₂). Then Δ→diag(1,G⊗1₂) Δ (G†⊗1₂). The two spectral projectors conjugate by the respective unitaries; hence the block decomposition is equivariant even when the stabiliser changes. Gauge quotient can therefore be handled on the prequotient with the gauge-invariant heat trace or via local equivariant bundle charts, not by declaring all low eigenvectors independent physical fields. A true gauge-fixed BV change of variables must supply the Faddeev–Popov/ghost measure, residual quotient, possible orientation phase, and external sources. The finite unitary conjugations preserve the usual complex Euclidean metric of the matrix entries at a fixed frame, but their dependence on p and x means they do not supply a measure-preserving coordinate transformation on field space.

## 2. Collision obstructs fixed 1→2 chart even with a free gauge action

Consider k=2, Φ_0=diag(−d/2,+d/2), Φ_i=0 for i=1,2,3, and H=(h,0,0,h), h>0, in the AMO σ_0=1₂, σ_i=−iτ_i convention. The profile is off the ADHM constraints, as allowed in the D308 argument. Write t_±=|x∓d e_0/2|². With the two dark spinor columns singled out, Δ†Δ is a direct sum of scalar entries t_−, t_+, and

    B = [[t_−+h²,h²],[h²,t_++h²]].

The exact last two eigenvalues are

    λ_± = (t_−+t_+)/2 + h² ± sqrt(h⁴+d² x_0²).

At either distinct centre, the spectrum is

    0, d², (d²+2h²−sqrt(d⁴+4h⁴))/2,
             (d²+2h²+sqrt(d⁴+4h⁴))/2.

Thus the complement singular-value gap of a simple r=1 block at a centre shrinks as d/sqrt(2), even though the centre itself remains simple for any d>0. At d=0 and x=0, Δ has rank one, so the required retained block has r=3 right and r+1=4 left dimensions, not two separate 1→2 blocks. The coefficient stabiliser at this collision is trivial: the two spinor-component rows of H span C² in the site index, so G fixing H must be the identity even when every Φ is scalar. This rules out explaining the extra retained low column merely by a residual gauge stabiliser. For general m_c sites coinciding at x0 with commuting Φ, the corresponding lower blocks vanish and all noncoincident lower blocks are invertible. The kernel dimension of Δ is 2m_c−1 if H restricted to the colliding cluster is nonzero, and 2m_c if that row is zero. Topological point-defect count does not determine how many singular columns to keep in a collision patch.

### Exact simultaneous separation/infinite-slope heat limit

For a>0 define I(u,d)=u⁴ ∫_{R⁴} tr exp(−a u² Δ_d†Δ_d) d⁴x. We can compute the complete critical crossover d=c/u, c≥0. The dark scalar eigenvalues each give a four-dimensional Gaussian integral π²/a², independent of d. With x=y/u,

    u² λ_−(y/u) = |y|²+c²/4 −
        (c² y_0²/u²)/(sqrt(h⁴+c² y_0²/u⁴)+h²) → |y|²+c²/4,
    u² λ_+(y/u) ≥ |y|²+c²/4+2h²u².

For c fixed, the bound λ_− ≥ (1−d²/(2h²))|x|²+d²/4 follows from sqrt(h⁴+z)−h²≤z/(2h²). For d≤h this gives an integrable scaled Gaussian majorant independent of u. DCT then establishes

    lim_(u→∞, ud→c) I(u,d) = (π²/a²)[2+exp(−a c²/4)].

If d→0 but ud→∞, the same uniform inequality bounds the λ_- term by a constant times exp(−a u² d²/4)→0; λ+ is exponentially small. Thus the critical integral ranges continuously between three and two Gaussian core units. In particular taking fixed sufficiently small d>0 before u→∞ gives 2π²/a², whereas taking exact coincidence first gives 3π²/a². This is a genuine noncommuting limit in the **finite AMO heat trace**, with no model invented beyond its commuting coefficient subfamily. It does not determine a physical quantum coefficient. Neither the extra light dimension nor its positive heat core asserts an extra instanton thimble or violates conserved RR charge; that would require the actual graded source/determinant and measure.

For any finite cluster with site offsets c_j/u and a fixed nonzero H on it, the scaled Δ†Δ at x=y/u is diag(|y−c_j|² 1₂)+u² H†H. The heavy eigenvalue diverges, and the remaining ordered eigenvalues converge to those of the compression of diag(|y−c_j|² 1₂) to ker H (standard finite-dimensional Schur complement at fixed y). Its heat trace is the correct candidate local light-block integrand on this family. A Gaussian majorant follows since all eigenvalues are ≥min_j|y−c_j|², using PSD addition. Hence the heat-core limit is the integral of this compressed matrix heat trace (rank 2m_c−1), not the arithmetic sum of m_c isolated independent cores unless edges are separately controlled. No uniform formula in noncommuting Φ or in actual OSFT is asserted.


## 3. Collision changes the smooth kernel-line Chern density

For m_c≥1 coincident commuting sites at x=0 with nonzero H (and no noncoincident blocks in this formula), write q=x·σ=rQ(n), n=x/r, Q(n)∈SU(2), w=H†/||H||∈C^(m_c)⊗C². The exactly retained kernel-coordinate subspace of the right columns at the centre is ker H, of dimension 2m_c−1. At x≠0 its map by the lower block is −diag(q,...,q)|ker H. The full left null unit vector in the canonical real-top-component gauge is

    V=(r ; ||H||(I_(m_c)⊗Q) w)/sqrt(r²+||H||²).

This directly solves Δ†V=0. Let the reduced spin density be ρ=Tr_site(ww†)=(I+b·τ)/2 with real Bloch vector b∈R³ and |b|≤1. With Q†dQ=σ_i ω_i, σ_i=−iτ_i, the real Berry one-form a=iV†dV and curvature f=da satisfy

    a = β b_i ω_i,         β=||H||²/(r²+||H||²),
    dω_k = − ε_ijk ω_i∧ω_j.

There is no radial component of a; the derivative of the real normalisation and that of the lower radial factor cancel. On S³ the finite product ∑ b_i b_k ω_i∧dω_k=−2|b|² ω_1∧ω_2∧ω_3 and the latter unit sphere volume is 2π² with the D308 orientation. Thus

    ∫_(S³_r) a∧da = −4π² β² |b|².

This is an Abelian Chern–Simons flux of magnitude β²|b|² in 1/(4π²) Hopf normalisation. In the degree-four Chern character convention ch₂(V)=f∧f/(8π²), the shell value is −β²|b|²/2. Stokes on a compact annulus, followed by outer radius→∞ (β→0) and inner radius→0 (β→1), gives the exact smooth-region integrated Chern character

    ∫_(R⁴\{0}) ch₂(V) = |b|²/2.

For H=(h,0,0,h), w=(|1,↑>+|2,↓>)/sqrt(2), the reduced spin density is I/2, so b=0 and the smooth kernel-line curvature vanishes identically. For H=(h,0,h,0), w is a product spin vector and |b|=1, hence the smooth-region integral is 1/2. Different H produce continuously variable bulk values between these endpoints by varying the squared coefficients of |1,↑>,|2,↓>. All these are off-ADHM finite rectangular profiles. They do not have an everywhere-defined smooth line across the collision. The noninteger integral thus does not contradict integral K-theory charge.

### Independent relation at generic simple defects

On a simple-defect patch use the spectral chart of §1. The retained column is s(y)∈C² with s(0)=0 and invertible real linear derivative, so n↦s(rn)/|s(rn)| on the small sphere is smooth with a C¹ limit as r→0. With W_low=s/|s| and V_low=(conj(W_low,2),−conj(W_low,1)), the 2×2 frame is in SU(2). The degree of the canonical V_low sphere map, in standard complex orientation (Re z₁,Im z₁,Re z₂,Im z₂), equals the D308 polar-frame winding ν. To check the sign and factor, take the generator Q=n·σ. Its first column in complex coordinates is (n₀−i n₃, n₂−i n₁), of orientation degree −1; the winding integral tr((Q†dQ)^3)/(24π²) is likewise −1, while the canonical Berry CS integral is −4π². Hence in general the canonical unit-column Berry flux is 4π²ν, for this orientation. Moving-frame corrections to the Berry connection in §1 have pullback O(r) with tangential derivatives O(r) on the unit sphere, since U_L is smooth and the simple normalized column has bounded tangential derivatives. They do not change the limiting flux. Thus each simple defect contributes boundary flux 4π²ν_j even when the derivative of s is anisotropic. The complement frame extends across the ball, so ν_j is also its winding in the full polar frame. Equivalently the Berry form on the local blown-up cylinder (r,n) extends smoothly to r=0, making its curvature integral there integrable.

At infinity take the real-top-component kernel gauge from D308, V=(1,−(B†)^(-1)H†)/norm, where B is the square lower block. For x=Rn, B^(-1)=O(R^-1) and its unit-sphere derivatives are O(R^-1); a and its tangential derivatives are O(R^-2). The outer CS flux therefore tends to zero. This gauge, and the other local gauges on small spheres, do not affect closed-sphere CS integrals because the corresponding U(1) phases lift to real phases on simply connected S³. The punctured region admits a line frame globally (H²=0). Stokes with the inner spherical boundaries oriented outward from the defects, then subtracted from the outer boundary, and the D308 winding sum Σν_j=−k, yield

    ∫_(R⁴ minus simple defects) ch₂(V) = −Σν_j/2 = k/2

for generic simple finite profiles. In particular the separated k=2 example with H=(h,0,0,h) has smooth-region ch₂ integral 1, while the coincident profile has 0. The kernel-line curvature convergence is nonuniform as d→0. This is separate from the positive matrix heat-core crossover computed in §2. The smooth line integral depends on whether limits are taken through generic simple defects or at a degenerate coalesced rank-changing profile. It is not a claim of varying total D(-1) charge. Matching the defect contributions in the full RR superconnection remains the appropriate mechanism (independent RR agent deriving that comparison).

The companion script checks 1) an independent derivative computation from Pauli matrices and explicit V on arbitrary x, 2) the independent identity for f=d(iV†dV), 3) radial integration for a selection of entanglement polarisations and 4) the product/entangled endpoints. The exact formula and differential geometry determine the result; code is only a reproducibility check. The RR agent independently confirmed the CS sign/factor: in anti-Hermitian connection A=V†dV, real a=iA, so ∫ A∧dA=+4π²β²|b|² and ch₂=−dA∧dA/(8π²).

## 4. Verification and decision

The companion check_d330_patch.py constructs the rectangular matrices independently, tests the analytic spectrum at arbitrary off-axis x, computes smooth spectral blocks using independent numerical eigenprojection plus direct rotations on small random Hermitian coefficient perturbations, checks determinant ratio bounds, verifies the free gauge action using an explicit coefficient-row test, and integrates the collision heat trace via its radial three-direction Gaussian reduction and independent one-dimensional quadrature. Numerical tests support, but are not the proof of, the algebraic spectral/deformation and DCT conclusions.

**Proved finite-dimensional:** exact smooth low/high spectral chart with quantitative local projector and complement gap bounds; compatible frame and gauge behaviour before the BV quotient; explicit free-coefficient-gauge collision with additional required retained block dimension; exact two-site crossover of positive heat core; and continuous bulk kernel-line CS partition at coalescence versus k/2 in the generic simple-defect region. These are applications of standard finite perturbation ideas to the particular D308 obstruction, not a novelty or specialist-validation claim.

**Physical input still required:** identify the retained CP block in actual gauge-fixed OSFT tangent/BV fields, including odd partners and any extra gap-closing fields at coinciding sites; prove the true heavy propagator and Gaussian superdeterminant follow comparable uniform bounds on collision patches; construct transition with the physical real integration class, correct orientation and source measure. A finite heat trace on the CP tachyon does not transfer those conclusions to OSFT. The collision crossover shows why patching simple-defect charts without a cluster-scale retained block cannot establish the uniform estimates D308 required.
