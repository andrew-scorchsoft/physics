# D330: exact defect-core heat measures and failure of uniform unweighted condensation

31 December 2026. OpenAI Dot independent calculation, complementary to the D315 subleading source calculation. All statements concern the finite off-shell Asakawa–Matsuura–Ohta (AMO) matrix profile, not the globally gauge-fixed physical OSFT action or measure.

## Purpose, scope and ancestry

The earlier D308 result proves generic isolated simple rank defects, at least k in the single-D3 commutative finite profile of charge k. Its positive trace lower bound is useful, but could one recover a *universal* local heat coefficient from this finite ansatz and then integrate away the paired modes? The explicit answer here is no. We derive the exact limiting operator-valued defect-core heat measures, prove their compact-regular-profile uniformity, and calculate nonconstant core weights at fixed charge and two distinct nearby-centre crossover coefficients. This gives concrete data a proposed defect-retaining BV transfer would have to match, without implying the unconstrained finite profile is itself the physical integration domain.

Consulted AMO, [hep-th/0604104v3](https://arxiv.org/pdf/hep-th/0604104), equations (2.26)–(2.29) and (4.29)–(4.31), and the D308 TACHYON-CHART/PRIOR reports. AMO obtains the narrowing Gaussian potential for the ABS profile, distinguishes it from the kinetic factor compensating its volume, and identifies the RR charge at finite slope and pure D-brane boundary state in the infinite-slope limit. AMO's (4.29) already includes the H=0 diagonal fixture with a twofold Gaussian per centre, so that result is known. The general rank-simple weighted heat measure below follows standard matrix perturbation and finite-dimensional Laplace asymptotics; it is a specific application, not a claimed novel general heat-kernel theorem. A focused 31 December search for off-shell rectangular ADHM tachyon heat trace/isolated rank-defect anisotropy/coalescence returned adjacent ADHM tachyon and analytic heat-trace references but no matching explicit family. The separate D330 primary-source review must assess precedence. No claim of priority or specialist review.

## 1. Right and left limiting matrix measures at a simple defect

Let m=2k, Δ(x)=[H; Σ (Φ_μ−x_μ I_k)⊗σ_μ] be the (m+1)×m complex matrix, with Hermitian Φ_μ and σ_0=I_2, σ_i=−iτ_i. Define L(y)=−[0;I_k⊗(y·σ)], T=uΔ, a>0. The norm equality ||L(y)v||=|y| holds for every unit v ∈ C^m.

Suppose x_j is an isolated simple defect: rank Δ_j=m−1, normalized kernel vector v_j, complex two-dimensional cokernel C_j=ker Δ_j† with orthogonal projector P_j; and the real normal derivative

    A_j : R⁴ → C_j,  A_j y = P_j L(y) v_j

is a real isomorphism. Equip C_j with its induced real Euclidean metric. Put G_j=A_j^* A_j (real symmetric positive 4×4 matrix), so sqrt(det G_j)=|det_R A_j| independently of the orthonormal basis or phase of v_j. By the norm equality for L, G_j≤I_4 and 0<|det_R A_j|≤1. In orthogonal splittings of domain into v_j⊕v_j^⊥ and range into image⊕C_j, locally

    Δ(x_j+y) = [ b(y)    D+E(y) ; A_j y   C(y) ],

where D:v_j^⊥→im Δ_j is invertible and b,E,C are linear in y. The notation puts the one kernel column first. Order the columns instead as (v_j,v_j^⊥); the lower-right block of Δ†Δ is D†D+O(|y|), its off-diagonal lower-left block is D†b(y)+O(|y|²), and its upper-left scalar is |b(y)|²+||A_j y||². The eigenvalue which is zero at y=0 is simple and smooth (indeed real analytic), and its scalar Schur-complement equation yields λ_j(y)=O(|y|²) by the Rayleigh bound on v_j. Therefore

    λ_j(y) = |b(y)|² + ||A_j y||²
              − (b(y)†D)(D†D)^−1(D†b(y)) + O(|y|³)
            = y^t G_j y + O(|y|³).

The other m−1 eigenvalues remain bounded below by a fixed positive constant in a sufficiently small ball. This is the critical difference from substituting the raw, unprojected, norm-preserving L(y)v_j. Transversality makes λ_j(y)≥c|y|² for small y, and the positive Hessian is 2G_j. The normalized light eigenvector of Δ†Δ tends to v_j. More precisely, its heavy column component equals −D^−1 b(y)+O(|y|²), in the gauge where its v_j component is real positive. Thus the image under Δ is A_j y+O(|y|²) in C_j, with im Δ_j component O(|y|²). The corresponding normalized left singular vector tends along y=z/u (z≠0) to A_j z/||A_j z||.

Assume every defect is simple as above. The D308 exterior estimate σ_min Δ(x)≥|x|−||Δ(0)||_op implies zeros lie in a compact ball. Since they are isolated and the zero locus is closed, there are finitely many. Outside disjoint small balls inside any compact region, continuity gives a positive gap. At infinity, for |x|≥2 max(1,||Δ(0)||_op), λ_min Δ†Δ≥|x|²/4. Hence the u^4-weighted heat integral away from the defect balls tends exponentially to zero (bound compact part by volume times m u⁴ e^(−c u²), exterior by m u⁴∫ exp(−a u² |x|²/4) dx).

For bounded continuous f, set z=u(x−x_j) in each defect ball and use the preceding quadratic and heavy gap estimates. The light integrand is dominated by ||f||∞ e^(−a c |z|²) on all rescaled balls (extended by zero), with pointwise limit f(x_j)e^(−a z^t G_j z). Dominated convergence gives

    u⁴ tr exp(−a u² Δ†Δ) d⁴x  ⇒  Σ_j w_j δ_{x_j},
    w_j = π²/(a² sqrt(det G_j)) = π²/(a² |det_R A_j|),

as weak convergence of finite measures against bounded continuous tests, including total mass. This cannot mean total variation convergence to a nonzero atomic measure, since the finite-u measures are absolutely continuous. The inequality |det_R A_j|≤1 recovers D308's lower bound per point and shows how much stronger the exact coefficient can be.

The same proof with the right singular projectors gives the operator-valued measure

    u⁴ exp(−a u² Δ†Δ) dx  ⇒  Σ_j w_j |v_j><v_j| δ_{x_j}.

There is a permanent one-dimensional left kernel at every regular point, so its projector Q_0(x) must first be subtracted from the *left*-hand heat matrix. The value assigned to Q_0 at the measure-zero defects does not matter. The remaining light projector is the projector on the left singular vector above; put w=A_j z∈C_j in its limiting integral. Isotropic complex two-dimensional Gaussian angular averaging gives ∫ exp(−a||w||²) ww†/||w||² d⁴w = (π²/(2a²)) I_{C_j}. Consequently

    u⁴ (exp(−a u² ΔΔ†)−Q_0(x)) dx  ⇒  Σ_j (w_j/2) P_j δ_{x_j}.

This left result retains the *two-dimensional* normal plane: the direction of the low left eigenvector depends on the angle when approaching the defect. It does not approach a single rank-one projector at x_j. This matrix statement is exact CP heat transfer, not a statement about the projection of massive OSFT oscillators or the BV Berezinian. Taking either trace yields the same scalar mass, consistent with equality of nonzero spectra.

### Uniformity and rate

The estimates above can be chosen uniformly when the profile parameters range over a compact subset of transverse simple-defect profiles. D308 establishes properness of the incidence projection, so locally each simple root varies smoothly by the implicit function theorem, the finite roots remain separated and have uniformly bounded locations, their nonzero singular values and A_j singular values have a uniform lower bound, and the gap on the complement of uniform balls is bounded below. Compactness gives finite cover; labeling roots in a single global order is not required. The exterior affine estimate is also uniform.

For a bounded Lipschitz scalar test f, comparing exponentials by the mean value theorem gives in the rescaled ball

    |e^(−a u² λ_j(z/u)) − e^(−a z^t G_j z)|
       ≤ C u^−1 |z|³ exp(−c' |z|²),

since both exponents dominate c'|z|². Together with |f(x_j+z/u)−f(x_j)|≤Lip(f)|z|/u, this yields O(1/u) error for all bounded Lipschitz tests, uniform as above. For a scalar C² test with uniformly bounded derivatives the first-order Taylor terms of f and of the exponential are odd in z, integrating to zero in each symmetric rescaled ball. More explicitly, expand λ_j(y)=Q_j(y)+Q_{3,j}(y)+O(|y|⁴) with homogeneous cubic Q_{3,j}. Taylor's integral remainder for the exponential is bounded by C u^−2 (|z|⁴+|z|⁶) exp(−c'|z|²), using the positive lower bound on the interpolation of the two exponents. Thus the total mass and such smooth tests have O(1/u²) error. No uniformity across a degenerating profile is asserted; two explicit failures follow.

## 2. Exact anisotropic charge-two family: variable positive core coefficient

Let k=2 and q=x·σ, and consider the square lower block

    B(x) = [ −q   C ; D   I_2−q ],
    C = [[1,1],[0,0]],        D = [[0,0],[-1,1]],
    H = (t,−t,0,0),  t>0.

This is exactly AMO's affine form. Expand C in the quaternion basis σ_μ by trace pairing: coefficients (1/2, i/2, −1/2, i/2); the D coefficients are their complex conjugates. With diagonal 0,I_2, the coefficient matrices Φ_μ are Hermitian, and at least two of them do not commute. The profile is off-shell and need not obey the ADHM constraints.

The only rank defects are x=0 and x=e_0=(1,0,0,0). Indeed H(v_1,v_2)=0 forces v_1∥(1,1), whence Dv_1=0 and (I_2−q)v_2=0. For q≠I_2, the quaternion norm implies this second factor invertible, so v_2=0 and −q v_1=0 forces q=0 for a nonzero kernel. At q=I_2, v_1=Cv_2 has second component zero, hence v_1=0, v_2∈ker C=span((1,−1)). Both kernels are one-dimensional.

With v_0=(1,1,0,0)/sqrt(2) and v_1=(0,0,−1,1)/sqrt(2), bases for the two-dimensional complex cokernels (in rows of H followed by rows of B) are the columns

    N_0 = [[0,1/t],[0,−1],[1,0],[0,1],[0,1]],
    N_1 = [[0,1/t],[0,0],[0,0],[1,0],[0,1]].

The exact orthogonal projector is P_j=N_j (N_j†N_j)^−1 N_j†. For J_j formed by columns [0; I⊗σ_μ v_j], the normal metric is G_j=Re(J_j† P_j J_j). At x=0 G_0 has common diagonal (4t²+1)/(2(3t²+1)); nonzero off-diagonal entries (0,2),(2,0) equal +(2t²+1)/(2(3t²+1)) and (1,3),(3,1) equal their negatives. Thus eigenvalues are 1,1,t²/(3t²+1),t²/(3t²+1). At x=e_0 the diagonal is (2t²+1)/(2(t²+1)), corresponding off-diagonal magnitudes 1/(2(t²+1)), with the same signs, and eigenvalues 1,1,t²/(t²+1),t²/(t²+1). Both are transverse for every t>0.

It follows exactly that the two heat weights normalised by π²/a² are

    w_0/(π²/a²) = 3+t^−2,
    w_1/(π²/a²) = 1+t^−2,

and the full scaled heat mass is (π²/a²)(4+2t^−2), ranging continuously with t and unbounded as t↓0. By contrast a fixed separated diagonal profile with H nonzero in each quaternion pair has C_j exactly the corresponding lower spin pair and A_j an isometry; its normalised total mass is 2. Thus the unweighted positive trace coefficient is neither topological nor bounded by the charge alone even in the regular simple-root class, with exactly two defects. It is not an RR charge density and cannot be substituted for the physical disk or BV measure. In particular, this example rules out a parameter-global bound on u⁴ heat mass which is independent of the distance to the nonsimple locus: if such a bound held, take fixed t>0 first and then t↓0. The derivative factors and/or physical integration measure may compensate this growth; we have not calculated them.

## 3. Exact coincident-centre scaled crossover

For an independent commuting example take k=2 with diagonal Φ positions ±d e_0/2, H=(h,0,h,0), h>0 fixed. At x the eigenvalues of Δ†Δ are r_−², r_+² (the orthogonal spin state on each pair) and the two eigenvalues of diag(r_−²,r_+²)+h²[[1,1],[1,1]], where r_±=|x∓d e_0/2|. For fixed d>0 the generic normal metric is I_4 at each defect and the scaled trace mass tends to 2π²/a². For d=0 the exact matrix is |x|²I_4+H†H; its three zero-at-origin states give 3π²/a² in the u→∞ limit. This is an explicitly nongeneric rank collision, within the affine finite family.

For d=s/u, s fixed, x=y/u, the two orthogonal spin states give 2π²/a² after integration. The other scaled matrix is diag(|y±s e_0/2|²)+u²h²[[1,1],[1,1]], with low eigenvalue

    λ_−(y;u)=|y|²+s²/4+u²h²−sqrt(u⁴h⁴+s²y_0²)
             → |y|²+s²/4,

and the high eigenvalue tends to infinity. The positive h² matrix means both eigenvalues are bounded below by min(|y±s e_0/2|²); thus the trace integrand is dominated by twice the sum of the shifted Gaussians for fixed s (uniform for s in compact sets). Dominated convergence proves the entire crossover

    lim_(u→∞, d=s/u) (a²/π²) u⁴∫ tr exp(−a u² Δ†Δ) dx
         = 2+exp(−a s²/4).

This explicit separating-versus-coalescing path gives every limiting value between 2 and 3 (2 is the s→∞ endpoint). It is a loss of uniformity in precisely the moving separation region that gap-only projection would miss, not a physical extra instanton contribution. A separate D330 patch agent independently derived this same two-state eigenvalue reduction. The example with H=0 has four free states and was already covered by AMO's diagonal fixture.

## 4. Exact and numerical reproduction

Run check_d330_heat.py (numpy, sympy). The script constructs Φ by exact quaternion trace pairing and checks Hermiticity, exact kernel/cokernel ranks and determinants at both defects. Independent direct eigenvalue finite differences on 24 directions at 3 values of t and both centres test the actual lowest eigenvalue slopes. Four-dimensional anisotropic tensor Gauss–Hermite quadrature in disjoint radius 0.4 balls evaluates all finite-u squared singular values, not the limiting quadratic. At a=1, u=1000, its core mass divided by π² is 12.000286030, 6.000043002, and 4.500016001 at t=.5,1,2, compared with exact limiting 12,6,4.5. Independently reduce the commuting collision to one-dimensional quadrature after analytically integrating transverse directions, keeping both eigenvalues; at s=2,u=1000 the normalised value 2.3678798091 matches limit 2.3678794412. All checks passed. The numerical tests are convergence diagnostics, not proof of a global physical heat or field-space integral. The analytic proof controls the full spatial complement and infinity.

## Verdict

**PROVED in finite matrix model**: full defect-core scalar and matrix measure, sharp parameter-dependent weighting for simple defects, compact regular-stratum uniformity, and exact nonuniform crossover at collisions. The divergent anisotropic family is a particularly useful obstruction: even away from exact rank collision, coalescence is not the only danger. The topological number of defects and their signed degrees do not determine the positive unit-mass trace coefficient. This directly narrows the missing D330 input. To get a physical result one needs to match the derivative, fermionic, ghost and gauge Jacobian factors in the retained CP block and its transition regions to the actual string-field push-forward, and then control those weighted terms on parameter space and oscillator levels. The spatial heat measure itself does not establish an extra integration cycle, the coefficient of any physical amplitude, or a changed RR index. It is entirely compatible with the earlier conditional real-cycle calculation.
