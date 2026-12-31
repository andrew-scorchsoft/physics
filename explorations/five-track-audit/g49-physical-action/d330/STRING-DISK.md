# D330: finite-slope BSFT in the retained rectangular defect sector

31 December 2026. Complementary leading charge study, distinct from the live D315 subleading source question. Read D308's finite-rank obstruction and prior screen. This note gives an exact disk-action benchmark in the *square* Clifford case, identifies a striking already known failure in the actual rectangular Chan–Paton boundary insertion, and quantifies the non-decoupling of its mixed modes. No full physical off-shell string-field measure, NSNS tension for the rectangular defect, or contour theorem is claimed.

## 1. The precise earlier result: the rectangular defect is not a free worldsheet tachyon

Read [Kutasov–Mariño–Moore (KMM), hep-th/0010108v1](https://arxiv.org/pdf/hep-th/0010108), §3 equations (3.24)–(3.31), §4 (4.4),(4.10)–(4.11). Their exact product evaluation uses a Clifford-valued profile (Q(x)=\sum_i u_i x_i\gamma_i) with ({\gamma_i,\gamma_j}=2\delta_{ij}I), which makes the insertion scalar on this Chan–Paton space. For four condensed directions its graded realization is square, with two branes and two antibranes. It cannot simply be substituted for a rank-one deficiency of a ((2k+1)\times2k) rectangular tachyon on one D3.

Read [Jones–Leblond–Tye (JLT), hep-th/0307086v2](https://arxiv.org/pdf/hep-th/0307086), §§3.1–3.3 equations (3.1)–(3.9), and §5 and Table 1. They study exactly **two branes and one antibrane** (T-dual to the local CP sector here). Their (3.3) is the actual supersymmetrically path-ordered three-by-three matrix boundary interaction: for a complex column v, the bosonic diagonal pieces are minus (vv^\dagger) and minus (v^\dagger v), while the off-diagonal pieces contain the first derivatives of v contracted with the boundary fermion. Overall positive constants depend on the tachyon and alpha-prime conventions. Equations (3.5)–(3.7) show why the single-pair Gaussian exponentiation fails when both complex components are active: the products involving (vv^\dagger) and (v^\dagger v) differ. Their simplification (3.8) discards those terms; (3.9) is the exact integral **of that approximate boundary insertion**, not of (3.3). In §5 they explicitly mark the resulting codimension-four defect tension as outside the validity of their approximation. This is a particularly direct independent prior on D330: the obstacle is known, and arises in the very CP sector that the rank-defect calculation requires.

To see the factor, in their convention (2.7)–(2.9),
$$
F(y)=\sqrt\pi\frac{\Gamma(1+y)}{\Gamma(1/2+y)},\qquad y_i=4\pi\alpha'^2 u_i^2.
$$
Ignoring mixing in the codimension-four profile, subtract the spectator tension (\tau_3) and use (3.9) T-dualised to a D3:
$$
S_{\rm excess}^{\rm approx}=2\tau_3\int_{\mathbb R^4}
 e^{-2\pi\alpha'\sum_i u_i^2 x_i^2}\prod_i F(y_i)\,d^4x
 =\frac{\tau_{-1}}2\prod_i R(y_i),
\quad R(y)=\frac{\Gamma(1+y)}{\sqrt y\Gamma(y+1/2)}.
$$
Indeed the factor (\int e^{-2\pi\alpha' u_i^2x_i^2}dx_i\,\sqrt{\pi y_i}=\sqrt{2\pi^2\alpha'}), and the usual tension descent is (\tau_{-1}=(2\pi\sqrt{\alpha'})^4\tau_3). At all (u_i\to\infty) the spurious answer is (\tau_{-1}/2). The square Clifford case instead has four active brane/antibrane CP channels and therefore the full (\tau_{-1}\prod_i R(y_i)) in the solvable flat disk profile. The rectangular case cannot be fixed by hand by doubling the answer: the omitted path-ordered terms are dynamical, and the actual full rectangular NSNS integral has not been evaluated here.

This is not a contradiction between RR charge and the physical NS tension. [Asakawa–Matsuura–Ohta (AMO), hep-th/0604104v3](https://arxiv.org/pdf/hep-th/0604104), §2 (2.26)–(2.29) derives the square ABS block boundary state (plus inert D3), RR charge at finite u, diffuse NSNS profile and larger mass, with the BPS lower-brane limit at infinite slope. AMO §4.5 discusses finite slope as an excitation away from that limit, and explicitly requires strict positivity for its polar/instanton-flux transformation. JLT (2.10), §3.5 use a graded superconnection zero-mode formula for RR coupling to constant RR potentials, not the ungraded NSNS oscillator partition. The latter has no corresponding path-to-constant supertrace reduction. If a particular rank-retaining boundary RG flow can be shown to reach a BPS D3 plus D(-1) boundary theory, the endpoint tension would follow from BPS saturation; neither the signed winding nor the bare finite-slope profile establishes that dynamical endpoint for the generic off-ADHM rectangular profile.

## 2. Exact anisotropic Clifford benchmark (not the 2-by-1 block)

KMM's one-coordinate factor (Z(y)=\sqrt{2\pi y}\Gamma(y)/\Gamma(y+1/2)) gives precisely (R=Z/\sqrt{2\pi}). The following integral identity gives a convenient uniform error estimate after any number of anisotropic directions:
$$
\frac{d}{dy}\log R(y)=\psi(y+1)-\psi(y+1/2)-\frac1{2y}
=-\frac12\int_0^\infty e^{-yt}\tanh(t/4)\,dt .
$$
This follows from the usual digamma integral for the difference: its numerator simplifies to (1/(e^{t/2}+1)). Since (R(\infty)=1), integrate from y to infinity (positive integrand):
$$
\log R(y)=\frac12\int_0^\infty e^{-yt}\frac{\tanh(t/4)}{t}\,dt .
$$
Using (z-z^3/3\le\tanh z\le z) for (z\ge0) (differentiate both inequalities), one obtains the exact uniform bracket
$$
\frac1{8y}-\frac1{192y^3}\le\log R(y)\le\frac1{8y}.
$$
Thus the positive correction in the *square* ABS case with slopes (u_i=us_i), (y_i=c u^2s_i^2), obeys
$$
\sum_i\left(\frac{1}{8cu^2s_i^2}-\frac{1}{192 c^3u^6s_i^6}\right)
\le \log(S_{\rm ABS}/\tau_{-1})\le \sum_i\frac{1}{8cu^2s_i^2}.
$$
There is no order (u^{-4}) term in the logarithm; the correction to the tension itself has the square of the order (u^{-2}) term. Uniform convergence requires the smallest relevant effective slope to diverge, e.g. fixed (s_{\min}>0); if one singular value (s_i=a/u), the corresponding exact factor remains (R(ca^2)>1), even if every other factor approaches 1. This is known gamma-function asymptotics, exhibited as a quantitative comparison rather than a new calculation of the rectangular tension.

## 3. Rectangular local Chan–Paton mixing: an exact surviving obstruction

At a generic simple defect the retained tachyon map is a complex column (v=u A x\in\mathbb C^2), with the real normal derivative (A:\mathbb R^4\to\mathbb R^4\simeq\mathbb C^2) invertible. Suppress irrelevant constants and heavy channels, and put
$$
Q(v)=\begin{pmatrix}0_{2\times2}&v\\v^\dagger&0\end{pmatrix},\qquad
Q(v)^2=\operatorname{diag}(vv^\dagger,\|v\|^2).
$$
For (v\ne0) this has eigenvalues (0,\|v\|^2,\|v\|^2), so cannot be a four-dimensional Clifford mass-squared identity. Its null direction rotates on the sphere. The trace of the constant-field potential does equal (1+2e^{-a\|v\|^2}); path-ordering obstructs replacing a *varying* v by this scalar trace throughout the boundary evolution.

**Exact two-segment diagnostic:** turn off the Grassmann variables solely to isolate the bosonic part of the actual matrix insertion. On each segment (j=1,2) write (v_j=r_j n_j), (\|n_j\|=1), and (p_j=e^{-a r_j^2 t_j}). The brane block evolves by (I+(p_j-1)n_j n_j^\dagger); the antibrane by (p_j). Multiplication and tracing give
$$
Z_{\rm two\ segments}=p_1+p_2+p_1p_2+(1-p_1)(1-p_2)|n_1^\dagger n_2|^2.
$$
(The label means bosonic Chan–Paton trace on this fixed trajectory, not a disk partition.) Comparing a constant common projective direction with the same two norms,
$$
Z_{\rm two\ segments}-(1+2p_1p_2)
=-(1-p_1)(1-p_2)(1-|n_1^\dagger n_2|^2).
$$
Thus different directions at finite core masses produce a strict, explicitly order-one change even at equal norms. Since the expression uses the two norms and their invariant complex inner product, it is unchanged by a single constant CP rotation. Piecewise-constant paths can be approached by smooth ones and the finite matrix evolution is continuous. On the strong-slope scaled core (x=y/u), all coefficients in this diagnostic are independent of u at fixed y, so the difference is not pointwise suppressed in that core. It does not compute the full fermionic disk average; a cancellation in that full average remains a physical calculation.

A smooth fixed trajectory gives a second check. For (n(t)=(\cos\omega t,\sin\omega t)^T) and a constant (m=a\|v\|^2), the evolution of the brane doublet is conjugated to the constant generator (-mP_0-\omega J_2) by the ordinary rotation matrix. On a period (L) with (\omega L=2\pi), the exact total trace is
$$
2 e^{-mL/2}\cosh\left(L\sqrt{m^2/4-\omega^2}\right)+e^{-mL}.
$$
Cosine replaces hyperbolic cosine where the root is imaginary. At generic finite (mL) this differs from (1+2e^{-mL}). Direct numerical integration checks the expression.

### Complex-orientation information cannot be reconstructed from singular values of A alone at the potential-insertion level

With (D(v)=Q(v)^2),
$$
\operatorname{Tr}D(v_1)D(v_2)
=|v_1^\dagger v_2|^2+\|v_1\|^2\|v_2\|^2.
$$
The constant-line approximation at this order would give (2\|v_1\|^2\|v_2\|^2). Their difference is exactly (-|\det_{\mathbb C}(v_1,v_2)|^2). For two freely fluctuating bosonic boundary values X,Y at finite isotropic Gaussian worldsheet-mode cutoff, let (\langle XX^T\rangle=s I), (\langle YY^T\rangle=tI), (\langle XY^T\rangle=c I), and set (v_1=AX,v_2=AY). Let G=A^T A and (\Omega=A^T J A), with J the ordinary complex structure (either sign convention). Joint Gaussian Wick contraction gives
$$
\langle |\det_{\mathbb C}(AX,AY)|^2\rangle
=(st-c^2)\left[(\operatorname{tr} G)^2-\operatorname{tr}(G^2)-\|\Omega\|_F^2\right].
$$
Proof: write (Y=(c/s)X+\sqrt{t-c^2/s}\,E) with E independent standard normal. The complex determinant is alternating; for independent standard X,E (rescaling X), the norm-product expectation is ((\mathrm{tr} G)^2), the square of their real inner product is (\mathrm{tr}G^2), and the square of the symplectic inner product is (\|\Omega\|_F^2). The bracket is strictly positive for full real rank A because some two independent images are complex-linearly independent, and vanishes when the image is one complex line. At fixed singular values 1,2,3,4, diagonal A aligned to complex pairs has G=diag(1,4,9,16), bracket 250; exchange rows 2 and 3 (but not columns) to get the same G and bracket 400. A sign reversal of one row could restore orientation without changing the bracket. These fixtures are for a general real linear doublet, not claimed realizable AMO matrices. They can be rescaled to meet a projected derivative norm bound, but the actual AMO projection may impose further constraints. Hence in the general doublet even fixed singular values and orientation sign cannot determine this exact bosonic contribution: the relative complex structure carries information. This is a diagnostic of the matrix interaction and one finite-order potential term, not a claim that the full supersymmetric disk answer inherits that dependence after all derivative terms.

## 4. Why one cannot diagonalise the tachyon and freeze the extra CP channel

AMO (2.10) gives the gauge transformation of the boundary superconnection and includes the inhomogeneous derivative of U; see also (3.3)–(3.14). Away from the defect choose local unit frame (U=(V,n)) in the brane doublet with V a unit complex orthogonal complement and (n=Ax/\|Ax\|). Rotating v into a fixed basis gives an apparently scalar mass but induces the pure gauge connection (U^\dagger dU); its off-diagonal entry
$$
b=V^\dagger dn=\frac{V^\dagger A\,dx}{\|Ax\|}.
$$
The norm in a flat real domain metric obeys
$$
\frac{2s_{\min}(A)^2}{\|Ax\|^2}
\le\|b\|_{HS}^2\le\frac{2s_{\max}(A)^2}{\|Ax\|^2}.
$$
Indeed (A A^T) lies between the corresponding multiples of identity and the real projector onto the complex line V has real rank 2. For an orthogonal isotropic A the value is exactly (2/|x|^2), not zero. Under (x=y/u), the one-form pulled back to the core is exactly (b=V^\dagger A\,dy/\|Ay\|); the connection coefficient scales like u and the core displacements like (1/u). It does not vanish. The unitary gauges cannot turn the defect into a lone DD pair plus a passive spectator while retaining the physical worldsheet derivative couplings. This gives a concrete geometric version of JLT's mixed matrix insertion.

For a controlled **outer-region** bosonic estimate, along a prescribed (C^1) path in the nonzero tachyon zone absorb the diagonal Berry phases and write the evolution in the moving frame as
$$
v_0'=-b(t)v_1,\quad v_1'=\overline{b(t)}v_0-m(t)v_1,
\quad m(t)=a u^2\|Ax(t)\|^2>0.
$$
Choose initial ((v_0,v_1)=(1,0)). The norm is contracting because (d( |v_0|^2+|v_1|^2)/dt=-2m|v_1|^2). If (B=\sup|b|), (M=\inf m>0), Duhamel yields (|v_1(t)|\le B/M), and
$$
|v_0(L)-1|\le LB^2/M .
$$
This justifies a decoupled light-line description for a fixed smooth path separated from the defect as (u\to\infty), with the required Berry phase restored (not an estimate for the full quantum ensemble). The bound fails to give suppression on scaled-core paths (x(t)=y(t)/u), where B and M are both order one. Worldsheet quantum paths and their derivatives need not satisfy a level-uniform C¹ bound; thus this is neither a field-truncation-independent superstring determinant estimate nor a global physical contour proof.


## 5. Explicit stable bridge to the square ABS solvable sector

An additional tractable calculation connects the difficult rectangular local doublet to the square solvable benchmark without assuming equality of their full dynamical measures. Stabilise the CP dimensions by appending one brane and one antibrane, paired by a topologically trivial nonzero constant mass. With v = Ax in C² and w = (−conj(v₂), conj(v₁))ᵀ, define the family of 3-by-2 tachyon profiles (suppress the defect centre):

    T_θ = u [ v  sin(θ) w ; 0  m cos(θ) ],   m>0, 0≤θ≤π/2.

The first column has a vanishing third component; v and w have norm r and exactly zero Hermitian overlap. Hence

    T_θ† T_θ = u² diag(r², sin²(θ) r² + m² cos²(θ)),   r² = ||Ax||².

At θ=0, this is the original retained rectangular doublet plus the trivial paired mode; at θ=π/2, the upper 2-by-2 matrix [v,w] has both singular values r and the third positive channel is an inert spectator. The square graded mass is Clifford-valued; the four real components of v are the coefficients of four chiral Clifford matrices. A real singular-value decomposition of A can diagonalise the induced real metric and use an orthonormal transformed Clifford basis. At every x≠0 all columns remain independent along the interpolation. Thus this is an explicit stable homotopy on the large-sphere frames, keeping the signed charge (up to overall orientation convention). It is an additional family of tachyon profiles, not required to stay inside the constrained AMO coefficient family. The trivial pair is a K-theoretic stabilisation; K-theory is not a proof of dynamical equivalence of the two finite-slope BSFT actions or their quantum BV measures.

The second mode's gap at the defect centre is u²m² cos²(θ), and closes at the square endpoint. Its integrated **positive heat** contribution for θ>0 is elementary:

    u⁴ ∫_R⁴ exp[−a u²(sin²(θ)||Ax||² + m² cos²(θ))] d⁴x
    = π²/(a² |det_R A| sin⁴(θ)) exp(−a u² m² cos²(θ)),   a>0.

For fixed 0<θ<π/2 this tends to zero; at the square endpoint it equals the first-column contribution. If the joint path approaches the endpoint with u cos(θ)→c≥0, its limit is the square core coefficient times exp(−a m² c²). Every value between the two limits is obtained by such scaling (including zero for diverging u cos(θ)). At θ=0 the extra pair's finite constant heat background would have infinite volume on R⁴; subtract the trivial pair background or work on a finite local patch there. This is why the stated full-space Gaussian formula is limited to θ>0. The finite local layer at the **other** endpoint is unchanged by any fixed-radius patch.

This exact crossover gives a sharper criterion for any proposed use of the square model: even with a homotopy preserving the degree on every enclosing sphere, one cannot integrate the added pair as a uniformly massive channel all the way to the ABS endpoint. A valid physical derivation could organise the BSFT computation along this stabilisation, retaining the new light channel in joint scaling and checking its actual signed RR and ungraded NSNS oscillator factors. The heat formula alone does not fix the latter factors or imply an extra physical instanton contribution.

## 6. Actual remaining physical computation

The useful route is to retain the entire three-dimensional graded Chan–Paton quantum system in the finite-slope supersymmetrically ordered boundary trace, including the derivative terms of (3.3). The other gapped modes may be integrated only in a separately controlled patch, with the induced connection in (2.10). A candidate calculation must reproduce the known square Clifford tension and the *one-component* DD vortex sector, then evaluate the **full** three-channel oscillator average with a common supersymmetric regulator. A rank-preserving Gaussian replacement that suppresses b cannot pass the explicit two-segment and second-insertion diagnostics; JLT's codimension-four half-tension supplies a physical normalisation test. If the full finite-slope result were computed, compare at fixed u and fixed real normal derivative and then prove uniformity in the defect-collision and level limits. The positive NS tension, signed constant RR charge, and physical quantum BV cycle are different observables. No conclusion about the true SWY full measure or half-order coefficient follows solely from these diagnostics.

Reproduction: run `python check_d330_string.py`. It checks the gamma identity and bounds at seven slopes (including very small and large), the strict two-segment trace identity, exact singular-value/orientation fixture and independent Gaussian Monte Carlo samples, gauge metric bounds and core pullback, and integrates the smooth two-channel rotating trajectory. It also checks the stabilised 3-by-2 Gram matrix and scaled endpoint Gaussian at multiple slopes. All checks passed. These support the finite-dimensional identities and illustrative bosonic regulated calculation. They are not a numerical full disk computation.
