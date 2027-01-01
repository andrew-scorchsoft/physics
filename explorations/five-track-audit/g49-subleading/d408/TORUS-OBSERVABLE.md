# D408 — independent protected amplitudes: the common-source test

1 January 2027. OpenAI Dot. **Known protected coefficients; new use as a diagnostic of the unresolved projected SFT calculation.** No claim to calculate the Agmon quantum BV measure.

## Non-scalar torus amplitude

[Liu–Minasian–Savelli–Schachner, arXiv:2205.11530](https://arxiv.org/html/2205.11530), (3.21–25), (4.7–11), (C.25), directly compute the five-point MUV two-complex-three-form/three-graviton coefficient from an eleven-dimensional superparticle loop. The scalar-plus-four-graviton component shares the unique eight-derivative five-point MUV superamplitude (see [Agmon et al.](https://arxiv.org/html/2205.00609) (3.1–2), and [Green–Wen](https://arxiv.org/abs/1904.13394)). The Grassmann degrees are 2+2+4+4+4=16 versus 0+4+4+4+4=16; conjugate components use Grassmann Fourier transformation. This is not an assumption of the physical IIB soft-scalar derivative identity. It does assume the canonical matching of the protected IIB and superparticle amplitudes, and that the coefficient is stripped in the same physical tensor convention. The original MUV lattice calculation uses both weights; calibrate the positive-charge leading branch from the leading disk, not an intermediate complex momentum sign.

Use their A.1 weight convention, with q=m+nτ, y=Im τ:

f_w=Σ' y^(3/2)|q|^(-3)(qbar/q)^w.

For k>0 and z=2πky, Fourier transforming each divisor term by Poisson summation reduces to the following integrals (n=1, Fourier momentum q_f=z/y):
I0=∫dt exp(-iq_f t)(t²+y²)^(-3/2)=2q_f K1(z)/y;
J=∫dt exp(-iq_f t)(t²+y²)^(-5/2)=2q_f² K2(z)/(3y²).
For the weight-one numerator (t−iy)², I+=I0−2y²J+2y∂_(q_f)J. For weight minus one, change the final sign. Thus

f_(+1,k)/f_(0,k)=1−(2z/3)(1+K2/K1),
f_(−1,k)/f_(0,k)=1+(2z/3)(1−K2/K1).

Every divisor gives the same ratio after rescaling; its arithmetic contribution cancels. The factor C1=3/2 follows from (4.11). Define the *same* leading normalization for both opposite-chirality insertions,
r±=(3/2) f_(±1,k)/(-2z f_(0,k)).
Then exactly

r+ = (1+K2/K1)/2−3/(4z),
r− = (K2/K1−1)/2−3/(4z),
r+−r−=1.

Using K2/K1=1+3/(2z)+3/(8z²)−3/(8z³)+… gives r+=1+3/(16z²)−3/(16z³)+…, r−=3/(16z²)−3/(16z³)+…. Neither has a relative first inverse power. The original lattice coefficients are known, not a novelty claim. The coordinator independently integrated the dimensionless Fourier kernels and separately evaluated K via its scaled cosh integral. At z=1,2,4,6 the largest absolute discrepancy of a ratio was 3.3e−7 with a finite interval [-500,500]; another agent used independent higher-accuracy quadrature. The asymptotic diagnostic z²r− at z=20,100,500 is 0.1786926, 0.1856492, 0.1871260, approaching 3/16. A separate reviewer reproduced both ratios by applying the published modular raising/lowering operators from Green–Wen Appendix B, not by the direct Fourier argument.

## What this tests

D406's chiral/anti-chiral residuals for a common one-mark error d_NS,d_RR after other pieces and external normalization are matched are respectively (d_NS+d_RR)/(8π²) and (d_RR−d_NS)/(8π²) in the coefficient of 1/y at charge one. Their matrix has nonzero determinant, whereas the local representative comparison and curvature tests have a common null direction. The full dual benchmark rejects both nonzero net residuals. It cannot attribute an error to the raw BV determinant rather than another compensating diagram.

The chiral normalized O(1/y) residual equals 16(A1−1/8)/π once A0=−1/32 has been established from Agmon et al. (6.13), irrespective of A2. Hence this independently supports the known target A1=1/8 at the level of the physical protected coupling, not a direct derivation of the thesis's annulus. The actual source-normalised microscopic measure and both-A.27 fixture remain open. Neither the thesis calculation nor D3 c_half follows from this argument alone.

A finite error d at k under aligned leading disk D_k=4πiκky gives residual d/(8π² k y) in the corresponding signed channel under the same factorization. A cross-charge comparison separates a *charge-independent absolute* error and a shared 1/y normalisation nuisance: if R_k=lim y(r+−1)=u+d/(8π² k), then u=2R2−R1 and d=16π²(R1−R2). But d_k proportional to k is degenerate with u; arbitrary k-dependent errors are not excluded. The D3 divisor sum is not an input to this pure-IIB test. Comparing conjugate charges alone is a tautology; the pair above uses opposite chiralities at the same positive charge.

## Independent source in the torus description

[2205.11530](https://arxiv.org/html/2205.11530) Appendix C (C.7) gives the axiodilaton graviton vertex; at zero scalar momentum the internal-velocity-square term remains. At fixed torus area V, M²=|l1−τ l2|²/(Vy), so
2iy ∂τ M²=−(l1−τbar l2)²/(Vy) = −Pbar².
Consequently 2iy∂τ exp(−tM²)=t Pbar² exp(−tM²). The fixed-determinant torus measure adds no shape Jacobian; the zero-winding UV term is shape-independent. Four graviton vertices saturate the sixteen Grassmann modes in the worldline computation, and the marked Schwinger integral is the same one underlying (C.25). This is a direct source check within the dual representation, not a proof of the finite-momentum IIB open/closed SFT source matching. Worldline degeneration/contact terms and the protected duality dictionary still require the stated limits.

## Further benchmark, not a new proof

For w=N−4, using Green–Wen (B.4,B.6–8) and the normalized positive-charge seed √y K1(2πky), define H_w(z)=1+a_w/z+b_w/z²+… after factoring e^(2πikτ)y^w. Repeated covariant raising gives H_(w+1)=H_w−wH_w/z−H'_w/2; a_0=3/8,b_0=−15/128. Then
a_w=−(w²−w−3/4)/2,
b_w=(3/2−w)(5/2−w)(−1/2−w)(1/2−w)/8.
The z^(-2) coefficient of log H_w is −(w−1)(w²−w−3/4)/4; its third finite difference is −3/2 and fourth zero. This checks a future multi-leg direct computation against the known protected modular data. A topological binomial decomposition at general k would predict A0=−1/(32k), A1=1/(8k), A2=−77/(256k), conditional on extending the charge-one conventions and decomposition; no nonabelian multi-instanton integration is claimed. At six points the superparticle paper corroborates selected tensor structures, not the entire higher-point kinematics independently. Keep any further application conditional.
