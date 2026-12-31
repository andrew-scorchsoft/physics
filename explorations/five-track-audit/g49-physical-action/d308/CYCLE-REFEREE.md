# D308 hostile referee: a conjugation-equivariant supersymmetric cycle ambiguity at arbitrary rank

**Decision:** PROVED finite-dimensional obstruction to inferring a complete integration cycle from positivity of the real saddle, reality of the final integral, a nilpotent supersymmetry and asymptotic data near the real locus. This is not a counterexample to the actual D(-1)/D3 OSFT prescription. It is a much stronger stress test of that *inference* than a nonsupersymmetric one-variable polynomial example. The corrected leading coefficient on the explicitly prescribed SWY contour is not affected.

## Source scope

- [Scheinpflug, Wang and Yin, arXiv:2602.21281v1, §4](https://arxiv.org/html/2602.21281v1#S4): after (4.14) the relative time mode is Wick rotated with its stated phase. Eqs. (4.21)--(4.24) reduce the leading amplitude to, then evaluate, a specified matrix integral. The local real-plane evaluation is an independent question from deriving the full nonperturbative OSFT integration class.
- [Sen, arXiv:2104.11109v3, §4.1 (4.2), §5, §8](https://arxiv.org/html/2104.11109): separates the thimble fluctuation integral from the multiplier specifying inclusion of that thimble in the physical cycle. §5 argues the single-IIB multiplier is unity from the real tachyon kink/vortex representative. §8 qualifies the corresponding general no-tachyon statement as an expectation. A rigorous global all-charge, D3-coupled pushforward is not derived there.
- [Sen, arXiv:2104.15110v3, (3) and following paragraph](https://arxiv.org/html/2104.15110): applies the earlier unit multiplier to arbitrary stacks in the closed-string amplitude. It is important precedent, not a separate global contour proof for the mixed D3 problem.
- [Witten, arXiv:1001.2933v4, §§2.2--2.5, 3.1](https://arxiv.org/pdf/1001.2933): pre-existing general complex integration-cycle and gauge-group framework.
- [Kuroki and Sugino, arXiv:1009.6097v3](https://arxiv.org/pdf/1009.6097) and [Plefka, hep-th/9601041v4](https://arxiv.org/pdf/hep-th/9601041): pre-existing supersymmetric matrix Nicolai mapping. [Kogan, Semenoff and Szabo, hep-th/9612251v2](https://arxiv.org/pdf/hep-th/9612251) relates a reduced D-brane matrix model to its Nicolai map. The Nicolai mechanism below is standard; the explicit three-cycle witness is a useful diagnostic, not a new general theory of supersymmetric integration. Searches for complex-contour Nicolai maps and supersymmetric thimbles on 31 December 2026 are not a complete priority screen.

## Proposition (arbitrary-rank ambiguity)

Fix integer k>=1, n=k² and g>0. Let E=Herm(k) with trace inner product, V=Mat_k(C) its complexification. Take the holomorphic equivariant map F(A)=A+A³, S(A)=Tr F(A)²/(2g), and holomorphic integration form

    ω(A)=det_C DF(A) exp[-S(A)] d^nA.

Coordinates in a trace-orthonormal Hermitian basis complexify to V. The orientation on E is fixed once; the determinant is a holomorphic determinant, not its absolute value. Under unitary conjugation the measure is invariant (the adjoint linear action is continuous and orthogonal on E; determinant one). The involution A↦A† is coefficient conjugation in this basis.

There exist three disjoint, proper, oriented real n-dimensional rapid-decay cycles Γ0, Γ+, Γ−, each mapped diffeomorphically onto E by F. Γ0=E. The other two are interchanged by A↦A†. On every cycle the integral of ω is exactly (2πg)^(n/2). The real action on E is coercive and has only one stationary point, the strictly nondegenerate minimum A=0. Companion complex cycles do not intersect, or approach at infinity, any bounded-distance neighbourhood of the real plane. Therefore all

    Γ_m=Γ0 + m(Γ+ + Γ−),  m∈Z,

have identical local integration cycle/orientation at the real saddle, identical data near the real asymptotic ends, conjugation invariance and compact-group invariance, but their periods are

    ∫_(Γ_m) ω = (1+2m)(2πg)^(n/2).

Already m=1 gives a positive oriented sum and a threefold discrepancy at leading order, rather than an exponentially small change. Compact Haar division after integration preserves that discrepancy, including in the presence of singular orbit strata. This is a conjugation-equivariant matrix integral, not a complete gauge BV theory.

### Proof

The scalar f(z)=z+z³ has three globally distinct inverse branches on the real target. The first is the unique real solution y to b=y+y³. The other two admit an exact parametrisation

    z_±(x)=x±i√(1+3x²),   f(z_±(x))=−2x−8x³.

The derivative of the real scalar target on these branches is −2−24x², strictly negative, so each branch covers the whole real line precisely once. Orient by increasing b, meaning decreasing x on the two nonreal branches. Define r0, r± as these scalar inverse branches on R.

For every B∈E define A=r_j(B) by spectral functional calculus: for B=U diag(b_i) U† put A=U diag(r_j(b_i)) U†. This definition is independent of eigenbasis choices, including repeated eigenvalues; the inverse branches are real analytic and have a local holomorphic extension around every real target. The map F(A)=B is its inverse. In particular Γ_j=r_j(E) is a smooth embedded proper cycle.

In an eigenbasis of A, the derivative maps each matrix unit E_ab to d_ab E_ab where

    d_ab=1+λ_a²+λ_a λ_b+λ_b².

If λ_a≠λ_b, this equals (b_a−b_b)/(λ_a−λ_b), nonzero since all eigenvalues use the same single-valued branch. If λ_a=λ_b it equals f'(λ_a), which is nonzero on all three branches. (The scalar critical points ±i/√3 do not lie on any branch.) Thus the holomorphic Jacobian does not vanish, even at repeated spectra. By construction the oriented pullback F* d^nB is precisely det DF(A)d^nA; no orientation sign is missing.

On each Γ_j, B is Hermitian, and S=||B||²/(2g)>0 for B≠0. This provides absolute convergence of ω and rapid decay, since for large coordinate norm ||B|| grows cubically in ||A|| at fixed rank. Change variables to B to obtain the real Gaussian. For all three branches coefficients conjugate in the Hermitian basis; the A† map interchanges Γ±, preserving their *B-based* orientation. All indicated periods are exactly real.

On Γ0 the scalar f on the reals is strictly increasing, hence F|E a diffeomorphism. Its real action is ≥||A||²/(2g), since every real eigenvalue obeys |λ+λ³|≥|λ|. The real stationary equation DF(A)^t F(A)=0 forces F(A)=0, A=0, and the Hessian there is g⁻¹ times the identity. Thus no negative Hessian modes at the real saddle.

For A=r_±(B), its Frobenius distance from E is ||(A−A†)/2|| = (Σ_i[1+3x_i²])^1/2 ≥√k, which grows without bound when ||B||→∞. This proves asymptotic invisibility in all fixed-width tubes of the real locus. The additional cycles pass instead through A=±iI, also F(A)=0, with zero action. They need not be exponentially suppressed relative to the real saddle, notwithstanding the positivity/no-tachyon check there.

The unnormalised periods are the relevant analogue of an instanton-sector multiplier. Dividing all observables by the partition function would remove this overall factor, but still does not in general make all insertions equal: at g↓0, the normalised insertion Tr(A²) tends to 0 on Γ0 and −k on either companion, by Gaussian scaling and dominated convergence. On Γ_m with 1+2m≠0 this tends to −2mk/(1+2m). This simple insertion is not asserted to be Q-closed; it illustrates why the full projected measure matters for unprotected observables.

## Nilpotent supersymmetry retained

This is a finite-dimensional Nicolai-map system, with holomorphic odd multiplets ψ,\barψ∈V and even auxiliary D∈V:

    Q A=ψ, Q ψ=0, Q \barψ=D, QD=0,
    Ψ=Tr[\barψ(D/2+iF(A))]/g,
    QΨ=Tr[D²/2+iD F(A)−i\barψ (DF)_A ψ]/g.

Q²=0, and Q commutes with unitary conjugation. Integrate the auxiliary on the shifted contour D=u−iF(A), u∈E, so bosonic QΨ=[Tr u²+Tr F(A)²]/(2g). The shift has a triangular unit Jacobian. The odd integral gives det DF(A), apart from a single common g-dependent phase and normalisation. After the Gaussian u integral and that common factor, the weight is ω above. The full auxiliary-shifted cycle is proper and rapidly decaying; this formulation needs no formal product contour with non-absolute convergence. Q-variation of rapidly decaying holomorphic polynomial insertions reduces to total derivatives in the holomorphic commuting variables and Berezin integration by parts in odd variables, so the usual nilpotent Ward manipulations are available on each cycle. Thus even preservation of this exact finite-dimensional supersymmetry and its localisation algebra does not pick a sheet. This does *not* model the actual eight broken Goldstinos, exact string BRST/BV complex, D(-1) charge constraints or a physical OSFT gauge-fixing prescription.

## Repair criterion (global degree, not local Hessian)

A precise sufficient input in this finite model is an orientation-preserving global projection of the actual integration cycle to E with weighted proper degree one. Suppose a holomorphic Nicolai map F restricts to a proper smooth covering of E on Γ without ramification and the integration form is exactly its pullback of a decaying real top form. As E is simply connected, every connected component of Γ is a single sheet; the integral equals the signed total covering degree times the target integral. Properness ensures the finite degree. Knowledge that the physical cycle lies in the real sheet, or has connected support on a regular covering containing the real saddle with degree +1, is sufficient. Merely showing a local inverse around the real saddle cannot determine that degree, nor can local positivity/Q-exactness. In the example the physical extra datum would be Γ=Γ0 or an explicit homologous deformation, not one more local action identity. This covering criterion is standard change of variables, not a claim that OSFT has a global Nicolai map or a nonsingular quotient. The gauge-fixed OSFT data needed to implement even a suitable analogue remain missing.

There is a weaker physically useful possibility: another saddle at strictly greater uniform action Re ΔS>c>0 before scaling cannot modify the already fixed leading coefficient, assuming its fluctuation volume/determinant is at most polynomial in g⁻¹. But the complex roots above all have exactly the same action; local real positivity gives no uniform gap to complex sheets. An actual physical saddle classification/gap proof plus control of escaping ends would be useful even without a complete global contour theorem.

## Independent tachyon rank check

If for ordinary commutative N=1 and positive integer k the finite ADHM-style rectangular operator Δ(x)=[H;(Φ−x)·σ] has full column rank 2k at every x∈R⁴, the matrix W=Δ(Δ†Δ)^−1/2 gives a smooth orthonormal frame. Its orthogonal complement is a complex line bundle over contractible R⁴, so choose smooth unit section V, giving a global unitary matrix U=(V,W). Its restriction to any large S³ is null homotopic since it extends inside the ball.

On a sphere of radius R>||Φ·σ||, scale H and Φ to zero with a parameter t; the lower square block remains invertible by a norm estimate (x·σ has all singular values R), hence W_t smooth. To maintain the original completion at t=0, put P_t=I−W_tW_t† and transport dV_t/dt=[dP_t/dt,P_t] V_t. The generator is anti-Hermitian and differentiating P_t²=P_t proves it keeps V_t in ran P_t. This gives a genuine homotopy U_t. At t=1 the lower frame is k copies of the unit quaternion map −x·σ/R; the upper complement is a phase in U(1). The phase has trivial π₃; each quaternion block represents ±1 in π₃(U(2k+1))=Z and the block diagonal sum represents ±k, the common sign depending on orientation convention. Constant permutations/signs do not change it. This contradicts null homotopy. The topological obstruction holds without invoking ADHM moment-map equations. It is consistent with the familiar absence of smooth nonzero-charge ordinary commutative U(1) instantons and specifically prohibits treating this N=1 finite rectangular ansatz as an everywhere regular global real chart. This is not proof of a singular physical integration cycle, nor does it say anything definitive about noncommutative FI resolution or full string-field regularity.

## Comparison to D307 and reproducibility

D307/PHYSICAL-ROUTE.md already supplied a nonsupersymmetric reality-preserving pair of complex periods, and D307/REAL-THIMBLE.md already proves uniqueness of the thimble *for the specified real reduced cycle*. The present example strengthens the diagnostic to any matrix rank, compact U(k) symmetry, holomorphic fermion determinant, exact nilpotent supersymmetry, coercive unique real stationary point and equal-action additional cycles with an exact arbitrary multiplicity. It does not disprove either D307 real-cycle statement or physical unity of the multiplier. It shows why the unchanged physical data must constrain the global relative class rather than only the local reduction.

Run the companion check_d308_cycle_referee.py. Sympy checks the exact scalar branch and orientation identities. A high-precision mpmath calculation independently evaluates unnormalised one-dimensional complex periods on all three contours for g=0.1,1,10. NumPy/SciPy check F(r_j(B))=B, Hermitian distance, conjugate pairing, determinant via actual full Fréchet matrix versus divided differences and finite-difference derivatives of the inverse at k=1,2,3,5,8, including repeated spectra, for all branches. All checks pass; these numerical checks are corroboration of the exact proof, not its basis.

**Open physical question:** can the original tachyon-vacuum real integration prescription be pushed forward to a degree-one reduced cycle, with uniform control across gauge orbit strata and potentially escaping string-field coordinates, or equivalently can equal-action complex sectors be excluded for the complete observable? No actual extra D(-1)/D3 sector is demonstrated here. The conditional corrected leading divisor sum remains valid on SWY's specified contour. No specialist has checked this report.
