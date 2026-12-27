# D100. A spectral law for the best vacuum test

27 December 2026. **PROVED under the modular-flow assumptions below.** This gives an obstruction for every packet, including ones without a prescribed tail. The sharpness statement concerns a wedge, which is unbounded. A finite detector only inherits the obstruction.

## Statement

Take increasing von Neumann algebras M_R with the same cyclic and separating vacuum Ω, R tending to infinity. Work on a separable Hilbert space. Assume their vacuum modular operators Δ_R satisfy

    L_R = −log Δ_R /(2πR),          exp(it L_R) → exp(it H) strongly for every t,

where H is the positive physical Hamiltonian. In relativistic units the translated right wedges x₁+R>|t| have this property under the Bisognano–Wichmann identification. Indeed the modular group is the boost about the edge with rapidity −2π times modular time. For exp(it L_R) the rapidity is t/R. Translating by +R, boosting, then translating back leaves translation (R sinh(t/R), R(cosh(t/R)−1)) plus a boost tending to the identity, in the convention of positive time translation exp(itH). See [the search](MODULAR-SEARCH.md) for the translation formula and testing precedents.

For fixed E>0 consider the best probability of detecting a fixed unit vector ψ with an effect in M_R subject to vacuum click probability ≤ exp(−2πR E). Define p_R as the supremum. Then

    Pr_ψ(H>E) ≤ liminf p_R ≤ limsup p_R ≤ Pr_ψ(H≥E).             (2)

At continuity points this identifies the limit exactly. At a threshold with no spectral atom one and the same family of effects can tend strongly to the energy cut for all input vectors. There is no assumed bound on the energy or duration of implementing those wedge effects.

This is single-copy testing. The probability distribution is the signal's ordinary energy distribution. We never identify relative modular and vacuum modular operators. In particular a projection of L_R need not itself be a local effect.

## A filter that stays in the algebra

Fix B in an initial M_{R₀}. For smooth compactly supported g let B_R(g) be the weak integral of

    exp(it L_R) B exp(−it L_R)

against the inverse Fourier kernel representing g(x) as a superposition of exp(itx). Modular invariance gives B_R(g) in M_R. Its norm is at most ‖B‖ times the L¹ norm of that kernel. On the vacuum it gives g(L_R) BΩ, tending in norm to g(H)BΩ by dominated convergence. These facts apply at each R also to varying filters, without asserting convergence for them. For C in M_R, Tomita's identity gives

    J_R C* J_R Ω = Δ_R^(1/2) CΩ,           J_R C* J_R in the commutant.

Here J_R is the vacuum modular conjugation. In particular ‖C*Ω‖=‖exp(−πR L_R)CΩ‖.

## No detector beats the cut

Let 0≤T_R≤1 be any feasible effect. Choose g supported below E−δ for δ>0. Put C=B_R(g_R) where g_R(x)=exp(πR x)g(x). Its norm is at most C_g ‖B‖ (1+R²) exp(πR(E−δ)) by bounding the inverse Fourier kernel directly for |t|≤1 and integrating by parts twice otherwise. The commutant operator above now creates exactly g(L_R)BΩ. Consequently

    ‖√T_R g(L_R) BΩ‖ ≤ ‖C‖ ‖√T_R Ω‖ → 0.

By convergence on BΩ, cyclicity in the initial algebra and smooth approximation below E, √T_R tends to zero on the entire spectral subspace H<E. The bound is uniform over feasible tests. The triangle inequality on the remaining component gives the upper bound of (2).

## A sequence attaining the cut

Take a countable family v_j=g_j(H)B_jΩ spanning a dense subspace of H>E, with each support above E+δ_j, δ_j>0. Such a family exists by the same cyclicity and approximation. For the first n put

    C_j=B_{j,R}(g_j),    A=Σ_{j≤n} C_j C_j*,    T=A(A+λ I)^(−1).

Here B_{j,R} denotes the filter formed from B_j. For δ=min_{j≤n} δ_j and λ=exp(−πRδ), the vacuum probability is at most

    λ^(−1) Σ ‖C_j*Ω‖² ≤ exp(−2πR E−πRδ) Σ ‖g_j‖∞² ‖B_jΩ‖².

Thus T is feasible for sufficiently large R at fixed n. On the other hand ‖√(I−T) C_j‖²≤‖√(I−T) A √(I−T)‖≤λ because C_j C_j*≤A. Hence √(I−T) kills each fixed v_j asymptotically. Choose increasing radii tending to infinity so for the nth stage feasibility holds and the first n errors are below 1/n for all larger R. Use that stage up to the next radius. The resulting effects converge to the identity on H>E and to zero on H<E. For an arbitrary ψ the cross terms of T with its high component and its orthogonal complement tend to zero, proving the lower bound even with an atom at E. This proves (2).

## Implications for a qubit

Any device with pullback in the radius-R diamond has a click effect in the translated wedge. If it reads vacuum versus ψ with both errors ≤ε, write E₀ for the infimum of the support of the energy law of ψ. Then

    liminf R / ln(1/ε) ≥ 1/(2π E₀),

interpreted as infinity for E₀=0. Indeed a bounded sequence of radii cannot work by cyclicity of the vacuum for the commutant of a fixed containing wedge. Otherwise a violation along a subsequence permits a fixed E>E₀ with ε≤exp(−2πR E), contradicting the upper bound. Coherent qubit transfer requires this diagonal test. For a massive pair whose energy extends down to 2m the coefficient is 1/(4πm). The compact-smear calculation in [LOCAL](LOCAL.md) gives a stronger constant for its particular packet.

For the wedge itself suppose in addition that the increasing union generates all bounded operators. If 0<E<E₀, the attaining effects have vacuum probability ≤exp(−2πR E) and signal success tending to one. They can be used coherently. Choose unitaries U_R in M_R taking ψ to Ω up to vanishing vector error. They exist by strongly approximating a bounded self-adjoint logarithm in the increasing algebras and exponentiating, as in [D93](../d93/LOCAL.md). With an independent probe use the column

    |0⟩ √(I−T_R) + |1⟩ U_R √T_R.

It extends to a unitary by the commuting two-by-two rotation with entries √(I−T_R), ±√T_R followed by the controlled U_R. Its two output vectors approach |0,Ω⟩ and |1,Ω⟩ respectively. This proves convergence on the code with any reference. Only the vacuum click has the stated exponential guarantee. No such rate is asserted for the total transfer error.

## What remains open

The converse needs only a containing wedge, while the construction uses the full wedge. What is the optimal limiting acceptance curve for bounded diamonds in a massive field? Can a physical instrument with bounded free energy approach it? The finite-level check in [TESTS](TESTS.md) tests the threshold intuition alone.
