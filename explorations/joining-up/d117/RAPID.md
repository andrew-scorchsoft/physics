# D117. Can fast switching save the receiver?

**Claim.** Fix the fields, masses, bounded time interval and compact spatial support in [CONTACT](CONTACT.md). Allow a different smooth homogeneous quadratic control at each sharp cutoff Λ, with each spatial derivative of each coefficient bounded uniformly, including order zero. Impose **no** uniform time derivative bound. Start on the full free vacuum for the energy test. If the total canonical free energy stays uniformly bounded at all times and cutoffs, every fixed finite input code on the source field becomes invisible to the other fields as Λ increases. Even arbitrary subsequent processing of those other fields cannot collect the qubit.

Here the source is a whole species, which the final receiver discards. The input code and initial probe state are fixed in the original Fock spaces. The probe starts independently, in vacuum for definiteness. Extend dynamics above the cutoff by free propagation, so fixed input packets need no projection. Assume the usual symplectic, unitarily implemented cutoff dynamics. This is a fixed apparatus region. There is no assertion uniform in growing radius or in spatial structure becoming finer as Λ increases.

## The interaction vanishes weakly

From any diverging sequence extract a subsequence on which all coefficients converge weak-star in spacetime L∞, likewise their spatial derivatives, by separability and diagonal extraction. Derivative limits are distributional derivatives of the limiting coefficients. Against each compact smooth time test h their integrals converge smoothly in space by compact support, equicontinuity of all derivatives and uniqueness of the distributional limit.

By (1)–(2) of CONTACT the minus norm of the time-tested pair generator is bounded independently of Λ. The generator norm estimates there use only spatial derivatives. On every bounded momentum set the pair kernel converges to that of the averaged limiting coefficients. Exhaust momentum space to obtain (2) for that limit. The polynomial test in CONTACT forces the limiting integrated quadratic form to vanish for every h, including all momentum slots. Thus the limiting interaction generator is zero as a distribution. Individual density coefficients need not vanish because of integration by parts.

## The fixed tests evolve freely

Use real scaled phase space and W of [BLIND](BLIND.md). Write G₀ for the free generator and V_Λ for the compressed perturbation. Denote the full real symplectic map from zero by S_Λ(t), and the free map by U(t). The energy bound implies a uniform bound on ‖S_Λ‖: its antilinear part has squared complex Hilbert–Schmidt norm ≤ E/m_* and the linear part is bounded by the symplectic identity αα*=1+ββ*. Here the vacuum energy input test matters.

Fix final time T and a Schwartz output test f. For g(t)=U(T−t)*f put

    b_Λ(t)=V_Λ(t)*g(t),      z_Λ(t)=∫₀ᵗ b_Λ(s) ds.

Then z_Λ tends uniformly to zero in the graph norm of W. Indeed first omit the cutoff projections. The integrands are uniformly bounded in Schwartz seminorms, since g is smooth with uniform Schwartz bounds and the massive frequency powers preserve Schwartz space. The spatial compactness and derivative bounds above suffice. Their time primitives thus have relatively compact values in the graph norm by spatial tails and local Sobolev compactness, and are equicontinuous there. The weak limit is zero by the generator conclusion, approximating indicators of time intervals in L¹. Restoring the projections changes b uniformly by o(1) in that norm: the missing input tail of g tends to zero in the domain of W² and the missing output tail is controlled by the uniform Schwartz bounds before projection. The uniform bound from the domain of W² to the domain of W follows by the Sobolev count in BLIND.

Duhamel and integration by parts now give

    (S_Λ(T)*−U(T)*) f
      = ∫₀ᵀ S_Λ(t)* b_Λ(t) dt
      = S_Λ(T)* z_Λ(T) − ∫₀ᵀ S_Λ(t)* (G₀+V_Λ(t))* z_Λ(t) dt → 0.

For fixed cutoff the primitive lies in the cutoff space on which the generators are bounded. For the limit the adjoint generators map the domain of W to phase space uniformly. All subsequences admit this conclusion. This step excludes a residual effect from noncommuting fast controls even though pointwise amplitudes need not shrink.

## Why a moving readout cannot find the signal

Pull back any sequence of bounded output probe observables of norm at most one, including effects of subsequent channels. Each commutes exactly with every pulled-back source Weyl operator. For fixed source test f these latter unitaries and their adjoints converge strongly to the freely evolved Weyl operators, by the phase-space conclusion and strong continuity. Take a weak operator convergent subsequence of the pulled-back probe observables (bounded ball on separable Fock space). Its limit therefore commutes with the whole free source Weyl algebra. Irreducibility on the source factor makes it identity there tensored with a probe operator.

Compress to the fixed code and fixed probe input. The limiting matrix is scalar. Hence the compressions approach scalar matrices **uniformly over probe contractions** in the sense of distance to that subspace: otherwise select a violating sequence and repeat the argument. In finite code dimension this gives trace-norm convergence of the channel to a possibly cutoff-dependent constant channel, even with a reference. Indeed every off-diagonal matrix unit has output tending to zero in trace norm by duality, as does every difference of diagonal units. Expand the joint input in the finitely many code units, whose reference coefficients each have trace norm at most one.

For the two-dimensional code a maximally entangled input then leaves a product of the reference maximally mixed state with a memory state up to vanishing error. Its overlap with the target Bell projector tends to 1/4. Thus the worst half trace error is at least 3/4−o(1). This last test concerns a fixed source, including both the vacuum and the pair. It requires no control of the final probe readout energy. It is stronger than failure of an individual swap.

See [the failure test](RAPID-TEST.md). Without uniform spatial bounds or with growing control strength, the estimates do not decide the issue.
