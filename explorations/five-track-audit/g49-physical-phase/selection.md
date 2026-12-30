# What supersymmetry selects

This is a second test of the sign in the [conditional result](README.md). It never uses the integrated value. Fix the bosonic polynomial of SWY (4.11–13) at zero FI and C=1 in the matched real coordinates. Assume the only freedom in the fermion pencil consists of six nonzero complex multipliers relative to the sampler, in the order

    θθ, λλ, θλ, μμ̄, λμ, λμ̄    ↦    a, b, c, f, g₁, g₂.

This holds for scalar convention changes of the specified tensors. General additional colour structures or interactions are outside this statement.

## A restricted equivalence

**Within this family**, the following three conditions are equivalent.

1. A constant rescaling of each of the four odd species takes the pencil to the sampler.
2. Both ℓ=ab/c² and q=fc²/(ag₁g₂) are one.
3. There is a nonzero constant matrix L and polynomial R giving the variational identities for δx=Lψ, δψ=R(x).

To see the first equivalence, set old fields equal to new fields times u,v,r,s respectively, with au²=cuv=g₁vr=g₂vs=1. The two remaining coefficients are bv²=ℓ and frs=q. Condition 1 transports the known Ward variations and gives 3. Conversely, varying the action S+ψᵀMψ/2 gives the exterior cubic identity and MR=Lᵀ∇S up to the sign convention of R. Generic invertibility of the linear pencil forces R quadratic by degree. The [characteristic-zero obstruction](../g49-finite-fi/PHASE-TEST.md) gives 2.

In brief, after the polynomial rescaling in that proof the six bosonic sectors have weights (ℓ²,ℓ²q,ℓ²q²,1,ℓ,ℓq). Relax the six multiples of L to six independent unknowns. The exterior rank is at least 3160 out of 3168 per copy. Requiring zero third differences for the solved quadratic R on three affine lines contributes at least 40 further pivots on the 48 surviving parameters. A nonzero minor modulo a good prime witnesses a nonzero minor over the Gaussian rationals. The eight independent diagonal solutions over characteristic zero exhaust this bound, hence the six multiples agree. The first, fourth, fifth and sixth weights already force ℓ=q=1. [susy_scope.py](susy_scope.py) repeats the necessary rank checks with prime 4001, i mapped to 899 and seeds 1035, 4411 and 4746. This shares the earlier elimination code.

For the two orientations of the transverse Clifford tensors the coefficients are (iz,iz,−i,i,i,i) with z=±1, up to the common matter sign. They give (ℓ,q)=(1,z). For the direct (4.11) reading a=−1, b=1, c=κ, f=g₁=g₂=i with arbitrary nonzero bispinor scalar κ. Then ℓq=−i. Reversing the suppressed λλ contraction gives +i. Both fail irrespective of κ. This excludes the indicated polynomial symmetries and congruences, without proving inequality of integrals.

**Measure caveat.** The determinant is u²⁴v³²r⁸s⁸=a⁻⁴c⁻¹⁶(g₁g₂)⁻⁸. The top form transforms by its inverse. Multiplying all blocks by 2 preserves both invariants and changes the determinant to 2⁻³⁶. The oriented representative in the main note has determinant one. At k=1 saturation requires four factors of each mixed coupling, so the calibration (3.3) constrains their product to the fourth power. It cannot determine the non-Abelian adjoint coefficients. [susy_reduction.py](susy_reduction.py) checks these scalar reductions and closure on the bosons for the two explicit generators. No claim about full off-shell closure is needed.

## Physical premise and its limits

[SWY](https://arxiv.org/pdf/2602.21281v1) §4 invokes dimensional reduction. [Dorey, Hollowood, Khoze and Mattis (DHKM)](https://arxiv.org/pdf/hep-th/0206063), (10.64–66), give linear variations of bosons and curvature, auxiliary or covariant derivative variations of fermions at finite coupling. In zero dimensions the derivatives become commutators or multiplication by χ. The derivative of the action in the auxiliary direction vanishes on its algebraic solution, quadratic in bosons. The longitudinal translation and its trace partner decouple, and the trace of an adjoint commutator vanishes. These operations explain the required form of the variation.

There is also a leading-order argument. Assume analytic unbroken variational symmetry of the same action, with no constant odd-field variation and a nonzero linear variation of the retained bosons. Give x and ψ weights 2 and 3. The leading quartic and Yukawa terms have weight 8. A possible δψ linear in x would give M R₁=0 at weight 7, impossible by generic invertibility unless R₁=0. At weight 9 only Lψ and R₂ contribute. Higher-weight corrections cannot repair the failed identities under these assumptions. Counting supercharges alone does not prove the premise. Inferring the premise from the sampler and then using it to identify the sampler would be circular.

**Counterexample if the potential floats.** Write S_h=S₀−αh·T+β|h|² with T the trace moment. In the verified finite-h polynomial identity take the gradient at fixed h, then substitute h(x)=−2κT(x)/α. This yields the gradient of S₀+κ|T|² with the same L and a quadratic R after substitution. The exterior cubic is unchanged. Thus an independent central double trace escapes the criterion. The extra-sector numerical rank in susy_scope.py is only a diagnostic. The substitution supplies the exact counterexample.

## Independent ADHM comparison

For DHKM (10.69–70), (A.14–18), use J=diag(1,1,1,−1) on the internal indices. With kinetic scales one and gauge multiplier four at C=1, the transverse and longitudinal axes of the sampler are (χ₃,−χ₁,χ₅,χ₆,χ₂,−χ₄) and a′ in DHKM coordinates. Take V=Ew*. Moving λ to the front costs an odd swap. Reordering the mass term swaps both odd species and antisymmetric internal indices. Lowering the first λ and second M′ gives opposite signs. The resulting ratios are (−1/4,4,−i,−1/4,i,i). The substitution

    (M′,λ,μ,μ̄)_D = (2iJθ,Jλ_sampler/2,−2iJU,−2iJV_f)

gives both invariants one. [dhkm_coefficients.py](dhkm_coefficients.py) checks the full fermion pencil. The determinant is 256, so this map supplies no absolute SWY normalisation.

For Hermitian χ, the printed positive commutator square in (10.70a) has the opposite sign from the stable energy suggested by (10.50), (10.53). Even granting the stable sign, with ordered indices (10.59) gives D_mn=iη̄ᶜ_mn Dᶜ and −D_mn²/2=2D². Eliminating 2KD²−iD·M yields M²/(8K). For overall factor A, relative gauge factor K and real scalings p on (a,w) and q′ on χ, matching the mixed kinetics and transverse energy requires Ap²q′²=1 and AKq′⁴=4C. The moment coefficient Ap⁴/(8K) then equals 1/(32C), half the required 1/(16C). See [normalisation.py](normalisation.py) and DHKM footnote 79.

In the six-sector proof multiplying the whole moment square by d and the χ quartic by t changes the weights to (dℓ²,dℓ²q,dℓ²q²,t,ℓ,ℓq). Equality forces q=1, ℓ=t and dt=1. At d=1/2 neither t=1 nor t=−1 works. Thus the DHKM equations support the fermion phases and transformation type, but the literal normalised full reduction still needs a convention or coefficient reconciliation.
