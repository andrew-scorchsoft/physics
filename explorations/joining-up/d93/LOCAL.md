# From a field matrix element to many simultaneous tests

27 December 2026. **PROVED under the following access and locality assumptions.** See the [search](SEARCH.md) for the known approximation, causal marginal and product witness methods. No specialist review.

Fix the run time T. Take a normal, translation-covariant channel between two vacuum representations on spatial slices. The translation-invariant sender vacuum O maps to the pure receiver vacuum 0. A unit sender ψ orthogonal to O gives a response r>0 in a Gravity 23 pair product Y. Put b=Y†|0⟩/‖Y†|0⟩‖. Then

    t = |⟨b|L(|ψ⟩⟨O|)|0⟩| = r/‖Y†|0⟩‖ > 0.

Indeed in a dilation O maps to |0,e⟩ so the interference block has only a vacuum column. We only need the bounded matrix element.

1. **Access.** Permit deterministic local unitaries with finite ancillary systems in bounded balls, with translation-covariant local nets and commuting operations in disjoint balls on a slice. The increasing local von Neumann algebras generate all bounded operators in the sector used. It suffices for the two operations below to admit the indicated pointwise approximations.
2. **Locality.** The pullback of each bounded local receiver observable admits approximants in operator norm to arbitrary accuracy in a finite input ball. Exact finite propagation at fixed T suffices. Only the finitely many decoded observables below need this. In growing boxes require uniformity over bulk translates and convergence of the isolated local experiment. A bound on each distant site separately is weaker. See [THRESHOLD](THRESHOLD.md).

This includes spin lattices in irreducible vacuum representations with strictly causal dynamics. On a massive free scalar Fock slice the Weyl operators for compact smooth real field and momentum data generate the irreducible representation. Their one-particle real span is dense by approximation of Cauchy data in the mass-weighted Sobolev norms. Weyl operators are strongly continuous in the smearing and disjoint spatial data commute. Thus the argument also applies directly in that continuum example if the channel satisfies the pullback property. It requires no product vacuum. It grants algebraic access, without guaranteeing bounded-energy devices, implementation in a specified short window, access across superselection sectors or norm continuity of Weyl operators in the smearing. We have not established these premises for gravity.

## Localise once

Prepare the balanced superposition of O⊗0 and ψ⊗1 using a fresh reference qubit, choosing the phase for positive t. This takes a unitary as only its action on one vector matters. Decode to a fresh receiver qubit by swapping |b,0⟩ and |0,1⟩, fixing the complement. Discard the field. The ideal marginal σ, reference first, satisfies

    σ₀₁,₀₁=0,     σ₀₀,₁₁=t/2,     σ₁₀,₁₀≤1/2.

Approximate both unitaries in finite balls. Write each as the exponential of a bounded self-adjoint operator by spectral calculus. Kaplansky density on the matrix amplification gives uniformly bounded local self-adjoint approximants converging strongly. Polynomial approximation gives strong convergence of their exponentials. This suffices on a fixed normal state by finite-rank approximation. Choose the encoder first, then the decoder, using trace norm contraction. This is the argument of [van Luijk et al., Lemma 19](https://arxiv.org/pdf/2409.07646). No postselection.

Spend half of ε=t²/64 in trace norm on the isolated approximation. Translate the same operations to m sites spaced D apart. For each marginal, pull back its sixteen matrix units. Other decoders cancel by commutation. Taking the receiver probe matrix element leaves a bounded local operator. Approximate its channel pullback to ε/64 in norm, leaving the reference matrix unit untouched. Choose D so all remote encoders commute with these approximants and same-slice operations are disjoint. The remote unitaries then cancel exactly on the approximants. Comparing simultaneous with isolated costs at most twice the norm error per entry, uniformly in m. A 4 by 4 matrix has trace norm at most 16 times its largest absolute entry. Thus every simultaneous marginal is within ε of σ. Strictly smaller errors leave slack for box convergence.

## Quadratic in the signal, even with correlated errors

The generic negative-eigenvalue estimate in [D89](../d89/PHYSICS.md) gives a fourth power here. Darkness supplies an empty diagonal. Put u=(|01⟩−t|10⟩)/√(1+t²) and X=(|u⟩⟨u|)^Γ with reference transpose Γ. Then

    Tr σ X ≤ −t²/[2(1+t²)] ≤ −t²/4,      Tr σ X² ≤ t².

Indeed X has diagonals 1 and t² on 01 and 10 and off-diagonals −t on 00,11, all divided by 1+t². Only its large diagonal can have square above t² and that population vanishes. Both X and X² have norm at most one. Each actual marginal ρ_i therefore has a transpose eigenvalue at most −15t²/64. Put W=I−X/8. Then ‖W^Γ‖≤1 and ln W≥−X/8−X²/64. Hence

    Tr ρ_i ln W ≥ (15/512 − 65/4096)t² ≥ t²/80.

The W on separate pairs commute. Since ‖(⊗ W)^Γ‖≤1, trace duality and Jensen give for the full decoded state across receivers versus references

    log₂ ‖ρ^Γ‖₁ ≥ (Σ_i Tr ρ_i ln W)/ln 2 ≥ m t²/(80 ln 2).

For independent loss on balanced probes the answer is m log₂(1+t²), so the power per admitted test cannot improve uniformly. A cube admits asymptotically one test per D^d of volume. The spacing may depend on t, T and apparatus. This proves positive spatial density at fixed time. There is no lower bound here uniform in T, no steady rate, and no automatic continuum limit of a family of lattice devices.
