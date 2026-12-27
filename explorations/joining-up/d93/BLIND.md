# D93. A packing criterion and a sharp obstruction

I used the D93 question and D89's PHYSICS note, without seeing the proposed solution. The failure test was whether arbitrarily small influences from individual sites could collectively erase every extensive encoding, including correlated encodings.

## A local approximation suffices (PROVED)

Consider boxes with N = L^d sites and fixed run time. Work first with a translation invariant preparation, evolution and readout protocol, or with bulk translates satisfying uniform bounds. The receiver ports must admit **one joint readout** to distinct qubits, with each single readout unchanged when the other outputs are discarded. The input has independent reference qubits. Each preparation is a deterministic local channel acting on its own finite block and adjoining a reference. It may act on a correlated background. Equivalently one can use a tensor product of independent sender ports prepared from blank local factors.

For one isolated port encode the balanced Bell state between a reference and the vacuum/pair code. Write t for the logical channel's matrix element ⟨b|E(|pair⟩⟨vac|)|0⟩. With a dark vacuum the partial transpose on the reference has a principal block on |0,b⟩ and |1,0⟩ equal, up to phase, to

    (1/2) [[0, |t|], [|t|, q]],     0 ≤ q ≤ 1.

For |t| ≥ τ > 0 its lower eigenvalue is at most −g, where

    g = (sqrt(1 + 4τ²) − 1)/4.

This follows by rationalising the negative eigenvalue or differentiating in q. Choose the rank-one direction P in that block and set A = P^Γ. Its operator norm is at most one. An isolated approximation error in expectation ≤ g/4 still leaves a gap 3g/4. Only this isolated expectation needs to be approximated when replacing the ideal ports with physical finite blocks. A uniform gap or a fixed bulk limit with a strict gap matters. A nonzero amplitude that vanishes in the growing boxes is insufficient.

Pull A back through the readout and evolution. Assume a ball of fixed radius R about the port admits an approximant B supported there and on its own reference, with error in expectation ≤ g/8 both on the isolated preparation and on every allowed simultaneous preparation, uniformly in L. Operator norm approximation suffices. If the preparation blocks of all other ports miss this ball, their adjoints leave B unchanged by unitality. Hence the two expectations of A differ by at most g/4. Choosing a fixed spacing h larger than R plus the preparation radius and larger than the diameters needed for disjoint operations gives m = (1/h^d + o(1))N ports on a regular grid. Each joint marginal has a negative eigenvalue at most −g/2. D89's product test gives

    liminf log₂ ‖ρ^Γ‖₁ / N ≥ g²/(16 h^d ln 2).

The counting assumes a negligible boundary strip. One can equally pack a fixed positive fraction of good centres by the greedy algorithm, losing at most the number of lattice sites excluded by one centre. Strict causal cones make the approximation exact, and any uniform vanishing ball error works irrespective of its decay exponent. The proof never sums the errors of the different output tests. Postselecting the other preparations would spoil the unitality step.

## If only one remote change is controlled (PROVED)

Suppose toggling a preparation at x changes the chosen witness at y by at most C |x−y|^(−α) in the presence of **any configuration** of the other preparations. A bound evaluated only on the empty background need not do this. On a grid of spacing h, telescope the changes. In the maximum norm the total is bounded by

    C h^(−α) Σ_{k≥1} [(2k+1)^d − (2k−1)^d] k^(−α).

Thus α > d suffices, choosing h large enough to make the sum ≤ g/4. Equivalent fixed norms only change C. The summation dimension is the dimension in which one places independent centres, e.g. d spatial dimensions in a fixed run. A tail estimate on a field amplitude is not automatically a bound on this witness.

## Sharpness of this second criterion (PROVED)

For 0 < α ≤ d take a qubit per site (one denotes the logical pair). Sample independent undirected edges ij with probabilities

    p_ij = 1 − exp(−c |i−j|^(−α)),    c > 0.

Measure the commuting projectors n_i n_j on all sampled edges, with n = |1⟩⟨1|. Record the flags before changing any qubit. Reset both endpoints of every positive flag to zero, then discard the records and graph. This defines a trace-preserving channel. It acts as the identity on the entire vacuum and one-excitation subspace, including coherences.

For a fixed graph, the Heisenberg image of a one-site observable at i depends only on i and its neighbours. To see this, first pull it back through the resets for each flag string. Only incident flags matter. The projectors for nonincident edges commute with the observable and all incident projectors, so summing over their outcomes removes them. Consequently an arbitrary deterministic operation at one remote site j changes the averaged expectation of a norm-one observable by at most 2p_ij, even with a reference and arbitrary input correlations. In fact, comparison to turning off edge ij gives a local approximant independent of j with norm error at most 2p_ij. This estimate is uniform in every other operation.

Nevertheless, for each sampled graph G the receiver support is spanned by independent bit strings. Every computational basis component with both endpoints occupied on any edge flags that edge and loses both endpoints. This holds for superpositions by linearity of each measurement branch. If D(G) denotes the number of independent sets then each conditional output has partial-transpose trace norm at most D(G) across receiver versus arbitrary reference. For a pure state this is the square of the sum of Schmidt coefficients, bounded by the Schmidt rank. Convexity extends it to mixed states. Therefore

    ‖ρ^Γ‖₁ ≤ E D(G) = Σ_{S⊆Λ} exp(−c Σ_{i<j in S} |i−j|^(−α)).

For completeness, fix 0 < ε < 1/2. Sets of size < εN contribute at most 2^(N H₂(ε)) by the binomial entropy bound. Use the maximum norm. For each dyadic sidelength ℓ ≤ L, split the box into at most 2^d N/ℓ^d cells of side at most ℓ. For |S| ≥ εN the number of unordered pairs in a common cell is at least

    (ε² N ℓ^d / 2^d − N)/2 ≥ ε² N ℓ^d / 2^(d+2)

once ℓ^d ≥ 2^(d+1)/ε², by Cauchy–Schwarz. Multiply each count by ℓ^(−d) and sum over the eligible scales. A pair at distance r can contribute at most r^(−d)/(1−2^(−d)) in total. The energy in the exponent thus exceeds a positive ε-dependent constant times N log L for all large L, since r^(−α) ≥ r^(−d). Even all 2^N dense subsets together contribute o(1). Taking L to infinity and then ε to zero gives

    sup_inputs log₂ ‖ρ^Γ‖₁ / N → 0.

The graph is hidden from the sender. This channel defeats even unrestricted joint encodings. It is a long-range noise model, with no uniform approximation by a bounded causal region. It only disproves the inference from individual influence bounds in the nonsummable regime. It does not disprove finite-speed locality.

## A bosonic check where square tails suffice (PROVED)

Here is a class in which operator norm continuity of the Weyl operators would be the wrong assumption. Use lattice Fock space over site modes, product vacuum, and passive linear propagation, so the pullback of a Weyl displacement W(z) on k fixed output modes is W(Fz), where F is a one-particle isometry. Assume

    η(R) = sup_boxes,ports ‖(1−Π_R)F‖ → 0

for projection Π_R onto the input ball. On an infinite translation invariant lattice this is ordinary square summability of k columns, with uniformity in finite boxes needed separately. A bounded finite-range one-particle generator H at fixed time T supplies that uniformity even for periodic boxes. For output radius b and hopping range a the exponential series gives η(R) ≤ Σ_{n>(R−b)/a} (|T| ‖H‖)^n/n!, with a uniform bound on ‖H‖. A pointwise column bound C(1+r)^(−β) suffices for β > d/2.

Use disjoint sender blocks, each in a vacuum/pair code entangled with its own reference. Independent blocks have zero field mean and at most two particles each, so the full one-particle density matrix is block diagonal and bounded by 2I. In any purification ψ of the preparation this gives

    ‖(W(u)−I)ψ‖ ≤ ‖(a†(u)−a(u))ψ‖ ≤ (√3+√2) ‖u‖.

The first inequality follows by integrating the displacement group, and the second uses the commutator and the density bound. Orthogonality factors W(Fz) into the inside and outside displacements. Dropping the outside factor changes any expectation, even multiplied by a reference contraction, by at most (√3+√2) η(R) ‖z‖.

Read out the vacuum and a fixed two-particle vector in the k modes, resetting the orthogonal complement to logical vacuum. Its adjoint maps qubit matrix units to combinations of the identity and finite number-state matrix units. Each such matrix unit is a weak integral of W(z) with a polynomial times Gaussian weight, of finite absolute first moment. One way to see this is to start with

    |0⟩⟨0| = π^(−k) ∫ exp(−‖z‖²/2) W(z) d^(2k)z.

Normal ordering and Gaussian integration give the vacuum projector on coherent-state matrix elements. Multiplication on the left by creations and on the right by annihilations produces the other units. The identities ∂_z W = (a†−z*/2)W and ∂_{z*}W = −W(a+z/2) in each mode allow integration by parts, leaving polynomial times Gaussian weights. The preceding expectation estimate integrates to a uniform constant times η(R) for the whole witness. This verifies the ball hypothesis with unbounded local occupation numbers. The square-tail gain exploits the special input covariance and linear dynamics. It does not follow from a one-site influence bound alone.

## What remains open

A positive physical density through a continuum limit needs a uniform isolated gap, bounded physical spacing and the approximation estimates at that spacing, all independent of the regulator. A bound per lattice site can vanish as the lattice spacing tends to zero while the bound per physical volume stays positive. Conversely a fixed-time lattice bound with constants diverging in physical units gives no such conclusion. The linear example leaves open the corresponding estimates for interacting continuum fields, in particular the physical implementation of simultaneously localised positive-frequency pair preparations and compatible dark readouts. The argument gives no gravity prediction.
