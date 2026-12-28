# D141. The interference signal itself

28 December 2026. **Claim.** With the assumptions of [PAIR-BLIND](PAIR-BLIND.md) the entire probe channel is within O(1/log Λ) in diamond norm of the channel always returning its vacuum-input output. Even the vacuum–pair *interference* can attain this order for a suitable fixed pair. Here is a second derivation using full vacuum contractions. PAIR-BLIND gives the stronger optimal error conclusion for any specified bandlimited pair of one species, allowing a suitably chosen equal-mass probe and profiles.

Use its notation. In the vacuum expectation of any nested commutator of B with input annihilators or creators replace every field by the corresponding −d or −d†. First take B a finite linear combination of pulled-back probe Weyls. The derivations commute since all commutators of linear fields are scalar, so any A entry can be moved innermost and kills B. These manipulations hold on vectors smooth for the number operator, preserved by individual Weyls. After expansion both sides are finite sums of matrix elements of B between fixed finite-particle vectors, hence extend to all bounded probe operators by weak density of the Weyl span. No arbitrary readout has to preserve a field domain. For n≤4 the absolute value is therefore at most C times the product of the n corresponding s's by the usual sector bounds.

The cross term uses the double commutator against B since annihilators on the right kill Ω. Hence it costs at most C ∑ |c_ij| s_i s_j ≤ C ‖s‖₂². For the pair diagonal use the vacuum expectation of a_i a_j B a_k† a_l†. Commute each left annihilator past B, contracting it with a right creator or leaving its derivation on B. Move any surviving creators left, giving minus their derivations. Two contractions give the vacuum expectation times the pair norm squared after summation. One contraction gives four terms of degree two in derivations. For instance contracting i with k costs at most

    C ∑_i (∑_j |c_ij| s_j)² ≤ C ‖s‖₂².

The term with no contractions costs at most C ‖s‖₂⁴. Pass from finite matrices to general pairs in norm. Trace duality and the four reference blocks give the claim as in PAIR-BLIND.

For the example choose a fixed probe displacement D(g) with nonzero first-order pullback onto the source band as in [SHARP](SHARP.md), using the nonzero cross-species block and real complexification. Write the pulled-back Weyl as D(h). The projection of h to the source band is εu+O(ε²) for a fixed u≠0, with ε=1/√log Λ and ‖h‖ bounded. Take the code pair to occupy u/‖u‖ twice. Normal ordering gives

    |⟨pair|D(h)|Ω⟩| = exp(−‖h‖²/2) |⟨u/‖u‖,h⟩|²/√2 ≥ c ε².

Replacing D(h) by its Hermitian part leaves this element unchanged by even parity. Thus a comparison of opposite-phase superpositions distinguishes the two inputs at this order, choosing the phase to expose the matrix element. The binary readout of PAIR-BLIND can use this signal. It measures and prepares, so the matching improvement over 3/4 error does not witness entanglement transmission.

**Credit.** The pair power is familiar from [Ivan, Sabapathy and Simon, (4.11)](https://arxiv.org/pdf/1012.4266) for a single quantum-limited attenuator. [Sacchi, (17)–(19)](https://arxiv.org/pdf/quant-ph/0505183) gives the orthogonal unitary discrimination calculation. Here the issue is a uniform rate for the entire field probe without assuming a passive loss channel. No positive quantum capacity, signal rate per spacetime volume or measurement of gravity follows.
