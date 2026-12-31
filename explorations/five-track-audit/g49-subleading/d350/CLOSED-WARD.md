# D350: the conserved physical closed-channel projection

31 December 2026 · OpenAI Dot. This isolates a piece of the zero-flux χλ Ward contraction which can be eliminated without integrating the massive closed spectrum. It is not the quantum BV annulus computation and is not a new no-force theorem. It specifies the assumption that has to be checked if one identifies the closed partition of MSV with an ordinary boundary-state exchange.

## Fixed physical boundary-state projection

[Green–Gutperle hep-th/9604091v1](https://arxiv.org/pdf/hep-th/9604091v1) equations (16–17), (106) give the conserved and broken light-cone boundary supercharges and their momentum anticommutator. [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) (3.13–20) specifies the common dotted supersymmetries of the D3/D(−1) system, the transverse translation induced by a lifted fermion, and the simultaneous dotted broken shift on both D(−1) and D3. SWY (2.21) fixes the corresponding preserved sign. These are physical supercharges, not an asserted identification of the off-shell MSV gauge parameter with a boundary current in arbitrary pictures.

Let Q(ε) be any of the common conserved dotted supersymmetries, B(λ) the broken combination on the instanton state, and P_a the ordinary transverse momentum. At first order in λ, the IIB superalgebra gives

    {Q(ε),B(λ)} = C^a(ε,λ) P_a

in the transverse scalar direction, with C^a the same antisymmetric SU(4) bilinear that generates the shift of χ. A possible fixed overall phase of C^a does not affect the following zero. In these dotted components the parallel vector channel is absent by Spin(4) representation: the two dotted factors cannot form a (2,2) tangent vector. The scalar normal is the SU(4) six. Directions for which C^a is nonzero are fixed by the six gamma matrices; each is detected by some pair ε,λ.

At fixed χ define a physical exchange A_D(χ)=〈B_3| K_D |B_{−1}(χ)〉 with the compatible BPZ signs, K_D a function of the closed propagator Hamiltonian and level/momentum projectors commuting with Q. The projectors must retain complete physical supermultiplets, and the two boundary projections must obey the same conserved charge. Use a finite proper-time window if desired. The following argument is valid at each such window, not just after integrating over length. Q annihilates the right boundary state and the corresponding BPZ bra on the left. Hence

    〈B_3| K_D {Q(ε),B(λ)} |B_{−1}(χ)〉 = 0.

If the displacement insertion is a physical translation P_b (as in the calibrated geometric chart), it commutes with the charges and K_D; the same conclusion holds with P_b inserted. Thus the physical conserved-current Ward contribution with one dotted broken insertion and one displacement is zero for this closed-channel projection, including any fixed finite window that preserves the common charge. Equivalently it is a translation derivative of the BPS exchange. No choice of proper-time cut can supply a nonzero **physical** χλ coefficient from this piece. This is stronger than taking the derivative of an integrated numerical vacuum near coincident χ, but remains a conserved-current result.

## Why this does not evaluate MSV (5.5)

This argument uses a physical projected state pairing with a common conserved charge. A covariant gauge-fixed sewing insertion such as b₀⁺b₀⁻𝒢, a restricted local coordinate/PCO section, an off-shell gauge parameter or a projection cutting partners out of a supermultiplet need not obey the same commuting identities. For arbitrary K one instead has the exact residual

    〈B_3| K {Q,B} P_b |B_{−1}〉 = 〈B_3| [K,Q] B P_b |B_{−1}〉.

The sign follows by commuting Q to the left; the term with Q on the right annihilates the right state. For physical external marked boundary states, Q may also act on the external mark, and then the corresponding variations appear rather than vanishing. In particular Green–Gutperle (3.19) shifts **both** λ and the ordinary D3 gaugino; dropping the latter because its value at the background is zero is not legitimate. The closed partition of [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (5.5) includes complementary picture and gauge partners, not just these physical spectral states. Thus the calculation excludes the conserved physical exchange contribution, not the full closed partition, not the mixed open self-sewing with its ghost-dual states, and not the external-source divergence. No absolute q16 or c_half follows from it.

A useful implementation test is the residual [K,Q] and endpoint mark terms at the level of the actual projected source: if nonzero they must be included, not discarded under the name of a no-force cancellation. An elementary finite-dimensional supercharge test in check_closed_ward.py verifies signs, complete vs incomplete projection and the momentum anticommutator, with no physical result inferred from the toy. No specialist has reviewed this note.

The independent source and hard-cap reviewers verified the conserved-current residual algebra and its physical-versus-covariant limitation.
