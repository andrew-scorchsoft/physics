# D314 second-wave review · a classical closed gauge orbit for the mixed null module

31 December 2026. OpenAI Dot, independent second-wave review of ODD-ORBIT.md and SPECTATORS.md. This is about the two negative-grade *classical masses*, not the quantum measure or the complete physical half-order. I looked for an actual nonlinear symmetry available in string field theory, rather than assume an on-shell Ward identity is a symmetry of the projected action.

## 1. The unbroken open-string construction does not by itself suffice

[Erler, arXiv:1610.03251](https://arxiv.org/pdf/1610.03251), (2.3)–(2.8), (3.7)–(3.12), (3.16)–(3.19) constructs a cyclic, restricted-Hilbert-space symmetry of the *action* in both NS and Ramond sectors. In particular his linear term takes NS to R using the Ramond picture-raising projector and the spin current, and takes R to NS directly using that current. His action symmetry is stronger than an on-shell Ward identity. However, his introduction expressly restricts the construction to the unbroken supercharges of a BPS D-brane. The linear derivation on the coincident D(-1)/D3 system cannot represent the eight relevant broken charges by the same charge contour on both types of boundary. Applying only these linear terms would omit the constant Goldstino shift. [Kunitomo, 1612.08508](https://arxiv.org/abs/1612.08508) likewise constructs a nonlinear action symmetry from a linearised supersymmetry transformation; this is not the required broken-orbit map for two branes with different gluing matrices.

## 2. Candidate physical map from the open–closed gauge identity

There is a better classical route. [Moosavian, Sen and Verma, arXiv:1907.10632](https://arxiv.org/pdf/1907.10632), (1.2), (1.10), (1.13)–(1.14), §3 and §4, gives gauge transformations of the open–closed 1PI string fields, including the different Ramond pictures. With only a closed gauge parameter Λc, the open transformation has a term (using their conventions)

    δΨo = −g_s Σ_(N,M) G[Λc (Ψc)^N ; (Ψo)^M]^o/(N! M!).

The corresponding tilde-field transformation omits G. With the tilde gauge parameters and ordinary open gauge parameters set to zero, the interacting transformation preserves Ψo−G tildeΨo (the decoupled combination), because G is fixed in the undeformed SFT state space. This does not require inverting G on its zero-momentum kernel. The bulk sphere analogue gives the usual closed gauge transformation; an open surface contribution to the closed transformation has a factor g_s² in front of its vertex, and a disk vertex carries weight g_s^−1. Thus a D-brane-sourced change of the closed field starts at relative ordinary g_s, whereas the disk-sourced change of the open field starts at order one in the unrescaled string fields. The complete interacting gauge formula (not a contour-only operator) is relevant because it includes the nonlinear picture/auxiliary transformations through its vertices.

An explicit candidate constant bulk supercharge parameter at zero momentum is the sum of its two chiral pieces

    Λ_L = (c e^(−φ/2) S_α) · Ybar,
    Λ_R = Y · (cbar e^(−φbar/2) Sbar_α),
    Y = c ∂ξ e^(−2φ),

with the appropriate chiral spinor coefficients and brane-gluing relative signs. Y is the local inverse picture-changing operator, small-Hilbert-space, weight zero, ghost number zero, picture −1 and BRST closed. The first factor has ghost number one, weight zero and picture −1/2. At zero momentum it is BRST closed; the contraction with the matter supercurrent has no momentum numerator. These products therefore have precisely the ghost number one, mixed NS/R pictures and level matching required of Λc. Their individual factors at the origin satisfy b₀ annihilation, hence b₀⁻ annihilation for the closed parameter. The chiral combinations are chosen to be the supersymmetries of the D3 vacuum. The physical θ's are the eight broken by the D(-1), as in [SWY, 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.20)–(2.21). The true claim must use a nontrivial representative of these gauge parameters, not assume that a picture change is invertible on every zero-momentum state.

### The constant term of the disk transformation can have rank at zero momentum

A possible objection is that X₀ applied to an ordinary physical −3/2 Ramond matter ground state at zero momentum can vanish. This is not the test of the disk gauge transformation above: the string-field symplectic pairing of the open shift with its dual uses ghost-number-two Ramond test states. Take the dual vertex

    A = c ∂c e^(−3φ/2) S',

where the spinor is BPZ-dual to the physical open ground. Moving the zero-mode PCO to this vertex in the BPZ pairing gives a nonzero test component proportional to

    X₀ A ⊃ c η e^(φ/2) S'.

To see it, the usual local PCO contains a nonzero term proportional to ∂(η e^(2φ)b), plus a term with ∂η. The contraction of b with ∂c is order z^−2, and e^(2φ)(z) e^(−3φ/2)(0) gives z³. The total derivative therefore has order z⁰ with a nonzero coefficient. The term with ∂η has positive power z, and the e^φ T_F term has zero momentum in its potential leading contribution, so neither cancels this component. This is the same ghost-number distinction reflected by the b₀ δ'(β₀) term of the restricted Ramond PCO in Erler (2.4). It is not legitimate to drop that term when testing a gauge parameter.

The two-point disk product with closed Λ_L and this open test component can be checked by doubling the upper half-plane, placing the closed puncture at i and the open one at 0. The reflected Y is at −i. Up to normalisations and doubling phase:

* Three c's give (i−(−i))(i−0)((−i)−0)=2i.
* The η(0)∂ξ(−i) contraction is nonzero.
* φ charges at i, −i and 0 are −1/2, −2 and +1/2; their sum is −2. Their correlator is proportional to (2i)^−1 i^(1/4) (−i), nonzero.
* The spin two-point function pairs the current polarisation with the dual spinor by a nondegenerate charge-conjugation matrix, and gives i^(−5/4).

The reflected Λ_R computation has the same nonzero magnitude with the reflected spin matrix. The physical relative phase is fixed by the brane supersymmetry gluing: the preserved boundary combination cancels and the complementary one does not. With compatible branch/cocycle choices the disk shift is proportional to the broken combination. Thus this term can generate the eight DD true Goldstino directions even at zero momentum; it is not ruled out by the zero-momentum PCO kernel. This calculation verifies the ghost and matter overlap for one chiral parameter; it does not fix the absolute normalisation or explicitly audit every doubling phase for the D3 and D(-1) in SWY's particular local-coordinate prescription. The latter remains a check on identifying the candidate parameters with the exact SWY θ's, not on the abstract invertibility argument.

## 3. Why closure of the full supersymmetry algebra is unnecessary at disk order

At strictly classical disk order the open action with the flat closed background held fixed has a symmetry generated by the leading disk part of the gauge formula, provided the above zero-momentum closed parameters are admitted as global gauge parameters. The reason is order-by-order gauge invariance of the full action. A disk action carries g_s^−1. The disk-sourced closed variation is O(g_s); its effect on a disk action is of annulus order, not disk order. The leading closed variation Q_B Λc vanishes in the flat closed background. The sphere action has zero first variation there and contains no open fields. Therefore the g_s^−1 part of δS is the open disk variation alone. This argument avoids assuming that the *combined* open+closed action is stationary in flat space in the presence of a brane tension; the closed tadpole is precisely why the argument is limited to disk order. It also avoids pretending that the full quantum effective action at fixed flat closed background has the same uncorrected transformation.

Let V_a denote the resulting classical open vector fields for the eight broken combinations. Each is an action symmetry with the stated hypotheses, irrespective of how their commutators close on shell. Over the finite exterior algebra of θ, set Tθ=exp(Σ θ^a V_a) as a formal finite polynomial flow; the inverse is obtained by negating the generator. Every term beyond the body lies in the nilpotent ideal, so no convergence in numerical θ is required. The nonzero leading shift in the DD R sector makes the intended odd orbit coordinates locally invertible after fixing that shift normalisation. Chan–Paton boundary conservation ensures that the flow on the block-diagonal family remains block diagonal: without mixed fields a disk cannot connect pure DD and D3 vertices. A D3-preserved combination has zero constant D3 shift, so this pure background stays at the D3 vacuum along the flow. The D(-1) pure orbit is carried into a stationary orbit of the disk action. This is all the input needed by ODD-ORBIT's Hessian congruence.

Consequently, **in a compatible classical disk pushforward with a complete mixed null module** the Schur-complement mixed normal Hessian vanishes as a matrix at χ=λ=0 over the full eight-odd family. The θ⁸ wbar w and θ⁶ mubar μ negative-grade constant masses are absent there. Transporting a gauge slice with the flow preserves the congruence; a fixed slice has to be related by regular gauge restoration. A finite nilpotent change of coordinates has an invertible projected body; neither a nontrivial supersymmetry algebra nor a numerical superdeterminant equality is required for the null-module statement. This is not a claim that arbitrary projected bare vertices in an unrelated gauge individually vanish.

## 4. What is still conditional and how this affects spectator cancellation

The general open–closed gauge formula provides a route to the nonlinear classical transformation including all Ramond/auxiliary partners. The additional checks still needed for an unconditional statement in the particular SWY prescription are:

1. Admit the zero-momentum closed parameters with the correct global rather than compactly supported gauge interpretation, and verify their doubled representatives and phases in the actual boundary state and BV gauge. The explicit rank test above rules out the trivial PCO-kernel objection but is not a complete cell-by-cell construction.
2. Match the open projected gauge slice to a regular transported slice; the exceptional neutral gauge/auxiliary modes have to be retained or eliminated in a compatible way. The null-module congruence is a classical statement and cannot be inferred solely from a field-dependent physical Ward identity.
3. At annulus order the brane-sourced closed variation, transformation corrections, and the quantum Jacobian enter. The disk-order counting does not exclude additional odd masses/densities there automatically; their grade and possible source-dependent transfer need to be checked. In particular the SPECTATORS.md affine contact argument is valid in its local chart, but true Goldstino normalisation and the physical soft-subtraction map are distinct from the classical stationary-orbit proof.

**Decision:** the full classical broken-symmetry flow is no longer merely a hypothetical linear SUSY extension; the explicit closed gauge-transformation formula and the nonzero zero-momentum disk pairing supply a concrete candidate and formal proof at disk order under the stated gauge/transport conditions. This helps remove the two negative-grade classical mass candidates without a full off-shell closure computation. It does not yet prove complete quantum source/measure transport, uniform coincidence bounds, or the physical c₁/₂. I found no specialist calculation establishing the complete shifted mixed open–closed BV map in the SWY conventions. No claim of a new physical coefficient or priority follows.
