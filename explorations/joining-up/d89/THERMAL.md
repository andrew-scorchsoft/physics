# A faint background can change the joint answer

**PROVED.** Finite-volume channels, ordinary one-use reference negativity E. Temperature here just describes geometric mode populations. No locality, thermal equilibrium, energy conservation or consistency of a family of runs under composition is assumed.

## One quantum in any of m modes

Retain input vacuum O and the one-particle modes i=1,…,m. Replace other sectors by O after a projection (forget the outcome). Let P be a product of geometric states of mean n>0, ratio t=n/(1+n), and U a purification. Map O to U and i to a_i† U/√(1+n). These are orthonormal because the means vanish and Tr P a_j a_i†=(1+n)δ_ij. Before this isometry apply loss to vacuum on the input code with survival η=r²/(1+n), 0<r≤1. Tracing the environment gives

    O,O  ↦ P
    i,O  ↦ √η a_i† P/√(1+n)
    i,j  ↦ η a_i† P a_j/(1+n) + (1−η) δ_ij P.

The response to every normalised wave packet is r. Vacuum glow is mn. The stimulated packet has excess mean η(1+n)=r² (the expectation of (N+1)² in the geometric state divided by 1+n, minus 1+n, is n, so the excited occupation before mixing is 1+2n). Orthogonal packets keep their vacuum populations. The channel commutes with passive rotations, hence with spatial translations for a momentum band.

**The global ceiling is independent of m**:

    E ≤ max(0,r²/n−1).

Indeed form the unnormalised input-transposed Choi matrix, with row 0, column i equal to the i,O output above. Sandwiching the following array by the same P^½ on all entries gives precisely that matrix:

    [ I                           √(η/n) a_i†                         ]
    [ √(η/n) a_j                  (η/n) a_j a_i† + (1−η−η/n) δ_ji I  ].

Use P^½ a_i†=√t a_i† P^½ and the commutator. The array without the last diagonal correction is a positive column times its adjoint. Geometric tails make the sandwiched products trace class, so finite-number quadratic forms suffice. Adding max(0,r²/n−1) times the Choi matrix of the operation measuring the excited sector and preparing P thus restores PPT. Every pure reference input is a local filtering of the unnormalised Choi vector on its input index (conjugate the filter after transposition). The added positive term then has trace at most that coefficient. This bounds the negative sum, also for mixtures. Where n≥r² the channel is PPT. Below it Gravity 23's one-cell inequality already rules out PPT. Equivalently this example is loss followed by a quantum-limited amplifier on a restricted code. We do not claim a new amplifier threshold.

For equal input and output mode labels [FIELD](FIELD.md), (3) for singles reads (1+2E)(1+mn)≥mr². For m large and n small the upper and lower bounds match within a factor approaching two when mn→∞ and n→0. Thus the obstruction is quantitative. [blanket.py](blanket.py) constructs the isometry's Choi matrix and checks the repaired transpose with a Fock cutoff. In that check b=Tr P a a† replaces 1+n, and the ceiling is [η/(tb)−(1−η)]₊ because the truncated commutator is at most I. An independent construction with fixed total number appears in [BLIND](BLIND.md).

**Credit.** See [Jochym-O’Connor, Brádler and Wilde, §2.1](https://arxiv.org/pdf/1103.0286) for the multirail amplifier on the one-particle sector and [Holevo, (36)](https://arxiv.org/pdf/0802.0235) for the corresponding full attenuator threshold. Our use is the uniform ceiling including coherences with the vacuum, then the density counterexample.

## A field and real pairs

Use the momentum modes in a ball of radius BΓ in the periodic cubes of FIELD. Take a massive free field with two internal scalar components. Pick a compact packet of each component in the receiver, and their copies for the sender pair. Choose B large enough that all transformed supports fit. Apply the channel above independently on the two components with respective amplitudes r₁,r₂ and equal n. Then the pair response is r₁r₂ at every boost and turn. The excess heat on g is r_g². The joint vacuum count is 2mn. Extra modes are discarded on input and left in vacuum on output. No separate sender particles are measured within the retained sectors.

The ceiling remains independent of m even on entangled inputs across components. To see this, write each output-transposed map as a difference of CP maps using the repair above (full transposition of the Choi matrix changes input to output transpose). The negative map has trace at most e_i=[r_i²/n−1]₊ on any state and the positive one at most 1+e_i. In the product only the two mixed signs can contribute negatively, with total trace at most e₁(1+e₂)+e₂(1+e₁). This follows from the product of the adjoint effects on identity and also holds with an arbitrary reference.

At fixed T, m/V tends to the volume of the momentum ball divided by (2π)^d. The signal and heat are independent of n. Taking n=m^(−1/3) gives **both** G/V and E/V tending to zero, although G diverges. The limiting local map need not have the limiting resource density. Even if n must be fixed as V grows, take it as small as desired. The thermal state on a continuum band is understood through these box restrictions or its finite-mode Gaussian marginals. The retained single-particle creation formula on its purification makes sense for every normalised mode there. The result about densities uses the boxes, not division of two infinities. At each T the channel can use a different n(T), for instance Γ^(−d−1) times a small fixed constant, if only the run assumptions are imposed. Thus no strictly positive universal lower bound on the sum of those two densities follows at fixed r. This says nothing about the cost of realising the channel by local gravitational dynamics.
