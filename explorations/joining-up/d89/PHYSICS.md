# What this tells us about gravity

## A tree-level check, not an exact theory

Take **two distinct** free Maxwell species with only their gravitational coupling in common. Use asymptotic scattering in flat space, a stable vacuum, timelike total momentum in a narrow invariant-mass band away from zero, and weak gravity Gs≪1. Here s is invariant mass squared, not the packet norm in ONE. This is a regulated hard scattering comparison. It does not establish any claim about infrared dressing, soft records or the switching of a finite-time law.

In the two-body phase space at fixed total momentum, project onto the five spin-two stress-tensor directions. [Gravity 23, Appendix B](../../../papers/gravity/gravity-23/manuscript.tex) gives the squared form-factor norm s²/(40π) in each. Contracting the two normalised directions through the tree kernel 8πG/s therefore gives a **transition amplitude** of magnitude

    t = (8πG/s) s²/(40π) = Gs/5.

An independent normalisation check is [Han and Willenbrock, Table II and (4)](https://arxiv.org/pdf/hep-ph/0404182). The vector entry per species is 4 times −Gs/40, hence a₂=−Gs/10. The convention S=I+2i a gives the same magnitude. We use an off-diagonal species transition, not the elastic amplitude including forward exchange. For a normalised packet in that subspace use the RMS of t(s) for the norm of the transmitted wave and match the receiver to that wave.

At tree order the two incoming sender quanta can annihilate into the receiver pair with nothing left to distinguish this branch from vacuum in the environment. Other final channels with no receiver excitation count as loss. In the two-body benchmark the restricted isometry has the form in [ONE](ONE.md), up to the phase, with survival probability t² to leading order. Thus the balanced Bell test gives (Gs)²/50 and the optimised test gives (Gs)²/25 at leading order for a narrow band. Both attain the dark minima for a **matched logical pair**. More generally any exactly dark channel with off-diagonal column v can be projected onto the receiver vacuum and a chosen unit pair b, resetting failures to vacuum. An input phase rotation and matching inverse output rotation, averaged over phase, remove any unwanted Q coherence while keeping the interference amplitude. The resulting logical map has coherence |⟨b,v⟩| and excitation probability Q_bb ≥ |⟨b,v⟩|². Equality gives loss. Here only the retained conversion branch contributes to Q_bb at the order being compared.

A spin-two partial wave need not be one product of packets. For the actual Gravity 23 observable with normalised target b=Y†0/√s_packet, the tested t is reduced to |⟨b,v⟩|. For nonzero overlap, if the full outgoing pair is kept, its coherent probability exceeds the tested one by the inverse **squared overlap** with the normalised converted wave. Equivalently one can sum an orthonormal family of projections as in JOINT. We do not infer the full entangling capacity of gravity, or uniformity of an exact slab response under unbounded boosts, from a tree diagram.

## Where a mixed rule starts to glow

A solvable pair code has basis vacuum and one pair in distinct modes. Fix 0<t≤1/2. Toss a coin. With probability 1−f use dark loss of amplitude t. With probability f measure the sender with effects |w_u⟩⟨w_u|/3 for three equally spaced phases, w_u=O+exp(iu)ψ. Prepare √(1−x)|0⟩+exp(iu)√x |b⟩ where x=(1−√(1−4t²))/2. These effects sum to identity on the input code. The factor exp(−iu) from the interference block cancels the preparation phase, so both branches have exactly the same response t. The second branch is entanglement breaking.

Each receiver packet glows by f x, starting at **any** f>0, even though the excess heat is only (1−f)t². The partial transpose has the two-dimensional block

    ½ [[f x, t], [t, 1−t²−f x²]].

Its determinant changes sign only at f=1 in the allowed interval. Indeed f x(1−t²−f x²) increases to x(1−x)=t². Thus the channel still transmits entanglement for every smaller f. On independent copies the mean particle count is twice f x times the number of pair codes. This is a toy rule. A different classical branch that erases to vacuum has zero response, and one may compensate by changing the loss amplitude to t/(1−f) for f≤1−t. The resulting mixture stays dark. There is no universal classical percentage. Classical records need not be PPT either.

## Experiments and simultaneous tests

An experiment with slow bodies probes different input states and typically spacelike exchange. Within these channel assumptions one can leave an arbitrary slow-sector map fixed, project onto that sector versus a separate vacuum-plus-fast code, and choose either rule above on the latter. This preserves all tests within the slow sector while changing the glow. It is a logical separation, not a proposed local action. Neither a positive nor a null slow-mass result fixes our parameters. There is no experimental prediction to register from these assumptions alone.

A useful **sufficient** extra assumption is a single preparation giving m disjoint receiver/reference marginals, each with a partial-transpose eigenvalue ≤−δ, δ>0. Then even correlated errors allow

    log₂ ‖ρ^Γ‖₁ ≥ m δ²/(4 ln 2).

For each rank-one negative direction P_i use W_i=I−(δ/2)P_i^Γ. Schmidt decomposition gives ‖P_i^Γ‖≤1 and δ≤1/2. Thus W_i is positive and ‖W_i^Γ‖≤1. The scalar bound ln(1−u)≥−u−u² for |u|≤1/2 gives Tr ρ_i ln W_i≥δ²/4. The product has transposed norm at most one. Trace duality and Jensen applied to the commuting product yield ln ‖ρ^Γ‖₁ ≥ ln Tr ρ ∏W_i ≥ Σ Tr ρ_i ln W_i. This is a simple witness version of known superadditivity methods, see [final search](FINAL-SEARCH.md). The challenge is preparing such marginals simultaneously. A positive rate would need the number of those preparations to scale with spacetime volume and the errors to stay controlled.
