# D117. A conditional receiver with distributed controls

28 December 2026. **Conditional on the following circuit model.**

* Memory and auxiliary finite registers have zero free Hamiltonian. Grant gates and transmission on ideal timelike wires. No cost for hardware, gate speed, number of wires or external drives. Wire speed below light can depend on accuracy. The final memory is one qubit at the centre.
* In a cell of fixed arbitrarily small positive radius, one register may couple by a fixed Hermitian Z times a smooth compact real spacetime source linear in the massive field. Only Z is accessible there. Input and output ports at the cell centre are timelike before and after the entire source. No access to a conjugate observable at a point inside is granted. Different cells use separate registers. Allow arbitrary central gates on their return.
* Use actual time ordered forcing. Interaction densities commute at spacelike separation since their commutator is the field commutator times commuting controls. Further local field operations obey the same spacelike test. Port gates are timelike to their own pulse and commute with other cells at spacelike separation. Thus spacelike reorderings give identical results. This is a causal circuit with smeared elementary ports. **We do not derive the cell operation from point-local matter.** Granting arbitrary register interventions within the cell would invalidate the argument.

Every fixed normalised symmetric Schwartz pair and vacuum can then be sent into the final qubit with worst trace error tending to zero, including any untouched reference. For radius R the duration is O(R). Mean canonical field energy throughout stays below the maximum input energy plus any fixed positive margin for sufficiently large R. No rate is claimed. Even for one mode the number of cells can grow.

## Controlled quadratures

Use Q_f=(a_f+a_f†)/√2 and P_f=(a_f−a_f†)/(i√2) for a normalised Schwartz mode f. In the interaction picture we need finite lists of exp(−i θ Z Q_f) and its P version. Z is bounded on a central register. At any t a quadrature is a real Cauchy smear

    ∫ [g_t(x) φ(t,x) + h_t(x) π(t,x)] dx.

For Q take g_t=ω^(1/2) Re f_t and h_t=ω^(−1/2) Im f_t in position space, f_t=exp(−iωt)f, ω=√(m²−Δ), m>0, by the free expansion with a_f antilinear. For P replace f by i f. Multiply by a smooth unit integral bump ρ(t−T) of width one. With time independent spatial cutoff χ_T use the field alone with source

    J_T = χ_T [ρ g_t − ∂ₜ(ρ h_t)].

Integration by parts gives the intended integrated observable with spatial cutoff. During the pulse use this last source. Its time L¹ norm in spatial L² is ≤C ‖ω^(1/2)f‖ by differentiating f_t, uniformly in T and 0≤χ_T≤1. At every partial time the displacement has one-particle energy norm ≤C |θ| ‖Z‖ ‖ω^(1/2)f‖ since field smearing inserts ω^(−1/2)/√2.

For any finite list and accuracy choose v<1 so a cutoff to |x|≤vT changes each endpoint displacement by arbitrarily little in energy norm at all sufficiently large T. Truncate momentum smoothly to a common compact set in that norm. Choose the spatial plateau speed strictly between the maximum group speed there and v. Outside the plateau, the truncated g,h and time derivatives decay faster than any power of T+|x| by Fourier integration by parts, since |x−t∇ω| is bounded below by a positive multiple of T+|x|. The discarded momentum tails cost uniformly little by the source bound. This uses positive mass.

## Distributing a control

Partition each source smoothly over finitely many cells. At the centre copy the eigenvalue label of Z coherently to clean registers by controlled additions. Send one register to each cell, apply its pulse and return it. On common label z the field sees exactly the sum source times z. The time ordered exponential is its Weyl displacement and a phase quadratic in z by the scalar field commutator, including cross phases between cells. The labels remain unchanged. Reverse the additions and correct the known diagonal phase centrally before the next pulse. This works with a reference. During the pulse field energy is the weighted sum over labels by orthogonality. The source norm estimate applies to the sum before taking norms.

Choose wire speed u between v and one. Allow fixed extra time at each end for the cell radii, ports, unit pulse and gates. The central interval for a pulse at T runs from (1−v/u)T−C to (1+v/u)T+C. Take centres in geometric progression with ratio strictly above (1+v/u)/(1−v/u), starting sufficiently late, so the intervals are disjoint. Put the final centre at R/4 and choose R large enough for the first. This fits in duration R and radius R for any fixed finite list. Increase accuracy along successive radius thresholds. The input is fixed at zero, with waiting included in f_t.

## Transfer and uniform energy

First take a vacuum and a two-particle state in one mode. Use a three-level register with b|j⟩=√j |j−1⟩ for j=1,2 and b|0⟩=0. Let X,Y be its quadratures in the same convention. Use n steps of

    exp(+i θ P_f X) exp(−i θ Q_f Y),       θ=π/(2n).

The target generator Q_f Y−P_f X=i(a_f b†−a_f† b) exchanges the two modes through angle π/2. On total occupation at most two the truncation is exact since the emission into a full register has a vacuum donor. Acting from total occupation at most one into at most two, the initial creation operator is carried to cos θ' a_f†+sin θ' b† after angle θ', so the two basis vectors arrive with the same phase. [register.py](register.py) tests signs and truncation.

Convergence holds throughout in the form norm ‖ψ‖+‖H_free^(1/2)ψ‖. A displacement d changes the energy seminorm by at most ‖√ω d‖ ‖ψ‖ by translating the annihilation distribution and applying the triangle inequality. For a controlled displacement use the largest such bound over labels. Thus any product is bounded on the form domain by one plus the sum of displacement costs, uniformly in n for a fixed mode. On the ideal trajectory one step differs from the exact exchange in form norm by O_f(θ²). To see this, expand each factor through first order with integral second derivative. Apply the left factor to the right factor's remainder using the preceding bound, expand the left factor separately on the ideal vector and to order zero on the first derivative of the right factor. The few generator products on these vectors have finite uniform form norm, as they contain only finitely many creations or annihilations of f on at most two particles. The derivative identities hold in the form norm by strong continuity of Weyl displacements there (first on coherent vectors, then by density and the bound), or by integrating the Hilbert space derivative with the same form bound. Telescoping costs O_f(1/n) at all step boundaries. Exact exchange never increases field energy on these inputs. At the intermediate gate and during each physical pulse the extra square-root energy costs O_f(θ) by the partial source bound. Central and wire gates act only on registers.

For fixed n the actual endpoint displacements approach the intended ones in energy norm and hence in ordinary one-particle norm by the mass gap. Strong form continuity and the finite product bound give uniform approximation at these finitely many endpoints after phase corrections. All estimates on a finite code are uniform with an untouched reference by expansion in its two input basis vectors. Vanishing vector error implies vanishing trace error after discarding systems.

For a general pure symmetric Schwartz pair write its kernel as Σ_j s_j f_j⊗f_j in orthonormal modes with s_j>0 and Σ s_j²=1. Indeed the compact antilinear operator with that kernel composed with conjugation is symmetric, its square positive compact, and on each nonzero eigenspace of the square division by the square root eigenvalue gives a conjugation. Choose a real basis there. Every nonzero mode is Schwartz by the kernel equation. The pair energy is 2Σ s_j² ‖√ω f_j‖², finite by assumption.

Transfer the first K modes consecutively into separate initially empty three-level registers. At any ideal stage each term is a pair in its own rotated one-particle mode on field plus registers, the modes still orthogonal. Treat each register as an oscillator on this sector only. Applying a field annihilator leaves orthogonal one-particle vectors for distinct terms, so the instantaneous ideal field energy never exceeds the initial pair energy. The preceding step error argument applies for fixed K: any finite product of the selected mode operators on this input has finite form norm by the Schwartz kernel and finite particle number. Constants may grow with K. At the centre send the register vacuum and the normalised transferred superposition to the two output values with a common cleared auxiliary label by a unitary on this two-dimensional span extended to the full registers. The omitted vector costs at most twice the square root of its probability in norm. Choose K first, then n, then pulse accuracy and R. Finite-K control of the form errors on the **actual full input** avoids multiplying a neglected tail by a K-dependent bound. This proves the stated uniform energy margin.

## What has been bought

The finite number of wires at each radius may grow without bound. There is no spatial packing, rest energy, precision, cooling or control budget for them. Even a single cell requires a conserved distributed observable with no conjugate port inside its support. These are substantive assumptions. This construction tests the sufficiency of an ideal causal primitive, leaving open a strictly local physical collector with all its constituents priced. It concerns a massive packet, not D118's massless radiation.
