# D101. How much of the angular comparison can radiation replace?

**PROVED in the matched coherent-state model.** Use [D94](../d94/PACKET.md) with a fixed invariant mass and the full soft band in the pair frame. This is a joint comparison per incident trial. It does not certify entanglement transfer.

Let a be the outgoing logarithmic parameter in D94, taken large. Let b between 0 and a count the accessible **part** of that logarithm. Assume a product frequency band and full angular access to that part, so every displacement scales from √a to √b under the restriction. Select a subspace of at most m complex one-graviton modes in that part before the experiment. Allow any measurement on its whole Fock space. For each outcome choose a contraction of rank at most r comparing the two hard angular spaces, with a free phase correction. Include every trial and charge the maximum rank, even if different outcomes need different subspaces. For any fixed fraction 0<η<1 of the full fringe the least r obeys, uniformly in m and b,

    m = 0      r ≍ a ln a
    m ≥ 1      r ≍ a ln a / [1 + b ln(2 + min(m,b))].                  (1)

Here ≍ allows constant factors depending on η and the fixed angular density. Thus with the whole band (b=a), even one complex mode changes the order to ln a. Bounded r requires m to grow at least as a positive power of a, and any such power suffices. If only a fixed frequency interval away from zero is accessible as the infrared edge falls, b stays bounded and no number of those modes changes the original order.

## State, norms and the known ingredients

Use μ=dΩ/(4π), bounded probability density p=|f|² and real orthonormal spherical harmonics Y on this measure. Up to a common displacement the environment vector at direction n is a coherent state with real amplitude √a F(n). Its one-particle Gram kernel is

    F(n)·F(q) = 1/2 − h((1−n·q)/2),
    h(x)=−x ln x−(1−x) ln(1−x).

This assumes the real leading displacement model, including its radial factorisation, beyond knowledge of the modulus of the overlap alone. In the real polarisation convention of [D94](../d94/BLIND.md) the single-axis norm squared is a/2 and the squared difference is 2a h. The cloud overlap is exp(−a h). A convenient representation is

    F(n)_{ℓj}=√λ_ℓ Y_{ℓj}(n),     λ_ℓ=2/[(ℓ−1)ℓ(ℓ+1)(ℓ+2)],      ℓ=2,4,6,...

These are the known soft multipoles, see [SEARCH](SEARCH.md). To check normalisation, integrate against P_ℓ(1−2x) over [0,1]. The mean is zero and the odd terms cancel. For ℓ≥2 the x ln x term gives (ℓ−2)!/(ℓ+2)! by integrating the shifted Rodrigues formula by parts ℓ times, since the ℓ-th derivative is (−1)^ℓ(ℓ−2)! x^(1−ℓ). Boundary terms vanish. Reflection doubles this for even ℓ. The addition theorem gives the displayed expansion, absolutely and uniformly by Cauchy–Schwarz. The degree-two eigenvalue is 1/12.

For both successful paths the joint angular and radiation wave is the same normalised vector Ψ with values f(n)|√a F(n)⟩. Let D be its angular reduction, so ‖D‖≤C/(a ln a) by the row estimate in D94. For any outcome the corresponding subnormalised angular reduction D_y is positive. After dividing the measured fringe by the ideal hard amplitude, the best contribution is the sum of its r largest eigenvalues, by the singular value variational formula. This is the filtered interference principle in [the second D94 search](../d94/FINAL-SEARCH.md). The fixed-split finite-dimensional optimisation is also known in entanglement dilution. For general measurements each strategy evaluates a bounded observable ∫ Y_y ⊗ M(dy) on angle and accessible radiation, leaving the rest untouched. It is a contraction by dilation of the POVM M to a projection-valued measure. We can work with real parts after outcome-dependent phases. Finite simple comparisons suffice to approximate expected scores by dominated convergence since finite-rank contractions are norm separable. No division by the probability of a successful outcome occurs.

## Necessity even for band-dependent choices and non-Gaussian measurements

For a selected orthogonal projection P of complex rank m write z(n)=√b P F(n), identifying F with its isometric embedding into the available radial band before projection. The projection need not preserve reality. The spherical gradient satisfies

    ∫ |∇z|² dμ = b Σ_{ℓj} ℓ(ℓ+1) λ_ℓ ‖P e_{ℓj}‖² ≤ C b ln(2+m).

Each projection weight is at most one and their sum is at most m. Sum through degree √m and bound higher coefficients by C/m. This justifies the weak derivative by harmonic truncation. The estimate is on the displacement, so a phase in the coherent-state overlap cannot increase the cost.

Partition the sphere into O(s⁻²) cells of diameter O(s) with uniform Poincaré constants after rescaling, for instance radial projections of equal squares from the six cube faces. In each cell take the coherent state of the average displacement. Its line captures all but at most the squared displacement difference of an incident coherent state, since 1−exp(−u)≤u. Projecting onto the span of those lines by Π therefore costs at most C ‖p‖∞ s² b ln(2+m) in squared vector norm on Ψ. Alternatively take the centre value in each cell. The full modulus of continuity 2b h≤C b s² ln(e/s) bounds the cost regardless of m. For b bounded use the second method. Otherwise use the first when m≤b and the second when m>b. Choosing s a sufficiently small fixed multiple of [1+b ln(2+min(m,b))]^(−1/2) gives

    ‖Ψ−ΠΨ‖ ≤ η/4,       rank Π ≤ C_η [1+b ln(2+min(m,b))].

The projected vector is **not** renormalised. Its unconditional angular reduction is at most D in operator order. For each outcome effect M_i the subnormalised reduction on this vector is bounded above by Tr(Π M_i Π) D since Π M_i Π≤Tr(Π M_i Π) Π. Thus the total score on this vector is at most r ‖D‖ rank Π. Returning to Ψ costs at most η/2 for any strategy. This proves the lower bound. With m=0 use a one-dimensional radiation factor. The argument pays for the dimension actually needed to approximate the coherent states, without imposing a cutoff on boson number.

## Sufficiency by estimating an axis

Write d for angular distance modulo the antipodal map. For any fixed small failure probability ζ we can generate a list of at most two candidate axes of which one is within

    ρ = C_ζ / √[b ln(2+min(m,b))]

of the true axis with probability ≥1−ζ under the prior p. Here b is large. With bounded b or no modes just use D94.

**One complex mode.** Two real orthogonal quadrupole coordinates are proportional to n_z(n_x,n_y), by the expansion above. Choose their normalised complex combination and heterodyne it. After rescaling, both real components have independent Gaussian errors of order 1/√b. Represent axes on the upper hemisphere. Outside small neighbourhoods of z=0, z=1/√2 and the pole, this plane map has two smooth inverse branches with bounded derivatives on compact annuli. The discarded neighbourhoods have arbitrarily small fixed probability since p is bounded. Keep both inverse images, using dummy entries if the observation is outside the disk. A fixed Gaussian tail bound gives the assertion, also for any bounded number of modes.

**Many modes.** Take all even degrees up to the largest even L≤min(√m/2,b^(1/8)), taking b,m sufficiently large. This fits, and ln L ≍ ln(2+min(m,b)). Homodyne the displaced quadrature of each real mode. In displacement units the mean is Z(n)=√b F_{≤L}(n) with independent Gaussian noise of variance 1/4. For d≤c/L,

    c₁ b d² ln L ≤ ‖Z(n)−Z(q)‖² ≤ c₂ b d² ln L,

and for all d≤π/2 the lower bound c₃ b d² holds from degree two alone. Indeed the squared difference is the sum of 2b(2ℓ+1)λ_ℓ[1−P_ℓ(cos d)]. For ℓd≤c the bracket is comparable to ℓ² d². Taylor expand at 1 using P′_ℓ(1)=ℓ(ℓ+1)/2 and the Markov polynomial inequality twice with ‖P_ℓ‖∞=1 to bound the remainder by O(ℓ⁴d⁴).

Use a maximal u-separated net on the space of axes with u=(b ln L)^(−1/2) and choose the nearest measured mean. The true mean is within a constant of its nearest net representative. A candidate at mean distance D above twice that constant beats the representative with probability ≤C exp(−c′D²), by projecting the Gaussian onto the difference of their means (enlarge C near the threshold). There are O((k+1)²) candidates within (k+1)u by cap packing. Summing over shells beyond K u but within c/L costs at most C Σ_{k≥K−1}(k+1)² exp(−c″k²). All farther candidates together cost O(b ln L exp(−c‴b/L²)). Take K large and then b large. This proves the list guarantee.

**From estimation to the fringe.** Partition the original sphere into regular cells of diameter at most s=c_ζ/√(a ln a) and area comparable to s². In each nonempty cell retain the normalised restriction of f. By [D94](../d94/PACKET.md) this whole projection scores at least 1−ζ unconditionally for sufficiently small c_ζ. Given the radiation outcome keep just cells meeting the ρ-balls around the candidates and their antipodes. Their number is O(1+ρ²/s²). The discarded part of the projection is bounded as an operator by the indicator of the discarded region. Its mean contribution on the positive conditional blocks is at most the probability of missing the true cell, hence ≤ζ. This last argument uses only the diagonal joint angle and measurement law. It handles complex heterodyne phases without treating the conditional kernel as pointwise positive. Choose 2ζ<1−η to prove (1).

## What remains open

The accessible modes are ideal superpositions across the selected frequencies and directions. This charges neither the phase reference nor the number of possible filter settings. The lower bound still holds with a restricted aperture within that band. The attaining protocol assumes full coverage and the ability to measure these quadratures. A real finite-duration apparatus, the exact polynomial exponent for one comparison mode and the implications for unassisted transmission remain separate issues.
