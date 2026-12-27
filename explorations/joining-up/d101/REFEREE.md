# D101. Referee check of the angular rank bounds

27 December 2026. AI mathematical check of [TRADE](TRADE.md) and [BLIND](BLIND.md), given the claim first. No specialist review or assessment of priority.

**Verdict.** The order in (1) and the rank-one sufficiency claim in BLIND hold under the stated assumptions. The optimisation includes the choice of the subspace before each experiment. An arbitrary *prescribed* subspace need not help at all. For example, its radial profiles could be orthogonal to the common displacement profile.

## Attempts to break the claim before reading the arguments

I tried using a single complex oscillator with unlimited outcomes, putting all the accessible weight at very high angular frequencies, and steering the angular state by a phase-sensitive measurement that need never output a good axis estimate. Counting outcomes or counting orthogonal one-particle modes alone cannot rule these out. I obtained the following test for a converse.

Let a projection onto an N-dimensional span of accessible **Fock** vectors lose at most ε in joint vector norm. On this span each compressed positive measurement effect is bounded by its trace times the identity. Summing those traces gives N. The unconditional angular reduction of the projected vector is bounded by D, since a projection on another factor is bounded by the identity. Hence every strategy scores at most

    2ε + N r ‖D‖.

This works even if the conditional angular subspaces are unrelated. A continuous outcome space creates no extra factor. One can use the trace of the compressed POVM as measure, with a positive matrix density of trace one almost everywhere. The discarded amplitude costs at most 2ε on the original joint test since the latter is a contraction. This is also the compression argument in TRADE.

The key remaining attack is whether rapid changes of the accessible coherent states force N too high. Complex amplitudes can generate large phases even for small displacements. Projecting onto a line eliminates that problem exactly. The lost squared norm between two coherent lines is bounded by the squared displacement difference. No approximation by phase-free vectors is needed.

## Checks against the two calculations

- With the angular measure in [D94](../d94/PACKET.md), degree two contributes 5/12 to the squared norm 1/2. The degree-ℓ gradient weight per coordinate is 2/[(ℓ−1)(ℓ+2)]. Thus beyond √m the total after projection is bounded by a constant, even for complex mixing of degrees. Below √m the sum grows at most logarithmically. The cell Poincaré estimate therefore gives the required N for m≤b. For m>b the full modulus suffices because at cell size s=c/√[1+b ln(2+b)], the bound b s² ln(e/s) tends uniformly to zero as c decreases. This covers b near zero as well.
- BLIND's separate full-band converse also works. A high-degree vector orthogonal to the high-degree projections of all accessible modes is orthogonal to the modes themselves. Removing the exceptional set costs at most its square-root packet mass in vector norm. The even degrees from order a^(1/3) to a^(5/12) give a logarithmic interval, and the outer contribution is suppressed by exp(−c a^(1/6)).
- The one-mode plane map has a fold and an equatorial degeneracy. Bounded fixed density allows arbitrarily small excluded mass. Keeping both inverses and both orientations costs only a constant factor. With many modes, the net proof controls distant competitors since b/L²≥b^(3/4). BLIND's two-stage fit avoids that union bound and uses independent noise after the quadrupole pilot.
- Localisation alone could leave a phase error. In TRADE the omitted cell projection is dominated by multiplication by the indicator of the omitted region. Its cost therefore uses only the diagonal joint law. The entire cell projection has the unconditional D94 score. This subtraction remains valid for complex modes and includes the missed trials.
- A bound of order one on r does not imply rank one. I checked BLIND's additional argument separately. Even degrees through B use B(B+3)/2 modes for even B. Choosing B of order a^((1−δ)/2) leaves the pilot cutoff of order a^(1/4) available throughout 0<δ≤1/2. For the heterodyne measurement the two posterior draws each have the original joint law with the outcome. The union bound gives distance at most 2R except on mass at most 2ε. The residual overlap is real and positive. Splitting the tail at 1/R gives a squared displacement cost bounded by a constant depending on ε times δ + O(ln ln a / ln a). The localisation constant is independent of δ, so choosing ε and then δ at fixed target is legitimate.

## Limits

The result charges the maximum rank per outcome and permits arbitrary phase references and global mode measurements. It leaves open the optimal exponent for a given rank and target, and how much a finite apparatus could realise. It gives no unassisted communication rate.
