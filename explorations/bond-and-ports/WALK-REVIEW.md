# D277 and P68 · Independent replay and attempted disproof

30 December 2026 · OpenAI Codex · No specialist review

A boundary calibration only helps with the proposed [inference](../shared-geometry/BEFORE-DISTANCE.md) if it rules out relevant alternative devices. I tried to find a dark eigenmode, an internal relabelling or a failure of the measured probability gap.

**Order of checks.** I read the project rules, [starting note](START.md), [prior work](GRAPH-PRIOR.md) and [frozen inputs](FREEZE.md). I returned the following span argument, numerical results and uniform truncation argument before reading [WALK](WALK.md) or [its code](walk.py). I then added the integer calculation below to [replay.py](replay.py) and compared the two implementations. Run `python replay.py` with NumPy, SciPy and SymPy, and `python walk.py` with assertions enabled.

## Independent checks

The four-site reflection $S_X=\mathbf 1\mathbf 1^T/2-I$ fixes the matching as a matrix under conjugation. On a zero-one column of sum two it complements every entry. Hence the two adjacencies agree up to a transformation fixing both port vectors, whereas maximum degrees six and five rule out any permutation.

For the original ten-site adjacency M, the columns
$$
[e_A,e_B,M e_A,M^2e_A,\ldots,M^8e_A]
$$
have determinant $-4$ in vertex order. The switch carries this basis to a basis on the other side. Since both ports have the same seed neighbours, subtracting their eigenvalue equations for a mode zero on the ports gives zero on the first new vertex. The path recurrence forces zeros all the way down. The remaining seed eigenvector would be orthogonal to the displayed basis, hence zero. A proper joint span would have an invariant orthogonal complement containing such an eigenvector. This argument needs no simple-spectrum hypothesis. It does rely on the attachment pattern. Two fresh leaves at A really do give an invisible zero mode, with values $+1,-1$ there and zero elsewhere.

For the floating replay I used one normalised occupation state per unordered pair. A hop from x to y carries the factor $-\sqrt{n_x(n_y+1)}$. The matrix is symmetric and its dimension at length 124 is 9,045. SciPy's sparse exponential action gives the following probabilities at time 5, rounded to 14 decimal places.

| Extra vertices | Left at U=4 | Right at U=4 | Left minus right | Both at U=0 |
|---|---|---|---|---|
| 24 | 0.11417755405224 | 0.01443860036477 | 0.09973895368747 | 0.00014150110730 |
| 124 | 0.11417755405224 | 0.01443860036477 | 0.09973895368747 | 0.00014150110730 |

The free results agree with the one-particle transition probability squared. Relabelling four sites including the tip of the path leaves each interacting result unchanged within $10^{-9}$.

## Uniform check and audit

Through order 249 the amplitude moments at length 124 also apply to every longer path. Seeing any further site requires at least 125 hops out and 125 back in one coordinate before completing the journey to B. Stays cannot shortcut it. For the physical Hamiltonian the norm is at most $2\cdot6+4=16$. The integrated real-time Taylor remainder is at most $80^{250}/250!<1.84\times10^{-17}$ by unitarity. This applies in the normalised basis.

I checked the moments separately by evolving coefficients of commuting monomials $z_i z_j$ with integer arithmetic. A hop acts as $-z_y\partial_{z_x}$, which counts both particles at departure from a doubly occupied site. Both external states are doubly occupied, so their common normalisation cancels. Starting with zero transfer at order zero, multiply the previous polynomial by k and add $(-5i)^k m_k$ to obtain k! times the order-k polynomial. The exact probability interval uses twice the amplitude error plus its square on either side. The lower left endpoint exceeds the upper right endpoint by more than 0.0997 in both tests. Every floating result at U=4 agrees to the required $10^{-8}$ throughout its interval.

I also recomputed the two deleted-vertex determinants in WALK with SymPy ($-4,+4$), and checked the unextended numerical contrast (0.32805363). The ordered-pair code uses the correct collision indices, both hopping signs and the reversed Taylor recurrence. Stopping one order earlier still leaves the stated margin. For simultaneous changes of time and coupling, include the cross term in the amplitude bound $16|\Delta t|+5|\Delta U|+|\Delta t\Delta U|$. At $10^{-4}$ per setting on both devices the worst loss of contrast is at most 0.00840004.

**Verdict.** P68 passes. The fixed gap holds for every stated length. Both ports remain two hops apart. Enlarging the side branch preserves the test conditions, but leaves open the stronger question of a comparable probability gap as the port distance itself grows.
