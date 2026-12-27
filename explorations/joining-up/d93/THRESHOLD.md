# A sharp locality threshold

**PROVED for lattice ports.** Take any nonnegative nonincreasing finite envelope J of the integer maximum distance r≥1. Assume toggling one remote preparation changes each norm-one local output expectation by at most a constant times J(r), uniformly in volume and all other preparations, including a retained local reference. This concerns operational influence, not a Hamiltonian.

Assume compatible deterministic disjoint ports available at every bulk translate as in BLIND. A uniform isolated negative margin guarantees a positive density of simultaneous marginals with a negative partial-transpose eigenvalue bounded away from zero uniformly in volume for **all** such families precisely when Σ r^(d−1) J(r) converges. Indeed the telescope of [BLIND](BLIND.md) works for this series by shell counting. Fixed blocks shift distances by at most a constant. A norm estimate against an entire complement suffices at any decay rate by [LOCAL](LOCAL.md).

On a torus of side L, N=L^d, use the measured-edge channel of BLIND with edge probabilities 1−exp(−J(r_ij)). This translation-covariant long-range channel preserves vacuum and the full one-excitation code. Nonincident projectors cancel for any fixed output block A so changing j costs at most twice the sum of edge probabilities from A to j. This gives the bound with distance to the block. By BLIND the output on any input and reference obeys

    ‖ρ^Γ‖₁ ≤ Z = Σ_S exp(−E(S)),    E(S)=Σ_{i<j in S} J(r_ij).

Z is the mean number of independent sets. The numerical variant in graph_test.py records only reset vertices, with the same support and one-site pullbacks. Flipping a bit changes its output bit without changing the record exactly when no neighbour is occupied. For arbitrary blocks use the full edge record.

## Matching growth for this obstruction

Let W=Σ_{j≠i} J(r_ij), independent of i. The supremum of log₂ ‖ρ^Γ‖₁ over inputs with references has order N log²(e+W)/(1+W) for this channel, with constants depending on d and J.

**Upper.** Let k=|S|, R=⌊L/2⌋. Write J as a mixture of ball indicators with weights b_r=J(r)−J(r+1) up to R, setting J(R+1)=0 here. Then W≤3^d Σ b_r r^d. Partition into at most 2^d N/r^d cubes of side at most r. Cauchy–Schwarz gives at least (k² r^d/(2^d N)−k)/2 pairs within distance r. Thus

    E(S) ≥ c W k²/N − J(1) k/2,    c=1/(2·6^d).

Each size contributes at most exp[k log(eN/k)+J(1)k/2−c W k²/N]. For W large, k≥K N log W/W makes the exponent nonpositive for sufficiently large fixed K. Below this cut the increasing positive terms are O(N log² W/W). Summing N+1 terms adds O(log N) to the log, absorbed since W≤N J(1) and log² W/W eventually decreases. Bounded W needs only Z≤2^N.

**Lower.** Use a maximally entangled state on the D binomial strings of size k, each with its own reference label. The no-flag branch passes every independent string coherently. If M such strings survive, the unnormalised matched vector Σ_S |S,S⟩ on that code tests at least M²/D. The other branches contribute nonnegatively. The outer product of the vector transposes to a swap of norm one. Jensen twice gives

    ‖ρ^Γ‖₁ ≥ (mean M)²/D ≥ D exp[−W k(k−1)/(N−1)].

Indeed mean M/D is the average of exp(−E(S)) over k-subsets whose mean energy is W k(k−1)/(2(N−1)). Use log D≥k log(N/k). For W large take k=⌊N log W/(4W)⌋. The log of this bound is at least a positive constant times N log² W/W. Rounding is harmless since W≤N J(1). For bounded W take a sufficiently small fixed fraction of N.

For nonsummable J the normalised logarithm vanishes. Thus even unrestricted encodings cannot give the claimed uniform simultaneous margin by the product witness. For power laws the universal guarantee requires α>d. At α=d the example has order N(log log N)²/log N. No steady time rate is inferred.
