# General rank roadmap (not a proved result)

R748's compactly supported product-metric proof and its cluster-tree
bounds already give the bulk divisor sum. We do not re-prove it.
The potential extension is generic-mass signed boundary separation,
which needs the full determinant plus the Gaussian, not only Euler.

If a node at scale R_v has r_v children, its flat relative centre has
complex rank e_v=2(r_v−1). In a recursively split product frame the
errors from that node and its ancestors are O(R_v^(−2)); descendants'
errors have no row in its relative centre. A proposed row majorant is
R_v^(−2)+t², with volume R_v^(2e_v−1)dR_v. Transgression at the root
would replace one row by O(R_root^(−2)) for the connection and would
cost R_root^(−1) for the λ term. Against a cutoff of derivative O(1/R)
the root factors reduce to R^(−2) and R^(−3), times polynomials in tR,
and internal scale integrations give powers of log R or tR. The
Gaussian should absorb the tR factors, leaving a signed exterior
error bounded by R₀^(−1) times powers of log R₀.

To turn this into a proof, verify that the recursively comparable
product frames preserve the row bounds for the common affine
connection and its curvature on every chart, with uniform constants.
Construct smooth chart weights from block centres and smooth ADHM
radii, not arbitrary functions of individual roots (root functions
can be non-Lipschitz on a Hilbert scheme). Finite separation scales
with ratio greater than 10k and more intervals than pair distances
give a gap; weights can be extended by zero and normalised on the
unlabelled quotient. Each ancestor weight needs derivative bounded
by the reciprocal of the node scale. Verify that this holds after
pullback through every lower chart.

A candidate exhaustion takes internal cutoff R₀=t^(−α), 0<α<1,
and macro centre collision threshold δ=t^β, 0<β<1−α.
When final macro centres are separated by δ/t≫R₀, no ancestor split
can split a compact leaf across its well-separated child blocks.
The sum of tree weights should then equal the product of leaf
cutoffs: each intermediate choice is a coarsening, product maps
are associative disjoint-support union, and Jacobi coordinates
compose orthogonally. Near macro degeneracies the model Gaussian
has real codimension-four collision probability O(δ⁴). If the
remaining compact absolute leaf integrals grow at most
polylogarithmically, this suppresses the ambiguous model region.
One also needs to bound replacing each compact leaf's regulated
density by its Euler density uniformly over the growing cutoff.

An independent AI reviewer found the smoothing and counting repair
plausible and agreed the rank-three argument; the full recursive
construction and uniform signed remainder are not written out and
are not independently audited as a theorem. No claim of absolute
variation, physical regulator pushforward, or all-rank matching
is made.
