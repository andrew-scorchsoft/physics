# D118. Reaching the exact cap threshold

**Failure test.** The [fixed-interior argument](../d101/APERTURE.md) loses
a fixed amount of incident probability near the cap edge. Even on a shrinking
interior, a constant approximation to the missed coherent state can lose
order 1/ln a, comparable with the available exterior gain. We need an
error strictly smaller than that gain, or control of its coefficient.

**PROVED in the ideal cap model, subject to checking.** Use the full band
b=a, two fixed opposite open caps A as in D101, a bounded fixed angular
density and 0<w<1 for their incident probability. For all sufficiently
large a, **rank at most three** suffices to score at least

    w + c / ln a

for some c>0 depending on the packet and caps. One can take O(a ln a)
real radiation modes inside the caps and homodyne them all. Thus the least
rank at target exactly w has order one with unrestricted mode count.
This does not cover w=1, when no exterior gain is available.

## Two estimates from a single measurement

Use axis distance d, the real tensor F and the cap projection H of
[APERTURE](../d101/APERTURE.md). There is a fixed finite-dimensional real
subspace W inside the aperture, with projection P_W, such that

    ‖P_W (F(n)−F(u))‖ ≥ c₀ d(n,u)

for every pair of axes. To verify this near each axis n, take two small
probe discs in A away from ±n with centres q₁,q₂ such that q₁×n and q₂×n
are independent. At q the azimuth derivative on a tangent v is proportional
to (q×n)·v / |q×n|². The derivative of the tensor with respect to that
azimuth is nonzero. Suitable tensor components averaged against smooth
weights on the discs therefore have independent differentials, by continuity
upon shrinking the discs. The local inverse gives the claimed lower bound
in a neighbourhood. Finitely many such neighbourhoods cover the diagonal
in the compact space of pairs. On the compact remainder HF separates every
pair by the pointwise formula of APERTURE. One real probe gives a nonzero
difference on a neighbourhood of each such pair, and finitely many suffice.
Take the span of all the probes.

Let V project onto W together with all H-applied harmonic vectors of
[TRADE](../d101/TRADE.md) through degree L=⌈B√(a ln a)⌉, with B a large
fixed constant chosen last. Homodyne a real orthonormal basis of this
span. The likelihood at n is Gaussian with mean √a V F(n) and covariance
I/4. A nearest-mean estimate n₀ from the W part alone obeys

    Pr{d(n₀,n)>t/√a | n} ≤ C exp(−c₁ t²)

by the triangle inequality and the fixed-dimensional Gaussian tail. An
approximate minimiser within a unit of the measured minimum gives the same
bound with changed constants, and can be chosen measurably on a dense list.

Set δ=(ln a)⁻² and let K consist of axes in A at least δ from its edge.
Their mass is w−O(δ). Put U=(I−H)F. On the analogous interior of margin
δ/2, along any unit great circle,

    ‖U′‖ ≤ C √ln(1/δ),       ‖U″‖ ≤ C / δ.                         (1)

Indeed differentiating the unit projected direction in APERTURE bounds
the first and second pointwise derivatives by C/ρ and C/ρ², where ρ is
the distance from q to the nearer of ±n. Squaring and integrating against
area O(ρ dρ) from δ/2 gives (1).

For n,u in K with d≤c₂ a^(−1/8), the geodesic stays in the margin δ/2.
Writing Δ=F(n)−F(u) and P_J for the uncut harmonics through J=⌊a^(1/8)⌋,

    ‖V Δ‖ ≥ ‖P_J H Δ‖ ≥ ‖P_J Δ‖ − C d √ln(1/δ) ≥ c₃ d √ln a.

The first inequality holds because P_J H annihilates the orthogonal
complement of V. For the last, sum the even terms through J using
1−Pℓ(cos d) ≥ c ℓ² d² for ℓd≤c₂ in TRADE. For all larger d the W
bound suffices.

Now use a maximal (a ln a)^(−1/2)-separated net of K and take the nearest
full measured mean on that net, with axis n₁. Uniformly for n in K,

    Pr{d(n₁,n)>D √[ln ln a/(a ln a)] | n} ≤ C (ln a)⁻³               (2)

for a sufficiently large fixed D. Indeed the nearest net representative
to n has mean distance O(1) by the full coherent increment estimate.
A candidate at large mean distance T beats it with probability at most
C exp(−cT²) by a one-dimensional Gaussian tail. In the near range, shell
k in net spacing units has O((k+1)²) points by packing, and mean distance
at least c k. Sum the tails from k of order D√ln ln a. In the far range
O(a ln a) points each cost at most C exp(−c a^(3/4)). These estimates are
uniform in B≥1.

## The rank-three interior test

Choose a compact exterior set E of positive incident mass at distance
g>0 from the closed caps. If d(n₀,E)<g/3, use the exterior test below.
For all other outcomes use the following test on K. This decision loses
at most O(exp(−c a)) of interior probability by the coarse estimate.

For homodyne outcome y the joint wave on hard angle n and unobserved
radiation, restricted to K, is

    b_y(n) |√a U(n)⟩ ⊗ |√a (H−V)F(n)⟩,

where b_y is the incident hard amplitude times the quadrature wavefunction
of the measured modes. Its squared modulus gives the joint density in
angle and outcome. The second ket can be replaced by vacuum with squared
error bounded uniformly by

    a ‖(H−V)F(n)‖² ≤ a ‖(I−P_L)F(n)‖² ≤ C a/L² ≤ C/(B² ln a).

The error follows by summing (2ℓ+1)λℓ above L, since (H−V)P_L=0.

In the first ket use its linear Taylor polynomial about n₁ in normal
coordinates ξ₁,ξ₂. For a real coherent ket along a real displacement path
v its second derivative has norm at most C(‖v″‖+‖v′‖²). To check this,
translate the displacement at the expansion point to zero by a fixed real
Weyl shift and differentiate the vacuum, one-particle and two-particle
terms. All higher terms have zero second derivative there. By (1), on
the good event of (2) the ket error in norm is at most

    C [√a / δ + a ln(1/δ)] ln ln a / (a ln a)
      = O((ln ln a)²/ln a).

For each y project onto the span of b_y, ξ₁ b_y and ξ₂ b_y restricted to
K within the good radius in (2) about n₁. The polynomial wave with its
second ket replaced by vacuum lies in this span tensored with the remaining
radiation. Thus the score deficit on this part is at most the **squared**
approximation error by orthogonal projection. On the discarded region
charge the full squared norm. Integrating in y, the interior contribution
is at least

    w − C₄/(B² ln a) − o(1/ln a),

with C₄ independent of B. All tests have hard support in their indicated
region, so amplitudes from outside the support cannot cancel the score.

## Paying for the deficit

On outcomes with d(n₀,E)<g/3 partition E by regular axis cells of diameter
at most (a ln a)^(−1/2), restricting a regular equal-scale grid to E. In
each piece of positive incident mass take the normalised incident hard amplitude on that
piece. The sum of the scores of all these one-dimensional projectors
averaged over **all** outcomes is at least c₅ times the incident mass of E,
with c₅>0 independent of B. Indeed the unconditional kernel has real
overlap exp(−a h) bounded below by c₅ within a cell, by the binary entropy
formula. The incident phase cancels against the projectors.

Retain only cells meeting the ball of radius T/√a about n₀ on the exterior
outcomes, and zero such cells on the other outcomes. The discarded
projectors are bounded by the indicator of the discarded region. Thus
their total cost is at most the joint probability on E of missing the
true cell or choosing the interior test. For T fixed sufficiently large
and a large, the coarse estimate makes this less than half the preceding
lower bound, since T/√a<g/3. At most C_T ln a cells remain per outcome
by packing the original grid. Choose the single one with greatest
conditional score. Its integrated score is at least c₆/ln a with c₆>0
independent of B.

The two tests use disjoint outcomes of the same measurement. Their scores
add and the maximum rank is three. Choose B with C₄/B²<c₆/2 and take a
large, which proves the claim. No postselection factor enters.

## What remains open

This argument leaves the least constant rank and the least mode count
for exact equality unresolved. It uses the real, matched leading cloud and
ideal full-band quadratures in the caps, with no claim about a practical
telescope or unassisted transmission.
