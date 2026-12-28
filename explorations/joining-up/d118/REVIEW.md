# D118. Adversarial check of the rank-one limit

28 December 2026. I received the claim and the D101 model before reading
[LIMIT](LIMIT.md). I checked the argument in the version with SHA-256
`747a2cab7b30512e7f6e589ceca3c623252554064fd19d6a1e43049b814b620a`.
**I found no gap in the rank-one limit under the stated assumptions.**
This is an AI proof check, with the cited Gaussian theorem as an input.
It is neither specialist review nor a priority search. The exact finite
cap threshold is a separate question.

## What I tried to break

* A packet narrower than the angular resolution could make an unmeasured
  rank-one test succeed even at exponent zero. An atom could do the same.
  Neither is a fixed bounded density. A fixed packet may be very uneven,
  but the effect bound controls an L² approximation of its amplitude
  uniformly over all strategies and all a.
* High-frequency modes could concentrate resolution on the heaviest part
  of that packet. A complex subspace could also transfer a large, rapidly
  varying phase even when its displacement **increments** are small.
  Enlarging to the low degrees plus the projected high subspace retains
  every original measurement. After centring all factors, the Weyl
  phases sum to a constant zero because the full Gram kernel is real.
  The high projection can then be removed at small cost. Replacing it
  before cancelling the phases would have required another argument.
* A single comparison extending over separated patches might beat a
  calculation that first measures a patch. Conversely, revealing a
  patch label for the lower bound would give the device uncharged
  information. The inequalities below and the actual pilot construction
  address the two directions separately.
* A non-Gaussian measurement or a joint measurement across the two
  tangent directions could defeat a one-coordinate homodyne calculation.
  The Gaussian result used in LIMIT optimises over both possibilities.

## A check on localisation that avoids a tail estimate

For a positive conditional angular block D and the windows in LIMIT,

    D = ∫ D^(1/2) W_z² D^(1/2) dμ(z),
    ‖D‖ ≤ ∫ ‖W_z D W_z‖ dμ(z).

The last step uses equality of the norms of B*B and BB* with
B = W_z D^(1/2). It gives the required upper bound directly for every
outcome, allowing the comparison and then the measurement to depend
on z. One can start with finite strategies as in D101.

For the lower bound the constructed receiver has a nonnegative
integrand in the angular double integral. The folded amplitude can
be taken nonnegative. All the optical isometries, displacements and
homodynes used for this receiver are real in displacement coordinates.
Their position wavefunctions are nonnegative Gaussians, the ignored
overlaps are positive and the angular test can be taken nonnegative,
including its support cut. Thus multiplication by 0 ≤ J ≤ 1 only
reduces its score. This direction uses the *same* device for all z.
These one-sided checks suffice for the limit, independently of the
stronger two-sided estimate in LIMIT.

I also checked that stronger estimate. With L of order a^(c/2) and
c above the original exponent, m/L² tends to zero. The discarded
area in both exceptional-set estimates is O((m/L²)^(1/2)). For the
vector Poincaré estimate one can use the full gradient norm in each
ball, apply the scalar inequality in each component, sum the squares
and then telescope the vector averages. No factor equal to the dimension
enters. The tail from L to order a^((1+c)/4) supplies a logarithmic
interval of length (1−c) log(a)/4 up to bounded errors. Above the
small-distance range, a min(d²,L⁻²) is at least of order a^((1−c)/2).
The small Lipschitz and size bounds on the removed part control the
two terms in this minimum. Finally the sum of squared integrals in
the window error is bounded by ∑ᵢ ∫ f² qᵢ = 1. This avoids any cost
growing with the number of outcomes. The lower-bound use of this
lemma counts the modes **actually used** at exponent c, even when
the allowed budget has exponent one or more.

## Tangent experiment and constants

The entropy expansion gives 2h(sin²(d/2)) = d² log(1/d) + O(d²).
At s² = 2/(a log a) this gives unit squared slope after multiplication
by a. The low-degree coefficient is
½ ∑ (2ℓ+1) ℓ(ℓ+1) λ_ℓ over even ℓ, hence log L + O(1).
The displacement remainder on a bounded rescaled ball is
O(√a L s²) = o(1). The projected high increment costs at most
O(a s² m/L²) in integrated squared norm there, with ball-dependent
constants. This integrated estimate suffices since one integrates the
window *vectors* with their weights and applies Cauchy–Schwarz.
There is no division by a small local prior. Real polarisation of the
remaining full high Gram gives two independent limiting directions
with squared slope 1−c.

I opened [Gao and Adesso](https://arxiv.org/pdf/2611.33955), p. 2,
Theorem 1 and equations (1)–(4), and supplement §SV, (S50)–(S53).
The conditional quantity at order infinity takes the logarithm **after**
averaging the largest marginal eigenvalue. Additivity of that logarithmic
quantity yields multiplication of the optima for the independent
coordinates. Finite T gives a finite-energy state, including on the
angle factor viewed as a canonical coordinate. The paper uses twice
the ordinary covariance, which scales both sides of the seed constraint
equally. A finite accessible POVM gives an ensemble bound by expanding
each effect's square root against an orthonormal basis and applying the
triangle inequality to the resulting positive marginal blocks. No
assumption that every ensemble can be realised by a finite POVM is needed.
I checked the theorem's scope, without re-proving that paper.

In ordinary covariances put e = (1,0)ᵀ, b² = 1−c and u = (1,b)ᵀ.
The position matrix is X = T² uuᵀ + diag(0,1/4). Tracing out the
accessible ket gives momentum noise c eeᵀ. The inverse update gives

    (X⁻¹ + 4c eeᵀ)⁻¹ = X − 4c T⁴ uuᵀ/(1+4cT²).

This verifies both the rank-one interval for the seed and its lower
endpoint V = T²/(1+4cT²). Removing a quadratic phase leaves a feasible
real seed and cannot reduce its maximal product overlap. Integrating
the real kernel against exp(−k x²/(4v)), k² = 1+4b²v, gives eigenvalue
2/(1+k). The kernel is strictly positive, so a larger eigenvalue would
have a nonnegative eigenvector orthogonal to this positive function,
which is impossible. The expression decreases with v. Position
homodyne gives exactly v = V. Taking T to infinity *after* the local
limit gives 2√c/(1+√c) per coordinate. At c = 1/4 this yields 4/9
on the plane. The inverse relation is α = η/(2−√η)².

## Pilot, caps and endpoint checks

The contraction P_L A can be implemented on the selected span because
it vanishes on its orthogonal complement. Completing to an isometry
retains the unused ports in the ignored radiation. On a fixed compact
interior the missing field changes by O(√a s) = o(1) across a bounded
rescaled ball. In the pilot proof take a maximal s-separated net, so
both covering and packing hold. The near range uses only degrees
through order a^(c/4), well below L. In the far range the squared
mean separation is at least of order a^(1−c/2), overwhelming the
O(a log a) candidate count.

The estimate t need only be tight at scale s for fixed pilot fraction.
On bounded rescaled sets, parallel transport changes the normalised
derivative directions by O(Ls) or less. The displacement at t shifts
the main mean by −√h u. Translating the integration variable by +√h u
therefore removes the pilot dependence from the limiting test. This
translation is an accounting identity. The device uses t and y alone.
The omitted pilot records are controlled by their diagonal probability,
and the remaining errors sum in squared norm because the pilot likelihoods
integrate to one at each axis. Restoring the pilot and tracing it out
leaves squared slope 1−h, including the spent pilot intensity. With
the Gaussian window the test's centre error is O_P(1/T) and its width
has the stated limit. Sending the pilot fraction down only afterwards
avoids any need for a uniform estimate as that fraction vanishes.

Tests supported in a compact cap interior ignore the exterior exactly.
For the converse the exterior compression costs O(a) lines at fixed
accuracy against angular norm O(1/(a log a)), hence gives vanishing
rank-one score after the accuracy limit. Positivity controls interference
with the interior by the geometric mean. The edge strip has arbitrarily
small mass. This also handles w = 0 and w = 1. The exponent endpoints
follow by monotonicity and continuity from the relevant side.

The argument determines a limiting score. It does not decide the sign
of a finite-a correction at a critical mode budget or the efficiency of
a finite-time receiver.
