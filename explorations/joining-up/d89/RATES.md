# How close can one get to the PPT line?

**PROVED for the specified moment classes.** Write Δ = r²/H − x as in [the upper bound](SMOOTH.md), and N for the ordinary normalised Bell negativity. At bounded H and bounded vacuum first moment s, the largest possible positive gap has order √N for singles and for pairs in distinct modes. With a uniform exponential tail on the vacuum it can instead have order N log(1/N), and cannot exceed that order. These are worst-case orders for small allowances on N, with fixed sufficiently generous moment bounds. They do not give optimal constants or the optimum at every prescribed heat. For singles H = 1, so the first statement places no restriction on the matter output.

## Exponential tail

Assume Tr[P exp(τ number)] ≤ B for fixed B and τ > 0 on the span. In the [same sector proof](SMOOTH.md), replace f_j by 1 for j ≤ K and 0 above, K a positive integer. The Q estimate is unchanged. The excess of the P coefficient above n̂_h on sector i is at most (1+i) times the indicator of i > K. For K ≥ 1/τ its total is at most B(1+K) exp(−τK), by monotonicity. The diagonal repairs cost together at most 4(K+ℓ)N. Taking K the ceiling of log(1/N)/τ gives Δ ≤ O(N log(1/N)) for small N, directly from (1).

To see sharpness, use [the geometric-tail example](cell.md) with fixed a,b,λ. Its total-number exponential moment is uniformly bounded for τ with b exp(ℓτ) < 1. Only one transposed block has a negative eigenvalue. For any one altered link with unmodified PPT diagonals p = p_{i+1} and q = q_i and new coherence c, the contribution to Bell negativity is

    (c²−pq) / [√((p−q)²+4c²) + p+q].

This is the smaller quadratic root in magnitude, with the Bell factor ½ included. Here c = (1+λ)√(pq), and q/p = f_m/Z stays bounded below for both probes. Thus N is comparable to p_{m+1}, of order a^m. The gap is of order m p_{m+1}, as required. For the asymptotic claim use L = 2m+2, rather than the fixed padding length in the numerical test.

## First moments alone

Here the upper bound is [equation (1)](SMOOTH.md). To match it, use a broad rare component. Take an integer m ≥ 4 and L = m². We give finite channels on two ladders. For a pair these are |i,i⟩ and |i,i+m⟩, with h first and g second, 0 ≤ i ≤ L. For singles use two copies of |i⟩ with orthogonal flags, then discard the flag. Equivalently for singles add the two sets of output blocks. This preserves response and number and cannot raise negativity, by the trace-norm triangle inequality on the transposed blocks.

Use the diagonal and raising-link construction of [cell.md](cell.md) on each ladder. Normalise the probabilities across **both** ladders. Let

    p_i = A 2^(−i) on the first,      p_i = A m^(−2) exp(−i/m) on the second,
    q_i = f_i p_{i+1}/Z,

where f_i = i+1 for singles and f_i = (i+1)/(i+1+b) for pairs, with b = 0 on the first ladder, m on the second. Use the same padding convention at L+1 as before. Set c_i = √(p_{i+1} q_i) initially. The CP test passes because each p is geometric and each f is nondecreasing. On the second ladder only, for m ≤ i < 2m, multiply c_i by 1+ε with ε = 1/(20m). This also passes CP. Indeed the squared ratio allowed is f_{i+1}/f_i. For pairs it exceeds 1 by

    m / [(i+1)(i+2+m)] ≥ 1/(7m),

and for singles the excess is 1/(i+1). Both exceed 2ε + ε². The flagged channels are trace preserving on summing the two ladders. The pair ladders are already orthogonal, so no flag is needed there.

A and Z are bounded above and away from zero. The first ladder contributes fixed positive amounts. The second has mass O(1/m) in P and first h moment O(1), by summing geometric series. In the pair case g adds m times the second ladder's mass, again O(1), and f_i ≤ 1 gives the same bounds for Q up to constants. For singles Q need not have bounded first moment. Denote by x and t the sums across both ladders of the corresponding quantities in [cell.md](cell.md) and put

    u = ε Σ_{m≤i<2m} (i+1) p_{i+1}    on the second ladder.

Indeed each matrix element is √(i+1) for singles or √[(i+1)(i+1+b)] for pairs. Hence as before r = (x+u)/√Z and H = (x+t)/Z. Now t is O(exp(−m)), while u is of order 1/m since each of the m probabilities there is of order 1/m². Thus Δ is positive of order 1/m. In particular r tends to a positive finite value.

For the flagged output, the root formula above gives each altered link a negativity at most (2ε+ε²) p_{i+1}. All other blocks are PPT. Summing gives N ≤ O(1/m²), also after flag removal. The upper bound Δ ≤ O(√N) forces the reverse order too. For either construction, choosing m to fit a small specified ceiling on N loses at most a constant factor (geometric or inverse-square spacing). This proves the sharp orders. For pairs the sum of the absolute changes in the coherences is also O(1/m²), so the upper bounds on channel distance and optimised negativity in [cell.md](cell.md) apply by summation.

**Checks.** `OPENBLAS_NUM_THREADS=1 python -B cell_rates.py` tests the broad example at six m from 10 to 160 using the quadratic roots. At 10 and 14 it also diagonalises the entire blocks independently, including a test discarding the single-particle flag. At 160 both mΔ values were .01642 and the m²N values with flags were .00574 (single) and .00310 (pair). For the geometric example see the two methods in [cell.md](cell.md).

**Scope.** The pair lower example is asymmetric in the two packet occupations. It matches the bound relative to n_h, not necessarily relative to the larger vacuum occupation. The upper estimate uses the total vacuum occupation too. The exponential improvement assumes a tail bound on this total that does not deteriorate along the sequence.

**What remains open.** What happens for pairs with a symmetry forcing equal occupation in the two packets on every trial, or for a specified local relativistic dynamics?
