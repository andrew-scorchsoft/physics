# D108 · Further check of the spherical rate and implementation

**Verdict.** I found no mathematical counterexample to the rates, including the added local ratio, under the smooth adapted-chart, complete-cap and Poisson assumptions in tests/lower.md. The result gives a sharp exponent for this restricted class. It does not yet give a calibrated finite-density guarantee for passive, incomplete or inferred marks in general. This is an internal mathematical and implementation check. I did not repeat the priority search.

## Normalisation and regularity

The future null normals in the upper class are (∂t ± ∂x)/√P at the cut. Thus θ₋ = 2(∂t log r − ∂x log r)/√P. Using the direct optical first-order expansion, I reran exact symbolic integration of the three response rows. In units P(0) = r(0) = 1, with columns P_t, P_x, r_t, r_x, I get
```
-21/100   0   -77/50       -7/10
-101/800  0   -1151/1200   -133/240
-13/2400  0   -11/400      -7/1200
```
after dividing out the area and G31 gamma factor. I used increments (u+v,v−u) of measure 24uv on the unit time simplex, integrating the scaled anchor coordinate b over [u,u+u′] in the mixed term. G31's minus contrast gives (0,0,2,−2). Restoring units gives precisely the target above, times cut area. The H₁ area constant checks independently from the far fraction integral 4/5 times √3/8.

All contributing near anchors have −d < x < d, and each cap lies inside |x| < 2T. Both marks have the correct orientation, since t−x cannot decrease on any future causal curve. Small normal tubes for each fixed smooth metric suffice to identify G31's linear term. The uniform error argument does not require high derivatives of normal-coordinate maps. In the scaled chart, positive bounded optical factors ensure that the Taylor replacement controls lengths on every causal curve with relative O(d^s) error. This yields absolute O(d^(s+2)) error on the squared interval even at grazing contact. The polynomial comparison has a single smooth local inverse exponential branch on these bounded endpoint sets. The log time-velocity estimate confines any affine maximiser to that branch. The solid-angle product poses no extra condition, since the first and third points are already ordered by transitivity. The volume in the exponential has its own positive uniform lower bound after depth rescaling. Together these justify the uniform integrated Taylor remainder.

## Rate and area division

Each j-level thinned score has variance O((jh)^−2/(k j⁴)), by conditional averaging over independent colours. Multiplication by (jh)²/h gives O(1/(k j²)), and omitting the derivative division gives O(h²/(k j²)). Cauchy–Schwarz suffices for the finite sum. The derivative bias is O(h^(s−1)) and the area bias O(h^s). Thus k of order ρ^((s−1)/(s+1)) balances the derivative errors and the area mean square error is O(ρ^(−s/(s+1))). For the random selector, the good-event log interval has length 2(s−1)/(s+1) < 2, so at most three deterministic powers of two suffice. The count factors for numerator and area add O(ρ^−1) squared risk on this event. For the clipped area D̂ ≥ δ and true D ≥ δ the ratio error is bounded by |Ê−E|/δ + |E| |D̂−D|/δ². No independence or control on a random unbounded numerator is needed. The unknown-density ratio is θ₋ V^(1/4), whose lower pair has common volume. For confidence amplification take the smallest fitting odd number of colours and use a fair or fixed tie rule at zero within each part. This argument uses independent Poisson splitting, not fixed sample size.

The lower alternatives agree on the horizon and preserve both stated marginals on each side, since their full bump support in the slab lies inside |x| < 3a. The factor of 16 in the affinity bound includes the radial Jacobian 2. The integrated and local lower rates match. The missing-mark example has the asserted separate interpretation when the marked surface is allowed to vary.

## Code and small clarifications

Running multiscale.py passed the exact moments, G31 comparison and 1,350 label trials. I also compared both outputs of infer to explicit enumeration of every retained subset and directly differentiated symbolic Lagrange polynomials on 320 random transitive orders and future sets, s = 2 to 5 and N = 1 to 8. All matched at 1e−11 absolute/relative tolerance. infer returns the two components before denominator clipping, as documented.

In the final missing-mark example, make “radial width 4T” unambiguous by writing |x| < 4T. A full width 4T centred at zero would give half-width 2T, which may trim a shifted cap reaching almost 2T+2a. Take T small enough that r stays positive on that enlarged slab. It would also help to distinguish the cap V from the total observation V with a subscript and explicitly define A₀ = 4πr(0,0)² for the general class. The ratio proof itself is sound.
