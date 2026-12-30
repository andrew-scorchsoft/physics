# Scout report: strings

30 December 2026. Nothing here meets the unification bar. One candidate is strong for a narrow but active field, and it bears on our own top-ranked open problem (Q0996).

**Own-repo check.** Closest: Q0996, Q0894 and K16 (screened "SMALLER": a scan of about 1,360 geometric symmetries found no gap at all) and idea T02-38 (never started). The new move is to use *non-geometric* string symmetries, which that scan could not see.

## Candidate 1 (best): the gaps in the lattice weak gravity conjecture are much wider than anyone has written down

**Claim.** Solvable, supersymmetric string models have "coarseness" 8 (16 supercharges) and 24 (8 supercharges). The papers we opened report 5 at most in explicit models.

**Background.** The sublattice weak gravity conjecture says light enough ("superextremal") particles exist at every k-th charge. The smallest such k is the coarseness. Large k weakens the rule's uses.

**Who would act differently.** People who use the sublattice rule and take k to be about 1 to 3 (axion and dark photon bounds, cut-off arguments); the Heidenreich, Reece and Rudelius group and the Vafa group, who both ask how big k can be.

**Papers opened**
- 2201.08380 (review, final section): "the maximum coarseness we encountered was n = 3 ... it is plausible that the sublattice WGC will always be satisfied with a coarseness of O(1)".
- 2502.14951 (secs 1, 2.1, 7.3): explains the mechanism used here, a Z_k symmetry on a twisted circle. Its k = 21 case is "quite mysterious", with no explicit string construction.
- 2603.04494 (abstract, discussion): "how large can the coarseness k be?" is left open. It bounds only the nonabelian part.
- 2502.19468 (abstract, conclusions): says it has "the strongest failure", k = 5 for strings. This is the number to beat.
- 2511.09613 (intro, sec 4, table 1): bounds the order of cyclic symmetries, and says the weak gravity index needs such bounds. It does not work out k. **Closest competitor:** they could do this quickly.
- 1504.07260 (table 1): lists the k = 8 model's symmetry, 1^4 2^-2 4^-2 8^4, with fixed lattice D4(2).

**The argument.** Take a six-dimensional string theory with a symmetry g of order N. Put it on a circle, twisted by g. Circle momentum then comes in units of 1/N. A particle with only that charge has m^2 = m6^2 + q^2/R^2, and the black hole bound is |q|/R. So it is superextremal only if it is massless in six dimensions *and* has the right g-phase. Listing the phases of the finite set of massless states gives a lower bound on k. With 16 supercharges, any such particle must be BPS, so this needs no large-radius limit.

**What I calculated** (scripts in `scouts/strings/`)

| Model | Supercharges | N | Charges mod N with no light particle | k at least |
|---|---|---|---|---|
| Type II on T^4, D4 point (`twist_scan.py`) | 24 | 4 | 2 | 4 |
| Type II on T^4, A2+A1+A1 point | 16 | 12 | 2, 3, 9, 10 | 4 |
| Heterotic on T^4, or type IIA on K3 (`co0_scan.py`) | 16 | 8 | 4 | **8** |
| Heterotic on T^4, asymmetric (`k24_lattice.py`, `k24_glue.py`) | 8 | 24 | 8, 12, 16 | **24** |
| Heterotic at a "quasicrystal" point, orders 36 and 42 (`quasi_scan.py`) | 0 (tree level) | 504 | 334 of 504 | 56 |

- k = 24: I built the lattice explicitly. It is even, has determinant 1 and signature (20,4), is preserved by g, and has no extra massless vectors. The right-moving angles (1/6, 1/6) keep 8 supercharges. NUMERICAL (exact integer arithmetic, one code, no referee). g doesn't double its order on momentum states (`lift_order.py`).
- k = 8: exact from the published symmetry. No root vectors, so the massless phases are only the oscillator ones: 0, ±1, ±2, ±3 mod 8. It misses 4, and every sublattice finer than 8 contains 4. The fixed lattice has determinant 64, matching the published D4(2), and level matching holds. Short argument, unrefereed, so not labelled PROVED.
- Among symmetries of the Leech lattice fixing four directions (a random walk found 32 eigenvalue types), 8 was the largest. So k = 8 may be the *exact* maximum for this whole class. CONJECTURE.
- k = 56 is weaker: no supersymmetry, so loop corrections matter, and I didn't build the lattice.

**How it could still die**
1. *Definition.* At k = 8 only one charge in eight fails, and at k = 24 three in 24. Report the failing fraction too (1/3 in the order-12 case here; known k = 2 cases already reach 1/2).
2. The k = 24 case has 8 supercharges. The argument is safe at large radius; corrections at small radius need a check.
3. Someone did it first. I searched arXiv (coarseness, LWGC, CHL, asymmetric, sublattice) and the web on 30 December 2026 and found no earlier example. Both citation services failed, so forward citations are **not** checked.
4. "So what?" A finite k, however large, doesn't break the sublattice conjecture.

**Fallback.** A table of k and failing fraction for every five-dimensional theory with 16 supercharges obtained this way. It also gives large-k tests of the confined-monopole explanation (2502.14951).

**Honest odds.** Clear answer: 85% that k = 8 and k = 24 survive a referee; 50% for a full maximum in a stated class. Changing minds: 45% among weak gravity specialists, under 5% across physics.

**First step for a team**
1. A fresh agent derives the massless phases of the 1^4 2^-2 4^-2 8^4 model from its one-loop partition function, without seeing our answer.
2. A second agent does forward citations of 2502.14951, 2502.19468, 2603.04494 and 2511.09613.
3. Then maximise k over *all* finite-order elements of O(20,4;Z) that keep 8 supercharges. Characteristic polynomials alone allow k above 100; what limits k is the need for no root vectors. A proved maximum, or a much larger k, is the headline worth having.

## Candidate 2 (spin-off): turn the bound on symmetry order into a bound on k

**Claim.** For any theory made by a twisted circle, coarseness along the circle charge divides the order of g. So the published bounds on cyclic symmetries (2511.09613, table 1: at most 5,040 in six dimensions with 16 supercharges) bound k, and the true maximum with all 16 kept looks like 8. Odds: 60% clear answer, 20% that it matters alone.

## Killed

- **Lattice weak gravity counterexample with no free quotient (Q0894, K16).** My models are all twisted circles, the known mechanism, so they don't answer it.
- **Bigger supersymmetric k from type II on T^4.** Scanned 11 lattices: k never passed 4 with supersymmetry. Supersymmetric quasicrystal pairs gave 6 at most.
- **Trivial centre means no failure (2603.04494), tested with E8 exchange.** By hand: E8's covering radius just saturates the bound. No break.
- **No massless fermions implies a tachyon.** The Faraggi group already scans this (2011.12630, abstract only read).
- **Pattern in the hardest corner (Q0998), species scale and distance rate bounds, smallest rank (Q0215).** Not attempted.
- **Standard Model global structure and fractional charges in string models.** Not calculated. Established literature; no sharp new question found.
