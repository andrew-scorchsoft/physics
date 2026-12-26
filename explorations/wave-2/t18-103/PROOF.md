# Proofs for T18-103

**An AI referee read this page line by line on 26 December 2026 ([REFEREE.md](REFEREE.md)). It derived Theorem A for itself first, and found no wrong step in Theorem A or its corollary. No specialist has checked it.** After the report we added the condition on rho4 for 2012.13686, narrowed the last section, and repeated a condition in the corollary. No second referee has read those changes. The steps are elementary, and `scripts/theorem.py` tests Theorem A by brute force.

## Set-up

The fields are a bidoublet P (a complex 2x2 matrix) and two triplets L and R (traceless complex 2x2 matrices). Write Q = s2 P* s2, with s2 the second Pauli matrix. The quartic part of the potential in eq. (4) of arXiv:1907.07153v2, with alpha2 real and beta = 0, is

V4 = l1 x² + 2 l2 Re(z²) + l3 |z|² + 2 l4 x Re z
 + r1 (A² + B²) + r2 (|Tr LL|² + |Tr RR|²) + r3 AB + 2 r4 Re(Tr LL (Tr RR)*)
 + (a1 x + 2 a2 Re z)(A + B) + a3 (Tr PP†LL† + Tr P†P RR†),

where x = Tr P†P, z = Tr PQ†, A = Tr LL† and B = Tr RR†.

Since |z| = 2 |det P|, we can write z = x e exp(iw) with 0 <= e <= 1. Every pair (e, w) occurs. The eigenvalues of P†P, and of PP†, are x(1 ± u)/2 with u = sqrt(1 - e²). Put

- F(e, w) = l1 + 2 l2 e² cos 2w + l3 e² + 2 l4 e cos w,
- G(e, w) = a1 + 2 a2 e cos w + a3/2 - (|a3|/2) sqrt(1 - e²).

"Has a floor" below means V4 > 0 for every field that isn't zero.

## Theorem A (PROVED)

Suppose r1 > 0, r2 >= 0, r3 >= 2 r1 and |r4| <= r2 + (r3 - 2 r1)/2. Then the potential has a floor **if and only if**, for every e in [0, 1] and every w,

F > 0 and G + 2 sqrt(r1 F) > 0.

These conditions on r1 to r4 are part of the rule 1907.07153 gives for a vacuum of the right kind.

**Step 1: the triplets alone.** Let p = |Tr LL|/A and q = |Tr RR|/B, both in [0, 1] (use 0 if a field vanishes). The part of V4 with triplets only, minus r1 (A + B)², is at least

r2 (p²A² + q²B²) + (r3 - 2 r1) AB - 2 |r4| pq AB = r2 (pA - qB)² + AB [ (r3 - 2 r1) + 2 pq (r2 - |r4|) ].

The bracket is linear in pq. At pq = 0 it is r3 - 2 r1 >= 0. At pq = 1 it is 2 [ r2 + (r3 - 2 r1)/2 - |r4| ] >= 0. So it is never negative, and the triplet part is at least r1 (A + B)².

**Step 2: the mixed part.** A traceless R has R² = -det R times the identity, so |Tr RR| = 2 |det R|. The eigenvalues of RR† are therefore B(1 ± sqrt(1 - q²))/2. Von Neumann's trace inequality puts Tr P†P RR† between xB(1 - u sqrt(1 - q²))/2 and xB(1 + u sqrt(1 - q²))/2. For either sign of a3,

a3 Tr P†P RR† >= xB ( a3/2 - (|a3|/2) u ).

The same holds for L. So the whole mixed part is at least x (A + B) G.

**Step 3: put them together.** With S = A + B we have V4 >= F x² + G x S + r1 S². For x, S >= 0 and not both zero, this is positive exactly when F > 0, r1 > 0 and G + 2 sqrt(r1 F) > 0. That proves "if".

**Step 4: the bound is reached.** Take L = 0 and R with R² = 0. Then q = 0, and the triplet part is exactly r1 B². RR† has eigenvalues B and 0, and we can turn R so that Tr P†P RR† sits at the end that suits the sign of a3. So V4 = F x² + G x B + r1 B² for all x, B >= 0, which proves "only if". ∎

In words: in this region the worst case always has a single triplet with Tr RR = 0. The second gap found in wave 1 (two unequal triplets) needs r2 < 0 and can't happen here.

## Corollary (PROVED): closed form when a2 = l4 = 0

This has the same shape as the rule of Bonilla, Fonseca and Valle (1508.02323, section 3) for one doublet and one triplet, and uses the same kind of argument.

Put k = l3 - 2|l2|, d = |a3|/2 and m = a1 + a3/2. Under the conditions of Theorem A the potential has a floor exactly when

1. l1 > 0 and l1 + k > 0,
2. m - d + 2 sqrt(l1 r1) > 0, and
3. if k < 0 and d² l1 < 4 r1 k², also m + sqrt( (l1 + k)(4 r1 + d²/k) ) > 0.

**Proof.** The lowest F over w is l1 + k e² = (l1 + k) - k u², and G doesn't depend on w. So we need g(u) = m - d u + 2 sqrt( r1 (l1 + k - k u²) ) > 0 on [0, 1].

- If k >= 0, both u-dependent terms fall as u grows, so the lowest value is g(1), which is line 2.
- If k < 0, g is convex. Its slope vanishes where 4 r1 k² u² = d² (l1 + k + |k| u²). That point lies below u = 1 exactly when d² l1 < 4 r1 k². This also gives 4 r1 |k| > d², because l1 > |k|. The value there is line 3. Otherwise the lowest value is again g(1). ∎

**When the end tests are enough.** If k >= 0, or if k < 0 and a1 + a3/2 >= 0, lines 1 and 2 decide. In the second case line 3 holds by itself. So **when a2 = l4 = 0**, an error in this region needs l3 < 2|l2| **and** a1 < -a3/2. With l4 not zero that's FALSE: the plotted square of 1907.07153 in the table below has l3 = 3, l2 = 1/2 and l4 = -1/2, passes the list and has no floor.

**The gap is still real there.** The first wave-1 counterexample (l1 = 1, l3 = -24/25, r1 = 1, r2 = 1/10, r3 = 3, a1 = -97/50, a3 = 31/10, the rest zero) meets every condition of Theorem A. It passes the published list and has no floor.

## Why the printed points that used the list are safe (PROVED)

Each point below meets the conditions of Theorem A, and each has G >= 0 with F > 0, or passes the end tests.

- **1907.07153, benchmark of section 6.** a1 and a1 + a3 are positive, so G >= 0. And l4² = 1/4 < l1 (l3 - 2|l2|) = 2, so F > 0.
- **1907.07153, eq. (7.1).** All printed couplings are zero or positive, with l2 = l4 = 0. F and G can't be negative.
- **2012.13686, five benchmarks and the scan.** Here l2 = l3 = l4 = a2 = 0, so k = 0 and the end tests are complete. The list contains both. **This needs |r4| <= r2 + (r3 - 2 r1)/2.** The paper never prints r4 (rho4), but its Appendix B asks for exactly this, strictly. That allows |r4| up to 0.96 for BP1 to BP4 and 1.5 for BP5. `scripts/benchmarks.py` sets r4 = 0.

`scripts/benchmarks.py` applies the same argument to 13 more printed points that didn't use the list. All have l2 = l4 = a1 = 0 and l3, a3 >= 0. Eight have a2 = 0, so F > 0 and G >= 0. Five have a2 not zero. There G >= -2|a2| e and F >= (l1 + l3) e², with F > 0 at e = 0, so r1 (l1 + l3) > a2² is enough, and all five pass.

## Exact failures (PROVED at tree level with the printed couplings)

Each line can be checked by hand. L = 0 throughout, and R = 0 unless given.

| Paper | Couplings | Direction | V4 |
|---|---|---|---|
| 2612.12540v1, benchmark | l1 = 0.124, l2 = 0.75, l3 = 0.4, \|l4\| = 1 | P = diag(7, -2) | -282521/250 |
| 1401.3345v2, settings in the last appendix | l1 = 0.118, l2 = 0.2, l3 = -0.234, l4 = 0 | P = diag(1, i) | -258/125 |
| 2501.14669v2, Appendix D | 0.0078, 0.30, -0.30 (two doublets h, H) | \|h\|² = 2, \|H\|² = 1, h†H = 0 | -168/625 |
| 1907.07153v2, Fig. 2 plane at (a3, l1) = (-3.7, 2.6) | l2 = 1/2, l3 = 3, l4 = -1/2, r = (1, 1/2, 3, -1/2), a1 = 1/2 | P = diag(1/18, 1), R with single entry 5/4 | -3661/1679616 |

**The whole scan of 2612.12540.** Its Table 2 has l1 in [0.12, 0.13], l2 in [0.7, 0.8], l3 in [0.3, 0.5] and l4 in [-1.0, -0.9], and its potential carries -l4. At P = diag(7, -2) we have x = 53 and z = -28. So V4 = 2809 l1 + 784 (2 l2 + l3) - 2968 |l4|. This is largest at l1 = 0.13, 2 l2 + l3 = 2.1 and |l4| = 0.9, where it is -659.63. Every scanned point has no floor, whatever the other couplings are. ∎

**2501.14669.** With h†H = 0 its terms 4 to 7 vanish and V4 = c1 |h|⁴ + c2 |H|⁴ + c3 |h|²|H|². This can be negative exactly when c3 < -2 sqrt(c1 c2) = -0.097. The printed c3 is -0.30. The paper tests c1 + 2 c2 + c3 > 0 instead.

## The four-line rule isn't enough (PROVED)

The rule l1 >= 0, r1 >= 0, r1 + r2 >= 0, r1 + 2 r2 >= 0 doesn't contain l4. At P = diag(1, -1), V4 = 4 (l1 + 2 l2 + l3 - 2 l4). Any point with 2 l4 > l1 + 2 l2 + l3 has no floor, whatever the r couplings are. `scripts/shortrule.py` gives one inside every limit on the quartic couplings printed in 2506.09319, eqs. (5.5) to (5.9) and (5.11): l1 = 637/3000, l2 = 1/20, l3 = 1/10, l4 = 1/2, with V4 = -1763/750. Its l1 follows the paper's eq. (3.20) with 0.129 for the Standard Model coupling. A smaller value only makes V4 lower.

**What this doesn't say.** An earlier version of this page said "inside every limit printed". That's FALSE: the point breaks eq. (5.4), a limit on the mass terms, which can't have been applied as printed (see the README). And the direction diag(1, -1) has kappa2 < 0. If kappa1, kappa2 and every quartic coupling are positive, every term of the paper's polynomial is positive and it can't fall.
