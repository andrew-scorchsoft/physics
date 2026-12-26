# Proofs

Notation: for a 2x2 bidoublet P, write x = Tr P†P and Q = s2 P* s2, where s2 is the second Pauli matrix. "Stable" means the quartic part V4 is strictly positive for every non-zero field. If V4 < 0 somewhere, scaling up that field sends the whole potential to minus infinity, whatever the mass and cubic terms are.

## Theorem 1 (PROVED): the complete rule for the alternative left-right model

The potential is that of arXiv:2111.08582, eq. (pot):

V4 = l1 x² + l2 |Tr Q†P|² + r1(A² + B²) + 2 r2 AB + 2 a1 x(A+B) + 2 a2 [L†PP†L + R†P†PR] + 2 a3 [L†QQ†L + R†Q†QR],

with A = L†L and B = R†R for the two doublets L and R. Put

- G = min(r1, (r1+r2)/2)
- m = a1 + (a2+a3)/2
- d = |a2-a3|/2.

**V4 is strictly positive if and only if**

1. l1 > 0, l1+l2 > 0, r1 > 0, r1+r2 > 0;
2. m - d + sqrt(l1 G) > 0;
3. if l2 < 0 and d² l1 < G l2², then also m + sqrt((l1+l2)(G + d²/l2)) > 0.

**Proof.** Let p >= q be the eigenvalues of PP†, and u = (p-q)/x, between 0 and 1. Then |Tr Q†P|² = 4|det P|² = 4pq = (1-u²)x². For a 2x2 matrix, QQ† = x·1 - PP† and Q†Q = x·1 - P†P. So L†PP†L = xA(1+us)/2 and L†QQ†L = xA(1-us)/2 with s in [-1,1], and likewise for R with its own s'. Every choice of u, s, s', x, A, B is reached by some field, and L and R can be turned independently. So

V4 = F(u)x² + r1(A²+B²) + 2 r2 AB + 2x[(m+eus)A + (m+eus')B],

where F(u) = l1 + l2(1-u²) and e = (a2-a3)/2.

The lowest value over s and s' is 2x(m-du)(A+B). At fixed t = A+B, the lowest value of r1(A²+B²)+2 r2 AB is G t², reached at B = 0 or at A = B. Both minima can be taken together. So V4 > 0 everywhere exactly when, for every u in [0,1],

F(u) x² + 2(m-du) x t + G t² > 0 for all x, t >= 0 not both zero.

That holds exactly when F(u) > 0, G > 0 and h(u) := m - du + sqrt(G F(u)) > 0. F is linear in u², with end values l1+l2 and l1, and G > 0 is the same as r1 > 0 and r1+r2 > 0. This gives condition 1. It remains to find the minimum of h.

- *Case l2 >= 0.* F is concave in u, so sqrt(GF) and h are concave, and the minimum is at u = 0 or 1. Also h(0) = m + sqrt(G(l1+l2)) >= m - d + sqrt(G l1) = h(1). So condition 2 is enough.
- *Case l2 < 0.* Put b = -l2 > 0 and c = l1+l2 > 0, so F = c + bu². Then h is convex. Its slope vanishes when d sqrt(c+bu²) = sqrt(G) b u, that is u² = d²c/(b(Gb-d²)), which needs Gb > d². This lies below 1 exactly when d²(c+b) < Gb², that is d² l1 < G l2². There h = m + sqrt(c(G - d²/b)), which is condition 3. Condition 2 then follows, because h(1) is not below the minimum. If d² l1 >= G l2², then h falls all the way to u = 1 and condition 2 is the minimum. QED

## Corollary (PROVED): exactly where the published rule is right

The published rule is conditions 1 and 2. (Its four boxed lines say a1+a2 and a1+a3 are both above -sqrt(l1 G), which is condition 2.)

- If l2 >= 0, the published rule is correct.
- If l2 < 0, it is necessary but not sufficient. For every l1, l2 with -l1 < l2 < 0 and every G > 0 there is an open set of couplings that passes it and is unstable. Take d = 0 and any m with -sqrt(l1 G) < m < -sqrt((l1+l2)G). Small changes keep all the strict inequalities.
- If l2 < 0 but a1+a2 >= 0 and a1+a3 >= 0, the published rule is correct again. There m >= d, so h(u) >= m - du + sqrt(GF(u)) > 0 for all u. The scan in arXiv:2605.20794 takes both sums in [0, 4 pi], so this gap doesn't affect it.

## Theorem 2 (PROVED): a condition missing from the left-right rule

Take the potential of arXiv:1907.07153 with alpha2 = beta_i = 0, the scope of its boxed conditions, and also l2 = l4 = 0, l3 < 0 and l1+l3 > 0 (the last is already on the published list). Put g = min(r1, (r3+2 r1)/4), m = alpha1 + alpha3/2 and D = |alpha3|/2. If D² l1 < 4 g l3², stability requires

m + sqrt((l1+l3)(4g + D²/l3)) > 0.

**Proof.** Use triplets with a single non-zero entry off the diagonal, so that Tr DD = 0. Either take one triplet alone, or both with equal size. With t the total triplet strength, the triplet part is r1 t² or (2 r1+r3)t²/4, so its smaller value is g t². As in Theorem 1, the mixed term reaches x t (m - Du) and the bidoublet part is (l1 + l3(1-u²))x². So stability needs m - Du + 2 sqrt(g(l1+l3-l3u²)) > 0 for every u. This is h(u) of Theorem 1 with 4g for G, l3 for l2 and D for d, and the case l2 < 0 above gives the stated minimum. QED

This condition is necessary. We don't claim it completes the list.

## Counterexamples (PROVED, exact arithmetic in `scripts/verify.py`)

Couplings not listed are zero. All published inequalities hold strictly in the "false pass" rows, so each failure survives small changes of the couplings.

| Paper | Couplings | Field | V4 |
|---|---|---|---|
| 2203.11462, false pass | L1=L2=1, L3=-3/2, L4=4, L6=L7=1 | P1=(0,1), P2=(4/5,-3/5) | -23/50 |
| 1907.07153, false pass | l1=1, l3=-24/25, r1=1, r2=1/10, r3=3, alpha1=-97/50, alpha3=31/10 | P=diag(1,2) or diag(2,1), one right triplet entry 9/5 | -779/625 |
| 2111.08582 and 2605.20794, false pass | l1=1, l2=-2/5, r1=1, r2=3, a1=-9/10 | P=identity, R=(0,4/3) | -68/81 |
| 2206.05024 and 2002.08758, false pass | l1=l2=l3=1, l4=l5=l6=l7=l9=1/10, l8=-3 | eta=chi=(1,0,0,0), rho=0 | -9/10 |
| 2606.26752, false pass | l1=l2=l6=4, l3=l7=l8=-3/2, l4=5, l5=1/10 | two orthogonal unit doublets, S=1 | -3/2 |

False alarms, with a certificate that the potential is positive:

- **2002.08758** rejects l1=l2=l3=1, l5=-1/10, l6=3. With x, y, z the squared sizes of eta, rho and chi, V4 = (x - z/20)² + (399/400)z² + y² + 3yz.
- **2011.11262** rejects lH=l40=l04=1, l22=2, lH20=1, lH02=-1. With H the squared Higgs size, V4 = (H + (p²-q²)/2)² + (3/4)(p²+q²)² + p²q².
