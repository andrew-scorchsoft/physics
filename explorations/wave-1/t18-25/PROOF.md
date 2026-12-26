# Proofs

**Who has checked this.** Two separate AI referees, and no specialist. The first (`REFEREE.md`) checked Theorem 1, the corollary and Theorem 2, and sketched Theorem 3. The second (`REFEREE-2.md`) checked Theorem 1, the corollary and the full proof of Theorem 3, line by line and by brute force, and found no wrong step. Theorem 2 has had only the first check. `README.md` lists what nobody but us has checked.

Notation: for a 2x2 bidoublet P, write x = Tr P†P and Q = s2 P* s2, where s2 is the second Pauli matrix. "Stable" means the quartic part V4 is strictly positive for every non-zero field. If V4 < 0 somewhere, scaling up that field sends the whole potential to minus infinity, whatever the mass and cubic terms are.

The proofs use an angle u for the bidoublet and a shape s for each doublet or triplet. If x = 0, take u = 0. If a doublet or triplet has size zero, take s = 1. The terms containing them are then zero, so the choice changes nothing.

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
- *Case l2 < 0.* Put b = -l2 > 0 and c = l1+l2 > 0, so F = c + bu². Then h is convex. Its slope vanishes when d sqrt(c+bu²) = sqrt(G) b u, that is u² = d²c/(b(Gb-d²)), which needs Gb > d². This lies below 1 exactly when d²(c+b) < Gb², that is d² l1 < G l2². There h = m + sqrt(c(G - d²/b)), which is condition 3. The square root is real, because condition 1 gives b < l1, and with d² l1 < G b² that gives d² < Gb. Condition 2 then follows, because h(1) is not below the minimum. If d² l1 >= G l2², then h falls all the way to u = 1 and condition 2 is the minimum. QED

**What was known.** The step to one angle isn't new in kind. Kannike (2109.01671) tests a more general potential at each fixed value of a ratio k, and 2211.08445 tests both ends of the angle range. So m + sqrt((l1+l2)G) > 0, the test at u = 0, is in both papers. We found no earlier example of the closed form for a minimum strictly between the ends.

## Corollary (PROVED): exactly where the published rule is right

The published rule is conditions 1 and 2. (Its four boxed lines say a1+a2 and a1+a3 are both above -sqrt(l1 G), which is condition 2.)

- If l2 >= 0, the published rule is correct.
- If l2 < 0, it is necessary but not sufficient. For every l1, l2 with -l1 < l2 < 0 and every G > 0 there is an open set of couplings that passes it and is unstable. Take d = 0 and any m with -sqrt(l1 G) < m < -sqrt((l1+l2)G). Small changes keep all the strict inequalities.
- If l2 < 0 but a1+a2 >= 0 and a1+a3 >= 0, the published rule is correct again. There m >= d, so h(u) >= m - du + sqrt(GF(u)) > 0 for all u. The scan in arXiv:2605.20794 takes both sums in [0, 4 pi], so this gap doesn't affect it.

## Theorem 2 (PROVED): a condition missing from the left-right rule

Take the potential of arXiv:1907.07153 with alpha2 = beta_i = 0, the scope of its boxed conditions, and also l2 = l4 = 0, l3 < 0 and l1+l3 > 0 (the last is already on the published list). Put g = min(r1, (r3+2 r1)/4), m = alpha1 + alpha3/2 and D = |alpha3|/2. If D² l1 < 4 g l3², stability requires

m + sqrt((l1+l3)(4g + D²/l3)) > 0.

**Proof.** Use triplets with a single non-zero entry off the diagonal, so that Tr ΔΔ = 0. Either take one triplet alone, or both with equal size. With t the total triplet strength, the triplet part is r1 t² or (2 r1+r3)t²/4, so its smaller value is g t². As in Theorem 1, the mixed term reaches x t (m - Du) and the bidoublet part is (l1 + l3(1-u²))x². So stability needs m - Du + 2 sqrt(g(l1+l3-l3u²)) > 0 for every u. This is h(u) of Theorem 1 with 4g for G, l3 for l2 and D for d, and the case l2 < 0 above gives the stated minimum. QED

This condition is necessary. It doesn't complete the list: the second left-right example in the table below has l3 = 0, where Theorem 2 says nothing, and it is still unstable.

## Theorem 3 (PROVED): which triplet directions are enough to test

Take the potential of arXiv:1907.07153 with alpha2 = beta_i = 0 and r4 = 0. The couplings l1 to l4 can be anything, because the bidoublet is held fixed. Fix the bidoublet and the total triplet strength T. Then the lowest quartic energy is always reached by one of these:

1. one triplet switched off;
2. two triplets of equal size and equal shape;
3. two triplets of unequal size, where the smaller one has Tr ΔΔ = 0.

The third kind can't be dropped, as the counterexample below shows. The first two are needed too, if the lowest energy is to be reached exactly. With r1 = 1, r2 = 1/10 and no bidoublet, one triplet alone is lowest for r3 = 5, and an equal pair is lowest for r3 = 1/2. (There s = 1 is best for both, and the energy is T² + (r3-2)A1A2, where A1 and A2 are the two sizes.)

The idea is the first referee's (sketched in `REFEREE.md`). This is a full proof, and the second referee has checked it.

**Proof.** For a triplet of size A = Tr ΔΔ†, write |Tr ΔΔ|² = (1-s²)A² with 0 <= s <= 1. Since Δ has no trace, |det Δ|² = (1-s²)A²/4, so ΔΔ† has eigenvalues A(1+s)/2 and A(1-s)/2. As in Theorem 1, PP† has eigenvalues x(1+u)/2 and x(1-u)/2. So alpha1 xA + alpha3 Tr PP†ΔΔ† runs over xA(alpha1 + alpha3(1+usc)/2) with c in [-1,1]. The left and right triplets can be turned separately, so each reaches its own lowest value, xA(m - Dus), with m = alpha1 + alpha3/2 and D = |alpha3|/2. Put M = xm and w = xDu >= 0. The terms containing triplets are then

E(A1,s1) + E(A2,s2) + r3 A1 A2, where E(A,s) = (r1 + r2(1-s²))A² + (M - ws)A.

Lower each E over s first.

- *Case r2 >= 0.* E never rises as s rises, so we can take s = 1 for both and E = r1 A² + (M-w)A. With T = A1+A2 and δ = A2-A1, the sum is a constant plus (2r1-r3)δ²/4. Its lowest value is at δ = 0 (kind 2) or |δ| = T (kind 1).
- *Case r2 < 0.* Put k = -r2 and a0 = w/(2k). The part of E that contains s is k(As)² - w(As), lowest at As = min(A, a0). So s = 1 if A <= a0. If A >= a0, then s = a0/A and E = (r1+r2)A² + MA - w²/(4k). Let A1 be the smaller size.
  - If A1 <= a0, then s1 = 1, and the direction is of kind 1, 2 or 3.
  - If A1 >= a0, both triplets are in the second branch. The sum is again a constant plus a multiple of δ², on the range 0 <= δ <= T - 2a0. Its lowest value is at δ = 0, where sizes and shapes agree (kind 2), or at A1 = a0, where s1 = 1 (kind 3, or kind 1 if a0 = 0). QED

This says where to look. It isn't yet a closed list of inequalities, and it doesn't cover alpha2 or beta_i other than zero.

**It fails when r4 isn't zero (NUMERICAL).** The second referee found this example, and we got the same numbers with separate code. Take P = diag(0,1), T = 1, r1 = 1, r2 = -0.824, r3 = 0.734, r4 = 0.034, alpha1 = -0.565 and alpha3 = 1.13. Leaving out the bidoublet's own energy, the lowest value is 0.05909, but the best of the three kinds gives 0.06021. The lowest point is an unequal pair in which both triplets have Tr ΔΔ different from zero.

## Counterexamples (PROVED, exact arithmetic in `scripts/verify.py`)

Couplings not listed are zero. In the "false pass" rows all the inequalities published for that model hold strictly, so each failure survives small changes of the couplings.

| Paper | Couplings | Field | V4 |
|---|---|---|---|
| 2203.11462, false pass | L1=L2=1, L3=-3/2, L4=4, L6=L7=1 | P1=(0,1), P2=(4/5,-3/5) | -23/50 |
| 1907.07153, false pass | l1=1, l3=-24/25, r1=1, r2=1/10, r3=3, alpha1=-97/50, alpha3=31/10 | P=diag(1,2) or diag(2,1), one right triplet entry 9/5 | -779/625 |
| 1907.07153, false pass from unequal triplets (first referee's example) | l1=34/5, r1=1, r2=-19/20, r3=1/4, alpha1=-7/2, alpha3=5 | P=diag(0,1), left triplet [[0,43/50],[0,0]], right triplet [[0,109/50],[93/50,0]] | -12973787/62500000 |
| 2111.08582 and 2605.20794, false pass | l1=1, l2=-49/100, r1=1, r2=2, a1=-7/10, a2=1/5, a3=-1/5 | P=diag(3/4,1), L=(1,0), R=0 | -151/6400 |
| 2206.05024, and 2002.08758 read literally, false pass | l1=l2=l3=1, l4=l5=l6=l7=l9=1/10, l8=-3 | eta=chi=(1,0,0,0), rho=0 | -9/10 |
| 2606.26752, false pass | l1=l2=l6=4, l3=l7=l8=-3/2, l4=5, l5=1/10 | two orthogonal unit doublets, S=1 | -3/2 |

The alternative left-right example also passes the tests at both ends of the angle range used in 2211.08445, so only line 3 of Theorem 1 catches it. In the second left-right example, every direction with one triplet or two equal ones is positive: each reduces to a quadratic in s with a negative discriminant.

False alarms, with a certificate that the potential is positive:

- **2002.08758** rejects l1=l2=l3=1, l5=-1/10, l6=3. With x, y, z the squared sizes of eta, rho and chi, V4 = (x - z/20)² + (399/400)z² + y² + 3yz.
- **2011.11262** rejects lH=l40=l04=1, l22=2, lH20=1, lH02=-1. With H the squared Higgs size, V4 = (H + (p²-q²)/2)² + (3/4)(p²+q²)² + p²q².
- **The 2025 erratum to 2011.11262** accepts that example. Its corrected list still rejects lH=l40=l04=1, l22=2, lH20=3, lH02=-1. There V4 = (H - q²/2)² + (3/4)q⁴ + p⁴ + 2p²q² + 3Hp², which is positive because H >= 0. Both rejections survive small changes of the couplings.
