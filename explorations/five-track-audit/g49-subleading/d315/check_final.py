"""Hostile D315 checks. Standalone, Python and SymPy. No string matching assumed."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial

import sympy as s


# Direct SU(2) x SU(4) Weyl projection. Exterior generators labelled by
# spin and flavour. Added flavours are fundamentals in each mixed orientation.
def singlets(q, added, left=True):
    char = Counter()
    for wedge in combinations(list(product((-1, 1), range(4))), q):
        spin = sum(i for i, j in wedge)
        for extra in added:
            flavours = [j for i, j in wedge] + list(extra)
            if len(flavours) % 4:
                continue
            char[spin if left else 0, tuple(flavours.count(k) for k in range(4))] += 1
    result = 0
    for wi in permutations(range(4)):
        sign = (-1)**sum(i > j for i, j in combinations(wi, 2))
        target = tuple((q+len(added[0]))//4+i-w for i, w in enumerate(wi))
        result += sign*(char[0, target]-char[2, target])
    return result


def degrees(extra, left=True):
    return {q: m for q in range(9) if (m := singlets(q, extra, left))}


assert degrees([()]) == {0: 1, 8: 1}  # body mass removed
assert degrees(list(combinations(range(4), 2))) == {}  # one displacement
assert degrees(list(product(range(4), repeat=2))) == {6: 1}
assert degrees([()], False) == {0: 1, 4: 5, 8: 1}
assert degrees([(i,) for i in range(4)], False) == {3: 4, 7: 2}

# At grade 0 a top photon requires the spin-two irrep at degree four.
# Grant an arbitrary spin/flavour structure to a grade-two top photon.
assert min(i+j for u, i in enumerate([4, 3, 0])
           for v, j in enumerate([4, 3, 0]) if u+v <= 2) == 4
print("Vacuum and photon character tests passed")

# Different on-shell configuration. Use partial-fraction weights to kill
# moments of degree 0,1,2. Integrate the rank-one dotted endomorphisms on S^3.
z = [0, 1, 2, 4]
d = s.Matrix([[1, t] for t in z])
u = s.diag(*(1/s.prod(s.Integer(t-v) for v in z if t != v) for t in z))*d
assert u.T*d == s.zeros(2) and s.kronecker_product(u, s.eye(4)).rank() == 8
assert all(u[[i,j], :].det()*d[[i,j], :].det() for i,j in combinations(range(4),2))
a, b, A, B = s.symbols('a b A B')
prod = s.Poly(s.prod((A+t*B)*(t*a-b) for t in z), a, b, A, B)
mean = sum(coef*factorial(i)*factorial(j)/factorial(5)
           for (i,j,k,l),coef in prod.terms() if i == k and j == l)
assert mean == s.Rational(14, 15)
radial = s.gamma(4)/s.gamma(s.Rational(7,2))
assert s.simplify(mean*radial) == 224/(75*s.sqrt(s.pi))
print("All-bottom unit spinor mean", mean, "mass response", mean*radial)


# Exterior product of 8 actual lambda generators. Keys are (bit mask, J power).
def mul(*factors):
    ans = {(0, 0): 1}
    for poly in factors:
        out = Counter()
        for (m,i), x in ans.items():
            for (n,j), y in poly.items():
                if m & n:
                    continue
                parity = sum((m >> (k+1)).bit_count() for k in range(8) if n & 1 << k)
                out[m | n, i+j] += (-1)**parity*x*y
        ans = out
    return ans


def add(*terms):
    out = Counter()
    for coeff, poly in terms:
        for key, value in poly.items():
            out[key] += coeff*value
    return out


def bilinear(i, j):
    # F_ij = lambda_i Omega lambda_j with two nondegenerate skew blocks.
    x = [{(1 << k, 0): 1} for k in range(8)]
    return add(*[(c, mul(x[4*i+r], x[4*j+(r^1)])) for r, c in enumerate((1,-1,1,-1))])


f, g, k = bilinear(0, 0), bilinear(0, 1), bilinear(1, 1)
j2, jv = {(0, 2): 1}, mul({(0, 1): 1}, g)
v2 = add((1, mul(g,g)), (-1, mul(f,k)))
total = add((1, j2), (2, jv), (1, v2))
rows = []
for n in range(5):
    key = 255, 2*n
    prev = mul(*([total]*(n+1)))
    lead = mul(prev, total)[key]
    assert lead != 0
    row = [s.Rational(-2*(n+2)*mul(prev, term)[key], lead) for term in (j2, jv, v2)] + [1]
    rows.append(row)
print("Eight-lambda response, columns P1 P2 P3 q", rows[:3])
M = s.Matrix(rows)
assert M.rank() == 3 and M*s.Matrix([0,1,1,4]) == s.zeros(5,1)
weights = s.Matrix([[5,-7,3]])
invariant = 3*weights*M[:3,:]
assert invariant == s.Matrix([[-2,8,-20,3]])
assert s.Matrix([[10,-7]])*M[:2,:]-invariant == s.Matrix([[8,0,0,0]])
# Even fixing P1, q and S0 leaves P2 free. Changing only the source chart
# by a displacement factor per dilatino spoils universal matching as well.
assert list(M[:3,:]*s.Matrix([0,1,0,0])) == [0, -s.Rational(8,7), -s.Rational(16,9)]
delta = s.Matrix([[1,-2,1]])
assert delta*s.Matrix([24,12,8]) == s.Matrix([[8]])
print("Weighted invariant and two failure controls passed")

# Outside the analytic grading a second radial profile can defeat the Ward test.
# Combine a grade -4 theta^8 r term with a nonuniform remainder to give
# theta^8 r exp(-r^2)(1 - 3 r^2/2 + 2 r^4/5) at that grade.
r = s.Symbol("r", positive=True)
profile = s.exp(-r*r)*(1-3*r*r/2+2*r**4/5)


def moment(p, insertion=1):
    return s.integrate(insertion*r**p*s.exp(-r*r), (r, 0, s.oo))


ward = moment(7, profile)/moment(7)
hard = moment(4, profile)/moment(2)
soft = moment(5, profile)/moment(3)
assert ward == hard == 0 and soft == -s.Rational(1,80)
print("Ungraded control, lower Ward, hard and extra-radius tests", ward, hard, soft)
