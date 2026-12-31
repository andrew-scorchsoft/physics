"""D356 ORBIT. Test the isolated disk algebra and the six-dimensional heat tail.

These checks take the disk Ward equations as input. They cannot test a ghost
lift, endpoint smoothness or the interchange of the zero-gap and long-tube limits.
"""
from functools import reduce
from operator import mul

import sympy as s

# Five Pauli pairs. Restrict the symmetric bilinear C gamma to positive chirality.
X, Y, Z = (s.Matrix(a) for a in ([[0, 1], [1, 0]], [[0, -s.I], [s.I, 0]],
                                [[1, 0], [0, -1]]))
gamma = [s.SparseMatrix(s.kronecker_product(*([Z]*j + [P] + [s.eye(2)]*(4-j))))
         for j in range(5) for P in (X, Y)]
for i, a in enumerate(gamma):
    for j, b in enumerate(gamma):
        assert a*b+b*a == 2*int(i == j)*s.eye(32)
C = reduce(mul, gamma[1::2])
positive = [j for j in range(32) if j.bit_count() % 2 == 0]
assert (-s.I)**5*reduce(mul, gamma) == s.diag(
    *[1 if j in positive else -1 for j in range(32)])
G = [(C*a).extract(positive, positive) for a in gamma]
assert all(g == g.T for g in G)
assert s.Matrix.hstack(*[g.vec() for g in G]).rank() == 10

# Null over C with a bilinear, not Hermitian, metric.
e = s.eye(10)
waves = [e[:, j]+sign*s.I*e[:, j+1] for j in range(0, 10, 2) for sign in (1, -1)]
assert all(k.dot(k) == 0 for k in waves) and waves[0].dot(waves[1]) == 2
assert s.Matrix.hstack(*waves).rank() == 10
slashes = [sum((x*g for x, g in zip(k, G)), s.zeros(16)) for k in waves]
assert s.Matrix.hstack(*[g.vec() for g in slashes]).rank() == 10


def factor(g):
    # Each nonzero 2x2 block in this frame is [[0,v],[v,0]].
    xi = s.zeros(16, 8)
    blocks = [(i, j, v) for (i, j), v in g.todok().items() if i < j]
    for a, (i, j, v) in enumerate(blocks):
        xi[i, 2*a], xi[i, 2*a+1] = 1, s.I
        xi[j, 2*a], xi[j, 2*a+1] = v/2, -s.I*v/2
    assert xi*xi.T == g and g.rank() == xi.rank() == 8
    return xi


frames = [factor(g) for g in slashes]
assert s.Matrix.hstack(*frames[:2]).rank() == 16
print("Chiral Clifford matrices, ten independent brackets, two rank-eight frames OK")


# Exterior polynomials in Theta_0,...,Theta_15,eta_0,...,eta_7 in this order.
# All coefficients below are small Gaussian integers, exact in complex arithmetic.
def left(poly, row, derivative=False):
    result = {}
    for j, value in row:
        bit = 1 << j
        for mask, c in poly.items():
            if bool(mask & bit) == derivative:
                sign = (-1)**((mask & (bit-1)).bit_count())
                key = mask ^ bit
                result[key] = result.get(key, 0) + sign*value*c
    return {m: c for m, c in result.items() if c}


def add(a, b):
    c = a.copy()
    for m, v in b.items():
        c[m] = c.get(m, 0) + v
    return {m: v for m, v in c.items() if v}


for xi, g in zip(frames[:2], slashes[:2]):
    # exp(Theta Xi eta) factors into eight commuting even binomials.
    D = {0: 1}
    for a in range(8):
        column = [(j, complex(v)) for j, v in enumerate(xi[:, a]) if v]
        D = add(D, left(left(D, [(16+a, 1)]), column))
    assert max(m.bit_count() for m in D) == 16
    # U acting on the plane wave contributes i*i times the slashed momentum.
    U = [[(j, -complex(v)) for j, v in enumerate(g[i, :]) if v] for i in range(16)]
    for i in range(16):
        row = [(16+a, complex(v)) for a, v in enumerate(xi[i, :]) if v]
        BD = left(D, [(i, 1)], True)
        assert BD == left(D, row)
        assert left(D, U[i]) == left(D, row, True)
        for j in range(16):
            bracket = add(left(left(D, U[j]), [(i, 1)], True), left(BD, U[j]))
            expected = {m: -complex(g[i, j])*v for m, v in D.items()} if g[i, j] else {}
            assert bracket == expected
print("Both waves through eta^8, B D = M D, U D = N D, {B,U} D = -k.G D OK")

# Direct radial integration, a = c T. The r=2 row is an amplitude only.
p, a = s.symbols('p a', positive=True)
area = 2*s.pi**3/s.gamma(3)
for r in range(3):
    for j in range(5):
        power = 3+s.Rational(j, 2)-r
        integral = s.integrate(p**(5+j-2*r)*s.exp(-a*p**2), (p, 0, s.oo))
        value = area*integral/(2*s.pi)**6
        assert s.simplify(value - s.gamma(power)*a**(-power)/(128*s.pi**3)) == 0
        assert s.simplify(a*value.diff(a)+power*value) == 0
# Project the phase onto its S^5 average. u is the cosine to the separation.
u = s.symbols('u', real=True)
moments = [s.integrate(u**n*(1-u*u)**s.Rational(3, 2), (u, -1, 1)) for n in range(3)]
assert moments[1] == 0 and -moments[2]/(2*moments[0]) == -s.Rational(1, 12)
print("Six-dimensional heat moments j=0,...,4 for r=0,1,2 and -h p^2/12 OK")
