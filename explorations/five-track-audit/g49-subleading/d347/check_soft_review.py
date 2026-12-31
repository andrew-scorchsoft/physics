"""Independent common-section and off-shell numerator checks. Requires SymPy."""
from itertools import product
import sympy as s

I = s.I
u, y = s.symbols('u y')


def ghost_vertex(a, b, w):
    determinant = s.Matrix([[(a-b)**-2, 1/(a-w)], [b**-2, -1/w]]).det()
    vandermonde = (a-b)*(a-u)*(b-u)
    boson = b**2 * u/(b-u)**2
    return determinant * vandermonde * boson / u


def change(a, b):
    return s.factor(ghost_vertex(a, b, y)-ghost_vertex(a, b, b))


V = s.factor(change(I, -I)-change(-I, I))
endpoint = s.factor(V.subs(u, 0))
assert s.simplify(endpoint + I*(3*y**2-1)/(y*(y**2+1))) == 0
average = s.factor((V + V.subs(y, -y))/2)
assert s.simplify(average + 2*I*u*(y**2-3)/((1+u**2)*(1+y**2))) == 0
for sign in (-1, 1):
    assert s.limit(average, u, sign*s.oo) == average.subs(u, 0) == 0
assert endpoint.subs(y, I/2) != 0
print('Unaveraged vertical endpoint', endpoint, 'averaged primitive', average)


# Complex Euclidean momenta. Use the bilinear product throughout, no conjugation.
D = s.diag(*([1]*4 + [-1]*6))
p = s.Matrix([2, 1, 2, 0] + [0]*6)
k = s.Matrix([0]*4 + [I, 2*I, 0, -2*I, 0, 0])
n = p.dot(p)
q = p+k
ell = D*q/(2*n)
j = s.Matrix([1, 0, 0, I]+[0]*6)
j = j/q.dot(j)


def screen(q, ell):
    assert q.dot(q) == ell.dot(ell) == 0 and q.dot(ell) == 1
    E = s.eye(10) - q*ell.T - ell*q.T
    assert E*q == s.zeros(10, 1) and E**2 == E and E.trace() == 8
    return E


def current(q, ell):
    A = screen(q, ell)*D
    J = q[4:, :]*A.trace()/2 + ((A.T-A)*p)[4:, :]
    assert (A.T-A)[:4, :4] == s.zeros(4)
    assert J == 2*n*ell[4:, :]
    return J


# A reference with components in both blocks and a generic normal direction.
w = s.Matrix([1, 0, 0, 0, 0, 0, I, 0, 0, 0])
w = w/q.dot(w)
assert current(q, j) == s.zeros(6, 1)
assert current(q, w) != s.zeros(6, 1)
assert current(q, ell) == -k[4:, :] == -current(D*q, D*ell)
print('D3 scalar endpoint for reflected reference', list(current(q, ell)))

# An explicit Euclidean Clifford basis checks the q-dependent pure R-NS numerator.
X, Y, Z = s.Matrix([[0, 1], [1, 0]]), s.Matrix([[0, -I], [I, 0]]), s.diag(1, -1)
gammas = [s.kronecker_product(*([Z]*a + [g] + [s.eye(2)]*(4-a)))
          for a in range(5) for g in (X, Y)]


def slash(v):
    return sum((v[i]*gammas[i] for i in range(10)), s.zeros(32))


Q, P = slash(q), slash(p)
assert Q**2 == s.zeros(32) and P**2 == n*s.eye(32) and Q.rank() == 16
for ref in (j, w, ell):
    E = screen(q, ref)
    L = slash(ref)
    # Each column of Q solves the massless Dirac equation.
    A = sum((D[i, i]*gammas[i]*slash(E[:, i]) for i in range(10)), s.zeros(32))
    assert ((A + 2*P*L)*Q).applyfunc(s.expand) == s.zeros(32)
    if ref == ell:
        assert A.applyfunc(s.expand) == -2*s.eye(32)
V3 = gammas[0]*gammas[1]*gammas[2]*gammas[3]
G = s.kronecker_product(*([Z]*5))
for a, b in product(range(10), repeat=2):
    T = gammas[a]*V3*gammas[b]
    assert T.trace() == (G*T).trace() == 0

# A dotted triplet has odd parity with any even photon count. The singlet
# kinetic contraction is independent of the direction of parallel momentum.
momentum = s.eye(2)*p[0]+I*(X*p[1]+Y*p[2]+Z*p[3])
assert (momentum*momentum.adjugate()).applyfunc(s.expand) == n*s.eye(2)
for sigma in (X, Y, Z):
    assert s.expand((momentum*sigma*momentum.adjugate()).trace()) == 0
print('D3 axion and dilatino Clifford checks passed')

# A common linear projection is valid even when the unaveraged multiplier
# cannot be recovered. Test with both sign-even and sign-odd pole terms.
x = s.symbols('x')
def multiplier(sign):
    return 5 + (3 + 7*sign[0]*sign[1])/x
F = sum(multiplier(sig) for sig in product((-1, 1), repeat=8))/256
assert s.expand(F) == 5 + 3/x and F != multiplier([1]*8)
print('Averaging preserves the even pole', F, 'and loses the odd one')

# Keep even displacement contact terms in the *source* to test robustness.
b, c, db, dc, ct, dt = s.symbols('b c db dc ct dt')
radial = [s.Rational(3, m+1) for m in range(3)]
errors = [8*(b+db*r) - (6+m)*(c+dc*r) for m, r in enumerate(radial)]
assert s.expand(3*errors[2]-4*errors[1]+errors[0]) == -2*c
C0, C1 = [ct + r*dt for r in radial[:2]]
assert s.expand(2*C1-C0) == ct
print('Independent displacement shifts cancel in stationary combination')
