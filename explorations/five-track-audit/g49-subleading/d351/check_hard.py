"""D351. Physical cut budgets and scalar Schwinger limits. No SFT contact model."""
from itertools import product
import sympy as sp
import mpmath as mp


def partitions(n, m):
    """Photon multiplicities of the m disks passing the degree bound."""
    return {tuple(sorted(a)) for a in product(range(2*n + 1), repeat=m)
            if sum(a) == 2*n and 4*a.count(0) + 2*a.count(1) == 8}


for n in range(3):
    assert not partitions(n, 1)
    assert partitions(n, 2) == ({(0, 0)} if n == 0 else set())
assert partitions(1, 3) == {(0, 0, 2), (0, 1, 1)}
assert partitions(2, 3) == {(0, 0, 4)}
assert not partitions(0, 3)
assert not partitions(1, 4)
assert partitions(2, 4) == {(0, 0, 2, 2), (0, 1, 1, 2), (1, 1, 1, 1)}
assert not partitions(2, 5)
for bulk_degree, photon_degree in [(8, 0), (0, 8)]:
    k = 16 - bulk_degree - 2*4
    assert photon_degree + 8 - k == 8
    assert k == photon_degree
# det(xi)^2 up to normalisation. 6-vector in antisymmetric coordinates.
a, b, c, d, e, f = sp.symbols('a b c d e f')
q = sp.Matrix([[0,a,b,c],[-a,0,d,e],[-b,-d,0,f],[-c,-e,-f,0]])
eps = sp.Matrix([[0,1],[-1,0]])
assert sp.expand(sp.kronecker_product(eps,q).det() - (a*f-b*e+c*d)**4) == 0
print("admissible m=3 partitions by photon number:", [sorted(partitions(n,3)) for n in range(3)])

# Physical null rays for the overlapping open poles. Generic four null
# photon vectors with total zero and non-null pair sums in signature +---.
photons = [(1,0,0,1), (1,0,0,-1), (-1,1,0,0), (-1,-1,0,0)]
metric = sp.diag(1,-1,-1,-1)
assert sp.Matrix(photons).T*sp.ones(4,1) == sp.zeros(4,1)
rays, linear = [], []
for u, w in product(range(2,7), repeat=2):
    # Use imaginary y coordinate. Its common i drops out of the rank.
    v = [1+u*w, u+w, u-w, 1-u*w]
    assert v[0]**2 - v[1]**2 + v[2]**2 - v[3]**2 == 0
    factors = [1/k for k in sp.Matrix(photons)*metric*sp.Matrix(v)]
    rays.append(factors)
    linear.append([1]+[x*h for h in factors for x in v])
assert sp.Matrix(rays).rank() == 4
assert sp.Matrix(linear).rank() == 17-4  # only four constants times p_j.v

# Drop overall (4*pi)^(-3(m-1)). Test coefficients of log(x) in derivatives.
mp.mp.dps = 38
small = mp.mpf('1e-10')


def two_prime(x):
    # A=(1,3), B=2, T=(2,3). a=u/(u+v).
    def integrand(a):
        F = a+3*(1-a)+2*a*(1-a)
        R = max(2/a,3/(1-a))
        return -F*mp.e1(x*R*F)
    return mp.quad(integrand,[0,mp.mpf('0.4'),1])


def three_second(x):
    # A=(1,0,0), B=0, T=(1,1,1). Eliminate the two unmarked lengths.
    def integrand(r):
        u = mp.exp(r)
        return (u/(2*(2*u+1)) + mp.log((2*u+1)/(u+1)**2)/(2*u))*mp.exp(-x*u)
    return mp.quad(integrand,[0,5,12,22,32,45])


def slope(fn):
    return (fn(small)-fn(10*small))/(-mp.log(10))


observed = slope(two_prime), slope(three_second)
for value, target in zip(observed, [mp.mpf(7)/3, -mp.mpf(1)/4]):
    assert abs(value-target) < mp.mpf('2e-6'), value
print("log slopes of I2' and I3'' without 4pi factors:", *(mp.nstr(v,12) for v in observed))
