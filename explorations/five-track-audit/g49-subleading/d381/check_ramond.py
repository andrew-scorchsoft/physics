"""Exact arithmetic and linear algebra for RAMOND.md. Requires SymPy."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial, prod

import sympy as s


def pfaffian(M):
    """Laplace expansion on the first surviving index for small sparse matrices."""
    assert M.rows == M.cols and M == -M.T

    @lru_cache(None)
    def rec(indices):
        if not indices:
            return s.Integer(1)
        i, *rest = indices
        return sum((-1)**j * M[i, a] * rec(tuple(rest[:j] + rest[j + 1:]))
                   for j, a in enumerate(rest) if M[i, a])

    return rec(tuple(range(M.rows)))


h, C, rho = s.symbols("h C rho", positive=True)
eps = s.Matrix([[0, 1], [-1, 0]])
g = s.I * s.kronecker_product(eps, s.eye(8))
assert g*g == s.eye(16)
prefactor = s.Rational(1, 2**8)
gaussian = prefactor*C**(-4)*(C*h)**(-5)*C*h*C**8
for scale, result in [(h, h**4), (s.sqrt(h), 1)]:
    assert s.simplify(gaussian*pfaffian(2*scale*g) - result) == 0
assert (2*s.pi)**2/h**2 * (4*h)**2 / (64*s.pi**2) == 1

sx = s.Matrix([[0, 1], [1, 0]])
sy = s.Matrix([[0, -s.I], [s.I, 0]])
sz = s.diag(1, -1)
for x, y, z in product((sx, sy), repeat=3):
    assert (x*y*z).trace() == 0
assert (sx*(sy*sz - sz*sy)).trace()/s.sqrt(2)**3 == s.I*s.sqrt(2)
D = s.diag(rho/2, -rho/2)
assert D*sz == sz*D and D*sx - sx*D == s.I*rho*sy
for k in range(1, 51):
    assert s.I**(k*k)*(-s.I)**(k*k-1) == s.I
    assert s.Rational(4-8-1, 2) == -s.Rational(5, 2)

# Verify the transverse-symbol norm, spin determinant and orientation off the axes.
# The signs of the two quaternion conventions give the same squared norm.
for q in [(1, 0, 0, 0), (0, 1, 2, 3), (-3, 2, 1, 4)]:
    v = s.Matrix(q)
    n2 = v.dot(v)
    a, b, c, d = q
    step = s.Matrix([[d, -c, b, -a], [c, d, -a, -b], [-b, a, d, -c]])
    assert step*v == s.zeros(3, 1)
    assert step.T*step == n2*s.eye(4)-v*v.T
    assert step*step.T == n2*s.eye(3)
    spin = d*s.eye(2) + s.I*(a*sx+b*sy+c*sz)
    assert spin.det() == n2
    pair = s.kronecker_product(s.I*eps, spin, s.eye(4))
    assert pair.det() == n2**8
    M = s.BlockMatrix([[s.zeros(16), pair], [-pair.T, s.zeros(16)]]).as_explicit()
    assert s.expand(pfaffian(M)) == n2**8

# Transverse Sen-type projection with SO(8) directions 1,...,8 and Δ along 5.
def eta(index, sign):
    mat = s.zeros(4)
    for i, j in product(range(3), repeat=2):
        mat[i, j] = s.LeviCivita(index, i, j)
    mat[3, index], mat[index, 3] = sign, -sign
    return mat


sig5 = eta(0, +1)
sig9 = s.I*eta(1, -1)
barsig10 = s.I*eta(2, -1)
H = s.I*sig9*barsig10
A5 = sig5*H
assert H.T == -H and H**2 == s.eye(4)
assert A5.T == A5 and A5.det() == 1
B5 = s.kronecker_product(eps, A5)
assert B5**2 == s.eye(8) and pfaffian(B5) == 1

for A in [s.I*s.eye(4), s.diag(1, 1, 1, 0),
          s.Matrix([[1, 0, 2, 3], [0, -1, 4, 0], [2, 4, 1, 1], [3, 0, 1, 5]])]:
    assert pfaffian(s.kronecker_product(eps, A)) == A.det()
    assert s.simplify(s.pi**2/h**2 * pfaffian(2*s.sqrt(h)*s.kronecker_product(eps, A))
                      -16*s.pi**2*A.det()) == 0

pair_factor = rho**2 * (4*s.pi*C/rho**2)**3 * (s.pi/rho**2)**6 * rho**16
assert s.simplify(pair_factor - (8*s.pi**s.Rational(9, 2)*C**s.Rational(3, 2))**2) == 0

counts = 0
for m in range(32):
    for q in range(m+2):
        if m == q == 0:
            continue
        for d in range(1, 8*m+1):
            alpha = 8*m + 6*q
            assert alpha >= d
            assert (alpha == d) == (q == 0 and d == 8*m)
            if alpha == d:
                assert 3*d - 2*alpha == 8*m
            assert 14*m > d  # pure far
            counts += 1


def partitions(n, least=1):
    if n == 0:
        yield ()
    for j in range(least, n+1):
        for rest in partitions(n-j, j):
            yield (j,) + rest


@lru_cache(None)
def sigma(n):
    return sum(s.Rational(1, j) for j in range(1, n+1) if n % j == 0)


def centre_test(parts):
    # Rescale b_i directly, with density exp(-sum n_i b_i^2) at centre zero.
    k, r = sum(parts), len(parts)
    one = s.ones(r, 1)
    N = s.diag(*parts)
    cov = (N.inv() - one*one.T/k)/2
    assert cov*N*one == s.zeros(r, 1)
    assert (cov*N).trace() == s.Rational(r-1, 2)
    var_trace = 8*C*N
    assert (one.T * var_trace * one)[0] == 8*k*C
    # Four directions and two transverse triplet components, then L and Y.
    mean = 4 * 2 * (cov*var_trace).trace() / (4 * 4*C)
    assert s.expand(mean) == 2*(r-1)


for parts in [(1,), (1, 1), (1, 2), (2, 3, 7), (1, 1, 1, 3), (3, 4, 4, 6, 8)]:
    centre_test(parts)

# Independent recurrence from q d/dq of prod_{j>=1}(1-q^j)^(-c).
c = s.symbols("c")
P = [s.Integer(1)]
total = 0
for k in range(1, 23):
    P.append(s.expand(c*sum(j*sigma(j)*P[k-j] for j in range(1, k+1))/k))
    poly = s.Integer(0)
    marked = s.Integer(0)
    for parts in partitions(k):
        r = len(parts)
        pair_count = sum(x*y for i, x in enumerate(parts) for y in parts[i+1:])
        assert sum(n*n for n in parts)+2*pair_count == k*k
        assert sum(6*n-4 for n in parts)+4*(r-1) == 6*k-4
        assert sum(2*n-2 for n in parts)+2*(r-1) == 2*k-2
        weight = prod(map(sigma, parts))/prod(factorial(m) for m in Counter(parts).values())
        poly += weight*c**(r-1)
        marked += 2*(r-1)*weight*c**(r-1)
        total += 1
    assert s.expand(P[k] - c*poly) == 0
    assert poly.subs(c, 0) == sigma(k)
    assert poly.subs(c, 1) == s.partition(k)
    assert s.expand(marked - 2*c*s.diff(poly, c)) == 0
    assert marked.coeff(c, 1) == sum(sigma(j)*sigma(k-j) for j in range(1, k))
    if k == 2:
        assert poly == (3+c)/2 and marked == c
        assert (8*k*C)*3 == 48*C
print("PASS annulus, Chan–Paton, pair symbol and Pfaffians, shell cases", counts)
print("PASS covariance, normalisation and marked sums through k=22, partitions", total)
