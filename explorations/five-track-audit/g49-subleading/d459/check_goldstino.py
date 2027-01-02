"""Exact stripped coordinate exponents and reflected tree source factors."""
from fractions import Fraction as F
from itertools import product
from math import pi, isclose

# bc, phi, spin, eta/partial-xi: pair coordinates z-w, z-y, w-y.
rows = ((1, 1, 1), (-1, F(1, 4), 1), (0, -F(5, 4), 0), (0, 0, -2))
assert tuple(map(sum, zip(*rows))) == (0, 0, 0)
assert 2 - F(3, 4) - F(5, 4) == 0  # BPZ dual
n = nd = nu = 0
for s in product((-1, 1), repeat=5):
    dual = [-x for x in s]
    assert sum(F(a*b, 4) for a, b in zip(s, dual)) == -F(5, 4)
    assert sum(x < 0 for x in s) % 2 != sum(x < 0 for x in dual) % 2
    if sum(x < 0 for x in s) % 2 == 0:
        n += 1
        if s[0]*s[1] > 0:
            nu += 1
        else:
            nd += 1
assert (n, nu, nd) == (16, 8, 8)

# Right/left shifts in SWY convention, with primary reflection phase.
for R, expect in ((-1j, (0, 2)), (1j, (2, 0))):
    assert (1-1j*R, 1+1j*R) == expect
# SWY theta=2*pi*i*tilde_theta and raw NS-side picture-raised contour.
assert isclose(2*pi*float(F(1, 4)), pi/2)
print("32 spin weights, 16=8+8 chiral, all exponent and reflection checks pass")

