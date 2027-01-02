#!/usr/bin/env python3
"""Exact bookkeeping for D447. These tests do not compute an OSFT vertex."""
from fractions import Fraction as F
from itertools import product
from math import factorial

# lambda/mu saturation: allowed marks l,m and numbers of retained action Yukawas.
tail_cases = 0
target_cases = 0
for l in range(9):
    for m in range(l + 1):
        if (l - m) % 2:
            continue
        n_wmu = 8 - l
        n_chimumu = (l - m) // 2
        assert n_wmu + 2 * n_chimumu + m == 8
        assert n_wmu + l == 8
        for a, b in product(range(13), range(17)):
            weight = F(2*a - 2*b + 3*l - m, 2)
            # d4w Gaussian scaling and d6chi radial Jacobian
            radial = 5 - (4 + n_wmu + b) + a + n_chimumu
            assert radial == -7 + weight
            tail_cases += 1
            for r in range(6, 19):
                if r + weight <= 4:  # canonical excess relative to bare epsilon^8
                    assert weight <= -2
                    for j in range(8):
                        assert radial + j < -1
                        target_cases += 1
# Sharpness of derivative budget in enlarged polynomial class
assert -7 + (-2) + 7 == -2
assert -7 + (-2) + 8 == -1

# Graph lower bound on a source-bearing component, in units epsilon=g_B^1/4.
# All components attached to Dinst: pure Dinst disks support no open D3 state.
# Excludes source-free pure Dinst flat moduli disk (vacuum factored separately).
surviving = []
for chi, no, nc, pairs in product(range(-3, 2), range(4), range(2), range(6)):
    if (no + nc) == 0:
        continue
    if chi == 1 and pairs == 0 and (no != 0 or nc != 1):
        continue
    lower = 2*no + 4*nc + 2*pairs - 4*chi
    if lower > 4:
        continue
    capable_continuous = chi <= 0 or (chi == 1 and pairs >= 2)
    if capable_continuous:
        assert (nc == 0 and no <= 2) or (nc == 1 and no == 0)
    if chi <= -1:
        raise AssertionError("marked higher topology admitted")
    surviving.append((chi, no, nc, pairs, lower, capable_continuous))
# d=o+4L+4J+sum e_v. Nonnegative e, one charged local vertex e>=4.
checked = 0
for L, J, extra in product(range(5), range(5), range(20)):
    if 3 + 4*L + 4*J + extra != 7:
        continue
    if L + J >= 1:
        assert extra == 0  # incompatible with separately justified charged e>=4
    checked += 1
# Exact analytic Taylor jet for simple model tail rho^-14:
# pi^3/Gamma(7) int dt t^3 exp(-t - q^2/(4t)) gives q^0,2,4,6 finite; q^8 log.
taylor_coeffs_without_pi3_over_gamma7 = [
    F((-1)**n * factorial(3-n), 4**n * factorial(n)) for n in range(4)
]
assert taylor_coeffs_without_pi3_over_gamma7 == [F(6), -F(1,2), F(1,32), -F(1,384)]
print(f"tail monomials: {tail_cases}; target jet cases: {target_cases}")
print("surviving marked topology lower bounds:")
for v in surviving:
    print(v)
print(f"ordinary degree-seven power-count cases: {checked}")
print("model q^0,2,4,6 coefficients:", taylor_coeffs_without_pi3_over_gamma7)
print("All finite bookkeeping assertions passed; no physical locality or novelty established.")
