"""The power 2 in 'F/s^2 -> 0' cannot be weakened to 'F/s^2 bounded'.

X(s,t) = 1/(1-s) + 1/(1-t) + 1/(1-u) - (s^2+t^2+u^2), u = -s-t: crossing symmetric, one spin-0 state with
positive coupling in each channel, no s^2+t^2+u^2 term at low energy (g2 = 0), and X/s^2 -> -2 at fixed t.
"""
from fractions import Fraction as Fr

def coeffs(order=6):
    """Taylor coefficients of sum_x 1/(1-x) - (s^2+t^2+u^2) in s, t: dict (i,j) -> Fraction."""
    from math import comb
    c = {}
    for n in range(order + 1):
        c[(n, 0)] = c.get((n, 0), 0) + 1
        c[(0, n)] = c.get((0, n), 0) + 1
        for i in range(n + 1):
            c[(i, n - i)] = c.get((i, n - i), 0) + (-1) ** n * comb(n, i)
    for k, v in {(2, 0): 2, (1, 1): 2, (0, 2): 2}.items(): c[k] -= v
    return c

def X(s, t):
    u = -s - t
    return 1 / (1 - s) + 1 / (1 - t) + 1 / (1 - u) - (s * s + t * t + u * u)

if __name__ == "__main__":
    c = coeffs()
    assert all(c[k] == 0 for k in ((2, 0), (1, 1), (0, 2))) and c[(2, 1)] != 0
    s, t = Fr(10 ** 8), Fr(-1, 3)
    assert abs(X(s, t) / s ** 2 + 2) < Fr(1, 10 ** 7) and X(s, t) == X(t, s) == X(-s - t, t)
    print("sharpness example: g2 = 0 exactly, positive coupling, X/s^2 -> -2: ok")
