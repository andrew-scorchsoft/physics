"""Synthetic numerical check of the change of coordinate. Run with mpmath.

Prescribe four complex sine coefficients, including odd modes, independently
of the Bethe equations. Compare the direct root product with the full grid
and test three integral approximations. These checks do not prove a rate.
"""
from itertools import combinations

from mpmath import mp


def check(group, rank):
    period = 2 * rank + {"B": -1, "C": 2, "D": -2}[group]
    sigma = -1 if group == "C" else 1
    beta = int(group == "B")
    shift = {"B": mp.mpf("0.5"), "C": 1, "D": 0}[group]
    t = [(j + shift) / mp.mpf(period) for j in range(rank)]
    coeff = [mp.mpc(a, b) / 100 for a, b in [(10, 10), (6, -8), (-5, 2), (3, 1)]]

    def g(x):
        return sum(a * mp.sin(2 * mp.pi * k * x) for k, a in enumerate(coeff, 1))

    def slope(x):
        return 1 - sum(2 * mp.pi * k * a * mp.cos(2 * mp.pi * k * x)
                       for k, a in enumerate(coeff, 1)) / period

    def phi(x):
        if 2 * x in (0, 1):
            return x
        p = x
        for _ in range(20):
            step = (p - g(p) / period - x) / slope(p)
            p -= step
            if abs(step) < mp.mpf("1e-68"):
                break
        assert abs(p - g(p) / period - x) < mp.mpf("1e-70")
        return p

    def log_ratio(after, before):
        return 2 * mp.log(mp.sinpi(after) / mp.sinpi(before))

    # Positive roots e_j ± e_k, plus e_j for B or 2e_j for C.
    p = [phi(x) for x in t]
    diagonal = [slope(x) for x in p]
    direct = sum(log_ratio(p[j] + s * p[k], t[j] + s * t[k])
                 for k, j in combinations(range(rank), 2) for s in (-1, 1))
    if group != "D":
        factor = 1 if group == "B" else 2
        direct += sum(log_ratio(factor * x, factor * y) for x, y in zip(p, t))
    direct -= sum(mp.log(v) for v in diagonal)

    # Independently sample the full grid. Reflection maps j to -j-beta.
    grid = [(2 * j + beta) / mp.mpf(2 * period) for j in range(period)]
    points = [phi(x) for x in grid]

    def psi(j, k):
        if j == k:
            return -2 * mp.log(slope(points[j]))
        return log_ratio(points[j] - points[k], grid[j] - grid[k])

    indices = range(period)
    full = sum(psi(j, k) for j in indices for k in indices) / 4
    full += sigma * sum(psi(j, (-j - beta) % period) for j in indices) / 4
    assert abs(direct - full) < mp.mpf("1e-70")

    # Both the Gram matrix and squares use bilinear products.
    integral = -mp.pi**2 / 2 * sum(k * a**2 for k, a in enumerate(coeff, 1))
    integral += sigma * mp.pi * sum(coeff[1::2])
    modes = [[mp.sinpi(2 * k * x) for x in p] for k in (1, 2, 3)]
    gram = max(abs(4 * sum(a * b / c for a, b, c in zip(u, v, diagonal))
                   / period - int(i == j))
               for i, u in enumerate(modes) for j, v in enumerate(modes))
    quadratic = period * sum((x - y)**2 for x, y in zip(p, t))
    return (abs(direct - full), abs(direct - integral), gram,
            abs(quadratic - sum(a**2 for a in coeff) / 4))


if __name__ == "__main__":
    with mp.workdps(78):
        print("Synthetic numerical test only. This is not a proof.")
        print("Group  rank  absolute errors in grid identity, sine integral, Gram, quadratic")
        for group in "BCD":
            for rank in (5, 9, 14, 22):
                errors = check(group, rank)
                print(group, rank, *(mp.nstr(v, 4) for v in errors))
                if rank == 22:
                    assert errors[1] < mp.mpf("4e-15")
                    assert errors[2] < mp.mpf("6e-14")
                    assert errors[3] < mp.mpf("6e-17")
