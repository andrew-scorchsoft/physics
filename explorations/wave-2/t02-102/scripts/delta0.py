"""Exact certificate for Lemma 1: how small must (eps/M)^2 be?

phi(r) = (1-r)^N W(d r^2), W(y) = (1-y/2)(1-y)^(-c), c = k + D/2 - 1.
We need (-1)^j phi^(j) >= 0 on (0,1) for j = 0..N.  Leibniz gives the
sufficient condition  sum_{i odd, i<=j} C(j,i)(N-j)!/(N-j+i)! w_i(d) <= 1,
where w_i(d) = d^i/dr^i W(d r^2) at r = 1 (its maximum: W has Taylor
coefficients >= 0).  w_i is bounded above in exact fractions, with a
geometric bound for the tail of the series.
"""
from fractions import Fraction as Fr
from math import comb, factorial

def order(D):
    n = D - 1 if (D - 1) % 2 else D      # odd dimension containing R^(D-1)
    return (n + 3) // 2

def w_bounds(D, k, d, N, terms=60):
    """Upper bounds for w_1..w_N at d <= 1/4, exact rationals."""
    c = Fr(2 * k + D - 2, 2)
    b, coef = Fr(1), [Fr(1)]
    for n in range(1, terms + 1):
        bn = b * (c + n - 1) / n
        coef.append(bn - b / 2)
        assert coef[-1] >= 0
        b = bn
    out = []
    for i in range(1, N + 1):
        s, last = Fr(0), Fr(0)
        for n in range(terms + 1):
            if 2 * n < i: continue
            last = coef[n] * Fr(factorial(2 * n), factorial(2 * n - i)) * d ** n
            s += last
        n = terms
        # ratio of successive terms beyond `terms` is below q (each factor decreases in n)
        q = d * 2 * (c + n) / (n + 1) * Fr((2 * n + 2) * (2 * n + 1), (2 * n + 2 - i) * (2 * n + 1 - i))
        assert q < 1
        out.append(s + last * q / (1 - q))
    return out

def certified(D, k, d):
    N = order(D); w = w_bounds(D, k, d, N)
    return all(sum(comb(j, i) * Fr(factorial(N - j), factorial(N - j + i)) * w[i - 1]
                   for i in range(1, j + 1, 2)) <= 1 for j in range(N + 1))

def delta0(D, k):
    """Largest certified 1/integer (coarse, exact)."""
    lo, hi = 4, 4096
    while lo < hi:
        mid = (lo + hi) // 2
        if certified(D, k, Fr(1, mid)): hi = mid
        else: lo = mid + 1
    assert certified(D, k, Fr(1, lo))
    return Fr(1, lo)

if __name__ == "__main__":
    print("certified (eps/M)^2, exact arithmetic")
    print(" D   N " + "".join(f"   k={k}  " for k in range(4)))
    for D in range(4, 12):
        print(f"{D:2d}  {order(D):2d} " + "".join(f"  {str(delta0(D,k)):6s}" for k in range(4)))
    assert not certified(11, 1, Fr(1, 4)), "planted failure not caught"
    print("planted failure (D=11, k=1, 1/4) is refused: ok")
