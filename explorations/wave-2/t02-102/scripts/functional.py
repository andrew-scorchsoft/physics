"""Numerical attack on the uniform bound, independent of the proof.

Lambda(d', J) = int_0^1 r^(D-3) (1-r)^N P_J(1-2 d' r^2) (2-d' r^2)/(1-d' r^2)^(k+1) dr,
with d' = (eps/m)^2 running from delta0 down to 0.  Must never be negative.
45-digit Gauss-Legendre quadrature; a second node count checks convergence.
"""
import sys
from mpmath import mp, mpf, legendre, sqrt, cos, pi
from delta0 import delta0, order
mp.dps = 45

def gauss(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = cos(pi * (mpf(i) - mpf(1) / 4) / (n + mpf(1) / 2))
        for _ in range(8):
            p0, p1 = mpf(1), x
            for l in range(2, n + 1):
                p0, p1 = p1, ((2 * l - 1) * x * p1 - (l - 1) * p0) / l
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp; x -= dx
            if abs(dx) < mpf(10) ** (-mp.dps + 3): break
        xs.append((1 + x) / 2); ws.append(1 / ((1 - x * x) * dp * dp))
    return xs, ws

def scan(D, k, d, Jmax, nodes, L=None, extra=0):
    """Return Lambda/Lambda(J=0) for J = 0..Jmax at eps^2/m^2 = d."""
    L = order(D) if L is None else L
    xs, ws = nodes
    y = [d * x * x for x in xs]
    w = [wi * x ** (D - 3 + extra) * (1 - x) ** L * (2 - yi) / (1 - yi) ** (k + 1) for wi, x, yi in zip(ws, xs, y)]
    z = [1 - 2 * yi for yi in y]
    a, b = [mpf(1)] * len(z), z[:]
    out = [sum(w), sum(wi * bi for wi, bi in zip(w, b))]
    for J in range(1, Jmax):                      # normalised Gegenbauer recurrence
        A, B, C = 2 * J + D - 3, J, J + D - 3
        a, b = b, [(A * zi * bi - B * ai) / C for zi, bi, ai in zip(z, b, a)]
        out.append(sum(wi * bi for wi, bi in zip(w, b)))
    return [o / out[0] for o in out]

if __name__ == "__main__":
    full = "--long" in sys.argv
    n1, n2 = gauss(70), gauss(90)
    ok = True
    for D, k in [(4, 1), (7, 1), (10, 1), (11, 0), (11, 1), (11, 2)]:
        d0 = mpf(delta0(D, k).numerator) / delta0(D, k).denominator
        worst = 1
        for f in ([1, 4, 25, 100] if not full else [1, 2, 4, 9, 25, 100, 400, 2500]):
            d = d0 / f
            Jmax = min(int(30 / sqrt(d)), 1200 if full else 420)      # impact parameter 2 J eps/m up to 60
            r1 = scan(D, k, d, Jmax, n1)
            m = min(r1); worst = min(worst, m)
            r2 = scan(D, k, d, 40, n2)
            assert max(abs(x - y) for x, y in zip(r1, r2)) < mpf(10) ** -30
            if f == 1:
                assert abs(scan(D, k, d, Jmax, n2)[-1] - r1[-1]) < mpf(10) ** -25
            ok &= m > 0
        print(f"D={D:2d} k={k}: smallest Lambda/Lambda(J=0) = {mp.nstr(worst, 4)}  positive: {worst > 0}")
    # planted failures
    bad = min(scan(11, 1, mpf(1) / 100, 300, n1, L=2))
    print("planted, power 2 instead of 7 (D=11):", mp.nstr(bad, 4), "caught:", bad < 0)
    raw = min(scan(11, 1, mpf(1) / 100, 300, n1, extra=2))
    print("planted, smearing function that vanishes at t = 0 (D=11):", mp.nstr(raw, 4), "caught:", raw < 0)
    assert ok and bad < 0 and raw < 0
    print("K1 passed: no negative value found")
