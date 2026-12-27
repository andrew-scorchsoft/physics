"""Quick kills for T02-19 and T02-101, using "satellite" terms.

VS  = -G(-s)G(-t)G(-u)/(G(1+s)G(1+t)G(1+u)),  s+t+u = 0          (type II, stripped)
S_k =  G(k-s)G(k-t)G(k-u)/(G(k+1+s)G(k+1+t)G(k+1+u)),  k = 1,2,3  (no massless pole)

Both have poles only at s = 1,2,3,... and residues of degree 2n-2 at s = n, so S_k
adds no new masses and no higher spins. We expand each residue in Gegenbauer
polynomials with exact fractions and ask how large |S_k|/VS gets.
This is a finite check, not a proof for all levels.
"""
from fractions import Fraction as F
from math import factorial
import numpy as np, mpmath as mp, sys

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 24

def mul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x * y
    return r

def residue(n, k):
    """Coefficient of 1/(n-s) at s=n as a polynomial in x=cos(theta); k=0 means VS."""
    # t = n(x-1)/2, u = -n-t.
    lin = lambda c: [F(c) - F(n, 2), F(n, 2)]           # t + c
    if n < k: return [F(0)]
    p = [F(1)]
    if k == 0:
        # G(-t)/G(1-n-t) * G(n+t)/G(1+t) = (-1)^(n-1) [(t+1)...(t+n-1)]^2
        for j in range(1, n): p = mul(p, mul(lin(j), lin(j)))
        c = F(1, factorial(n) ** 2)
    else:
        # G(k+n+t)/G(k+1+t) * G(k-t)/G(k+1-n-t)
        for j in range(k + 1, k + n): p = mul(p, lin(j))
        for j in range(1 - k, n - k): p = mul(p, lin(j))
        c = F(1, factorial(n - k) * factorial(n + k)) * (-1) ** (k + 1)
    return [c * a for a in p]

def gegen(D, L):
    a = F(D - 3, 2); C = [[F(1)], [F(0), 2 * a]]
    for n in range(2, L + 1):
        r = [F(0)] * (n + 1)
        for i, v in enumerate(C[n - 1]): r[i + 1] += 2 * v * (n + a - 1) / n
        for i, v in enumerate(C[n - 2]): r[i] -= v * (n + 2 * a - 2) / n
        C.append(r)
    return C

def project(p, C):
    p = p[:]; out = [F(0)] * len(p)
    for J in range(len(p) - 1, -1, -1):
        out[J] = p[J] / C[J][J]
        if out[J]:
            for i, v in enumerate(C[J]): p[i] -= out[J] * v
    return out

def direct(k, s, t):
    u = -s - t; g = mp.gamma; r = mp.rgamma
    if k == 0: return -g(-s) * g(-t) * g(-u) * r(1 + s) * r(1 + t) * r(1 + u)
    return g(k - s) * g(k - t) * g(k - u) * r(k + 1 + s) * r(k + 1 + t) * r(k + 1 + u)

# check the residue formula against the gamma functions themselves
mp.mp.dps = 40
for k in (0, 1, 2, 3):
    for n in (max(k, 1), 4, 5):
        e = mp.mpf(10) ** -15; t = mp.mpf('-0.37')
        num = -e * direct(k, n + e, t)
        x = 1 + 2 * t / n
        ex = sum(mp.mpf(c.numerator) / c.denominator * x ** i for i, c in enumerate(residue(n, k)))
        assert abs(num / ex - 1) < 1e-10, (k, n, num, ex)
print("residue formulas agree with the gamma functions")

ratios = {}
for D in (4, 10):
    C = gegen(D, 2 * NMAX)
    for k in (1, 2, 3):
        worst = (0,); worst4 = (0,); allpos = True; last = 0; per = []
        for n in range(1, NMAX + 1):
            a = project(residue(n, 0), C); b = project(residue(n, k), C)
            b += [F(0)] * (len(a) - len(b))
            lev = 0
            for J in range(0, 2 * n - 1, 2):
                allpos &= a[J] > 0
                r = abs(b[J] / a[J]); lev = max(lev, r)
                worst = max(worst, (r, n, J)); worst4 = max(worst4, (r / F(n) ** 4, n, J))
            per.append(float(lev))
        ratios[D, k] = float(worst[0])
        print(f"D={D} k={k}: VS strictly positive: {allpos}; max |S_k|/VS = {float(worst[0]):.3f} at (n,J)={worst[1:]};"
              f" at the last three levels {[round(v,3) for v in per[-3:]]}; max |S_k|/(s^4 VS) = {float(worst4[0]):.3f} at {worst4[1:]}")

print("\nT02-19. D=4: M(++--) = [12]^4<34>^4 VS (obeys supersymmetry), M(++++) = eps*([12][34]/<12><34>)^2 S_1.")
print("Positivity needs |eps S_1| <= s^4 VS in every partial wave.")

# T02-101: rescale the masses, repair g0, g2, g3 with S_1, S_2, S_3
def lows(k):
    """constant, s^2+t^2+u^2 and stu coefficients; the massless pole of VS is removed by hand"""
    if k == 0: return [2 * mp.zeta(3), mp.zeta(5), 2 * mp.zeta(3) ** 2]
    # log S_k = 3 log(G(k)/G(k+1)) + sum_odd/even power sums
    A = (mp.gamma(k) / mp.gamma(k + 1)) ** 3
    d2 = mp.polygamma(1, k) - mp.polygamma(1, k + 1)
    d3 = -mp.polygamma(2, k) - mp.polygamma(2, k + 1)
    return [A, A * d2 / 2, A * d3 / 6 * 3]
s, t = mp.mpf('1e-4'), mp.mpf('2.3e-4'); u = -s - t
for k in (0, 1, 2, 3):
    g = lows(k); ex = g[0] + g[1] * (s*s + t*t + u*u) + g[2] * s*t*u + (1 / (s*t*u) if k == 0 else 0)
    assert abs(direct(k, s, t) - ex) < 1e-13, (k, direct(k, s, t) - ex)
G = [lows(k) for k in range(4)]
# VS with alpha -> a: masses^2 n/a. Coefficients scale as a^3, a^5, a^6; S_k similarly.
# To first order in da: da*(3 g0, 5 g2, 6 g3) + sum e_k S_k = 0
M = mp.matrix(3, 3); b = mp.matrix(3, 1)
for i in range(3):
    b[i] = -[3, 5, 6][i] * G[0][i]
    for k in range(3): M[i, k] = G[k + 1][i]
e = mp.lu_solve(M, b)
print("\nT02-101. e_k per unit change of alpha' that keep g0, g2, g3 fixed:", [mp.nstr(x, 6) for x in e])
for D in (4, 10):
    B = sum(abs(float(e[k])) * ratios[D, k + 1] for k in range(3))
    print(f"D={D}: positivity survives (levels up to {NMAX}) for |change in alpha'| up to about {1 / B:.2e}")
