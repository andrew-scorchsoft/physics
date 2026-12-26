"""Referee's own checks. Shares no code with ../scripts. Needs numpy and mpmath. About a minute.
1. Sign of the smeared kernel, with two different measures, in D = 4 to 11.
2. Sign of the measure mu(A) in Lemma 2, by symbolic differentiation of polynomials.
3. The 9D cross-check of g2 = 0: 11D on a two-torus against the published 9D Laplace operator.
4. The algebra of 1009.0743 eqs 2.20 and 2.21, and its 10D case eq 2.23.
5. Positive Gegenbauer coefficients of the Gaussian differences in Proposition C, by quadrature.
6. Family E2 of Proposition C obeys a power bound in the forward direction, so that bound alone does not exclude it.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from fractions import Fraction as Fr
from mpmath import mp, mpf, quad, exp, gegenbauer, gamma, taylor
mp.dps = 30

# 1 -------------------------------------------------------------------------
x, w = np.polynomial.legendre.leggauss(1500)
r, w = (np.longdouble(x) + 1) / 2, np.longdouble(w) / 2
def low(D, N, d, power, bmax=40):
    """min over even J of the kernel divided by its J = 0 value; d = eps/m, b = 2 J d."""
    a = np.longdouble(D - 3) / 2
    c = 1 - 2 * d * d * r * r
    wt = w * r ** power * (1 - r) ** N * (2 - d * d * r * r) / (1 - d * d * r * r) ** 2
    p0, p1, best = np.ones_like(r), c.copy(), (9, 0)
    for J in range(int(bmax / 2 / d)):
        if J % 2 == 0:
            v = float((wt * p0).sum() / wt.sum())
            if v < best[0]: best = (v, J)
        n = J + 1
        p0, p1 = p1, (2 * (n + a) * c * p1 - n * p0) / (n + 2 * a)
    return best
Npaper = {4: 3, 7: 5, 10: 6, 11: 7}
for D, N in Npaper.items():
    paper = [low(D, N, d, D - 3) for d in (0.1, 0.03, 0.01)]
    flat = [low(D, N, d, 0) for d in (0.1, 0.03, 0.01)]
    assert all(v > 0 for v, _ in paper + flat), (D, paper, flat)
    print(f"D={D}: smallest ratio, author's measure {min(paper)[0]:.2e}, flat measure dq {min(flat)[0]:.2e}: positive")
assert low(11, 2, 0.1, 8)[0] < 0
print("planted: power 2 with the author's measure in D = 11 goes negative")

# 2 -------------------------------------------------------------------------
def mu_min(D, k, d, terms=60):
    """phi = (1-r)^N W(d r^2) as an exact polynomial in r; apply (-1/(2r) d/dr)^(p+1) to -phi'."""
    n = D - 1 if (D - 1) % 2 else D
    p, N = (n - 1) // 2, (n + 3) // 2
    c, b, W = mpf(k) + mpf(D) / 2 - 1, mpf(1), [mpf(1)]
    for j in range(1, terms):
        bn = b * (c + j - 1) / j; W.append(bn - b / 2); b = bn
    from math import comb
    phi = {}
    for j, wj in enumerate(W):
        for i in range(N + 1):
            phi[2 * j + i] = phi.get(2 * j + i, mpf(0)) + wj * mpf(d) ** j * comb(N, i) * (-1) ** i
    g = {e - 1: -e * v for e, v in phi.items() if e}
    for _ in range(p + 1):
        g = {e - 2: -v * e / 2 for e, v in g.items() if e}
    return min(sum(v * mpf(q) ** e for e, v in g.items()) / (1 if q == 1 else 1) for q in [mpf(i) / 200 for i in range(4, 200)])
for D, d in ((4, mpf(1) / 13), (7, mpf(1) / 41), (10, mpf(1) / 75), (11, mpf(1) / 100)):
    m = mu_min(D, 1, d)
    assert m > 0
    print(f"D={D}: mu > 0 at the certified (eps/M)^2, smallest sampled value {mp.nstr(m, 4)}")

# 3 -------------------------------------------------------------------------
# 9D: Laplacian = SL(2) part + (7/4) T^2 + (1/2) T, T = nu d/dnu.  Fixed by the two R^4 terms, tested on D^4R^4.
L = lambda a, s: Fr(7, 4) * a * a + Fr(1, 2) * a + s * (s - 1)
assert L(Fr(-3, 7), Fr(3, 2)) == L(Fr(4, 7), 0) == Fr(6, 7)                                   # R^4
assert L(Fr(-5, 7), Fr(5, 2)) == L(Fr(9, 7), Fr(3, 2)) == L(Fr(-12, 7), 0) == Fr(30, 7)       # D^4R^4
# 11D on a torus of area V: R^4 gets V^(6/7) = nu^(4/7), so V = nu^(2/3); D^4R^4 gets V^(10/7) = nu^(20/21)
assert L(Fr(20, 21), 0) != Fr(30, 7)
print("9D check: an 11D D^4R^4 term misses its Laplace equation by", Fr(30, 7) - L(Fr(20, 21), 0), "x g2, so g2 = 0")
print("4D check: 11D on a seven-torus gives", Fr(7, 9) * 5 * 16, "where 60 is needed; difference", Fr(7, 9) * 5 * 16 - 60)

# 4 -------------------------------------------------------------------------
for D in range(4, 12):
    a = Fr(D - 4, D - 2) * 3 * (29 - D) == 42
    b = Fr(D - 4, D - 2) * 5 * (27 - D) == 60
    assert a == (D in (8, 11)) and b == (D == 7) and not (a and b)
for n, need in ((3, -42), (5, -60)):                                   # 10D: no dilaton factor means l = n/4
    l = Fr(n, 4)
    assert n * (n - 17) + 4 * l * (l - Fr(n - 1, 2)) != need
print("no D from 4 to 11 allows both coefficients constant; 10D checked separately from eq 2.23")

# 5 -------------------------------------------------------------------------
def coef(D, m, L, J):
    a = mpf(D - 3) / 2
    f = lambda z: mpf(L) ** (mpf(D - 1) / 2) * exp(-L * m * m * (1 - z) / 2) * gegenbauer(J, a, z) * (1 - z * z) ** (a - mpf(1) / 2)
    return quad(f, [-1, 0, mpf(1) / 2, 1])
for D in (4, 11):
    lo = min(coef(D, 3, 2, J) - coef(D, 3, 1, J) for J in range(0, 25, 2))
    assert lo > 0
    print(f"D={D}: Gaussian difference has positive coefficients for even J up to 24")
# 6 -------------------------------------------------------------------------
# E2 at t = 0, D = 11: rho_i/m_i^6 = L_i^p - L_(i-1)^p with L_i = 1 + i, m_i = 2^(i+12).
p = 5
c = [mpf(1 + i) ** p - mpf(i) ** p for i in range(1, 400)]
m = [mpf(2) ** (i + 12) for i in range(1, 400)]
S = lambda k, n: sum(ci * mi ** (6 - k) for ci, mi in zip(c[:n], m[:n]))
assert S(10, 300) - S(10, 60) < mpf(10) ** -30 * S(10, 60) and S(6, 300) > 1000 * S(6, 60)
print("E2, D=11: sum rho/m^10 converges and sum rho/m^6 diverges")
# F(s,0) continued from t < 0 is w f_1(0) + w^2 sum 2 c_i/(X_i - w), X_i = m_i^4, w = s^2, f_1(0) = 0 (up to a bounded shift).
for i in (20, 60, 180):                       # circles between poles, over |s|^2
    w2 = m[i] ** 2 * m[i + 1] ** 2            # |s| = m_i m_(i+1)
    f = max(abs(sum(2 * ci * w / (mi ** 4 - w) for ci, mi in zip(c, m))) for w in (w2, -w2, w2 * mp.j))
    assert f < 4 * mpf(i + 3) ** p
    print(f"   |s| = 2^{2 * i + 27}: |F(s,0)/s^2| about {mp.nstr(f, 4)}, below 4 (level)^5: a power of log s")
print("ALL REFEREE CHECKS PASSED")
