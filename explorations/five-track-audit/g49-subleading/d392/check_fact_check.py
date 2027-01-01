#!/usr/bin/env python3
"""Checks behind FACT-CHECK.md. Equation numbers are those of Agmon's 2023 thesis, read from page images.

1 arithmetic of the README table, and what a_1 is as a coefficient
2 what the printed formulas (2.55)-(2.58), (2.62)-(2.64) really give
3 the soft recursion (1.96) from the exact K_1 mode, without using a_1
4 the Ramond wall from (2.86), (2.90), (2.94), (2.98)
Nothing is imported from the other scripts in this folder. About 10 s.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sympy as sp
import mpmath as mp

L, N = sp.symbols("L N", positive=True)
pi = sp.pi

# ---- 1. sums
thesis = (2*L-pi) + (2*L+2*pi) + (-10*L-pi) + 16*pi
ours = (16*L-8*pi) + (2*L-pi) + 2*L + (4*pi-20*L) + 20*pi
second = (24*L-8*pi) + (3*L-pi) + (3*L-pi) + (10*pi-30*L) + 16*pi
a1 = lambda S, c: sp.expand((sp.Rational(c, 2) + S/pi)/128)
assert sp.expand(thesis - (16*pi-6*L)) == 0                       # (2.66)
assert sp.expand(a1(thesis, 2) - (sp.Rational(17, 128) - 3*L/(64*pi))) == 0   # (2.68)
assert sp.expand(ours-15*pi) == 0 and sp.expand(second-16*pi) == 0
assert a1(ours, 2) == a1(second, 0) == sp.Rational(1, 8)
assert sp.expand(a1(ours-(16*L-8*pi), 2) - (sp.Rational(24, 128) - L/(8*pi))) == 0
with_wall = sp.expand(thesis + 16*L - 8*pi)                        # wall added to the thesis, nothing else
assert with_wall == 8*pi + 10*L
alt = sp.expand(thesis - pi)                                      # Y = pi + 2L from (2.155)
print("thesis with its own (2.155):  128 a1 =", sp.expand(128*a1(alt, 2)))
print("thesis plus the wall alone:   128 a1 =", sp.expand(128*a1(with_wall, 2)))
C = sp.Rational(3, 256) - (N-4)*(N-5)/64                          # (1.97)
a0, b1, a2 = sp.symbols("a0 b1 a2")
sol = sp.solve(sp.Poly(sp.expand(C - (N*(N-1)/2*a0 + N*b1 + a2)), N).coeffs(), [a0, b1, a2])
assert sol[a0] == -sp.Rational(1, 32) and sol[b1] == sp.Rational(1, 8)
assert sp.expand(C).coeff(N, 1) == sp.Rational(9, 64)
print("a_1 in the split (1.11) = 1/8; the bare coefficient of N is 9/64")

# ---- 2. printed formulas.  NphiA = N_phi A = -2 sqrt2 (2.57)
NA = -2*sp.sqrt(2)
def phi_row(const, factU, factUpp):
    """10 dU + dU'' from -4 sqrt2 (const+L) and +4 pi, with the given coefficients in (2.56)"""
    dU = -4*sp.sqrt(2)*(const+L)/(-NA*factU)
    dUpp = 4*pi/(-NA*factUpp)
    return sp.expand(sp.simplify(10*dU + dUpp))
lit = phi_row(pi, 2, 2*sp.sqrt(2))                                # (2.55), (2.56) as printed
good = phi_row(pi/2, 2, 1/(2*sp.sqrt(2)))                         # (2.172), and tr D = 1 from (2.20)
print("(2.55)+(2.56) as printed:", lit, "| (2.172) with coefficient 1/(2 sqrt2):", good)
assert sp.expand(good - (-pi-10*L)) == 0                          # this is what (2.58) prints
assert sp.expand(lit - good) != 0
assert sp.expand(phi_row(0, 1, 1/(2*sp.sqrt(2))) - (4*pi-20*L)) == 0   # our row
# theta: -i pi(-1) = (N A)(-dV), N A = -i
dV = sp.symbols("dV")
assert sp.solve(sp.Eq(sp.I*pi, -sp.I*(-dV)), dV) == [pi]          # 16 dV = 16 pi, (2.65)

# ---- 3. recursion, exact Eisenstein mode sqrt(y) K_1(2 pi y) e^{2 pi i x}
mp.mp.dps = 40
def coeff(N_target):
    """C_1(N)/leading, from D_w = i(y d/dtau) + w/2 applied N-4 times to y^w (1+c/y) e^{2 pi i tau}"""
    c = mp.mpf(3)/(16*mp.pi)                                      # K_1 tail
    y = mp.mpf(10)**6
    assert abs(mp.besselk(1, 2*mp.pi*y)*mp.exp(2*mp.pi*y)*2*mp.sqrt(y) - (1+c/y)) < 1e-11
    for n in range(4, N_target):                                  # i y d/dtau y^w(1+c/y)e^{2 pi i tau}
        w = n-4                                                   # = [-2 pi y + w/2 + ...]
        c = c - mp.mpf(w)/(2*mp.pi)
        # D_w: -2 pi y (1+c/y) + w/2 + w/2, relative correction -(w)/(2 pi) per step
    return c*mp.pi/16
for n in range(4, 9):
    assert abs(coeff(n) - mp.mpf(sp.Rational(3, 256) - sp.Rational((n-4)*(n-5), 64))) < 1e-30
print("(1.97) reproduced for N = 4..8 from the K_1 mode and the covariant derivative")

# ---- 4. the wall
mp.mp.dps = 25
def th(nu, z, v, d=0):
    return mp.jtheta(nu, z/2, mp.sqrt(v), d) * mp.mpf(1)/2**d     # period 2 pi in z, v = e^{-2 pi t}
def E(z, v): return th(1, z, v)/th(1, 0, v, 1)
def eta12(v): return (v**(mp.mpf(1)/24)*mp.nprod(lambda n: 1-v**n, [1, mp.inf]))**12

def xi_xi_eta(nu, a, b, u, v):
    """<xi(a)xi(b) eta(u) e^phi(u) e^-phi(-u)>, standard bosonisation formula, up to a constant"""
    return th(nu, a+b, v)*E(a-b, v)*E(2*u, v)/(th(nu, a+u, v)*th(nu, b+u, v)*E(a-u, v)*E(b-u, v))
def g(nu, u, p, v):
    """(one picture changer: from the image point -u to p) x fermion propagator x rest, unit fixed below"""
    matter = th(nu, 2*u, v)/(th(nu, 0, v)*E(2*u, v))
    return 4*mp.pi*th(nu, 0, v)**5/eta12(v)*matter*xi_xi_eta(nu, -u, p, u, v)

# 4a. unit and sign: small u must give the p-dependence of (2.98), -4 pi theta^4/eta^12 d log theta_nu(p)
v = mp.mpf("0.03"); p, p2 = mp.mpc("0.9", "1.1"), mp.mpc("1.7", "0.6"); u = mp.mpf("1e-6")
dl = lambda nu, z: th(nu, z, v, 1)/th(nu, z, v)
dE = lambda z: th(1, z, v, 1)/th(1, z, v)
for nu in (2, 3, 4):
    got = g(nu, u, p, v) - g(nu, u, p2, v)
    want = -4*mp.pi*th(nu, 0, v)**4/eta12(v)*((dl(nu, p)-dE(p)) - (dl(nu, p2)-dE(p2)))
    assert abs(got/want - 1) < 1e-4, (nu, got/want)
    full = -4*mp.pi*th(nu, 0, v)**4/eta12(v)*(-1/(2*u) + dl(nu, p) - dE(p))
    assert abs(g(nu, u, p, v) - full) < 1e-3*abs(want)             # so "2 lambda-tilde" in (2.97) should be -1/(2 u_0)
print("small-u limit: same unit and sign as (2.97)-(2.98), nu = 2, 3, 4")

# 4b. long Ramond strip, changer in the neck
v = mp.mpf("1e-18"); half = -mp.log(v)/2
for uu in (0.4, 1.1, 2.3):
    for side in (1, -1):
        assert abs(g(2, mp.mpf(uu), mp.mpc(0.3, side*half), v)/(32*mp.pi*mp.cot(uu)) - 1) < 1e-7
print("long strip: g_2 -> 32 pi cot u, for either end of the neck")

# 4c. where the wall is: (2.86), (2.90) at q_2 = 1, for two functions f
def T(beta, al, lam, f):
    a, D = al*lam, mp.matrix
    A = D([[a, a*beta], [-beta-lam*f, 1-lam*f*beta]])
    B = D([[a, -a*beta], [beta+lam*f, 1-lam*f*beta]])
    M = A**-1*D([[0, -1], [1, 0]])*B
    tr2 = (M[0, 0]+M[1, 1])**2/mp.det(M)
    return mp.acosh(tr2/2-1)/(2*mp.pi)                            # tr^2/det = 4 cosh^2(pi t)
lam, al = mp.mpf(12), mp.mpf(10)**6
for beta in (0.06, 0.5, 1.7):
    s = 2*mp.mpf(beta)/(1+mp.mpf(beta)**2)
    for f in (0, 0.3):
        assert abs(2*mp.pi*T(mp.mpf(beta), al, lam, f) - mp.log((al*lam*s)**2)) < 1e-8
print("wall: 2 pi t = ln(alpha^2 L^2 sin^2 u), and f(beta) drops out")

# 4d. the integral, with the thesis's 1/4 and the same orientation as its left wall
for lam in (20, 60, 200):
    lo = 1/mp.mpf(lam)
    W = mp.quad(lambda x: mp.mpf(1)/4*32*mp.pi*mp.cot(x)*mp.cot(x)/mp.pi, [lo, mp.pi/2, mp.pi-lo])
    print(f"L = {lam:4d}: wall = {mp.nstr(W, 9)},  16L - 8pi = {mp.nstr(16*lam-8*mp.pi, 9)}")
    assert abs(W - (16*lam-8*mp.pi)) < 20/mp.mpf(lam)
# 4e. one full theta-function point, no long-strip limit, on the exact wall
lam, al = mp.mpf(6), mp.mpf(3000)
def integrand(x):
    b = mp.tan(x/2); h = mp.mpf("1e-6")
    dT = (T(mp.tan((x+h)/2), al, lam, 0)-T(mp.tan((x-h)/2), al, lam, 0))/(2*h)
    vv = mp.exp(-2*mp.pi*T(b, al, lam, 0))
    return (g(2, x, mp.mpc(0.2, -mp.log(vv)/2), vv)*dT/4).real
mp.mp.dps = 20
xs = mp.quad(integrand, [1/lam, mp.pi/2, mp.pi-1/lam], maxdegree=4)
ex = 8*(2*mp.cot(1/lam) - mp.pi + 2/lam)
print("exact wall, L = 6, alpha = 3000:", mp.nstr(xs, 8), "against 8 int cot^2 =", mp.nstr(ex, 8))
assert abs(xs/ex-1) < 1e-4
print("all checks pass")
