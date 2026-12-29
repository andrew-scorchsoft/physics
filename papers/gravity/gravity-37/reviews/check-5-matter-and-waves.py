"""Checks for check-5.md, written before any record of the project was opened.

A. The matter formulas in D = 3..8, on metrics 2 psi eta (cones stay in place).
B. The tensor waves above four dimensions, from Raychaudhuri and the Gauss equation
   on the light cone, with n and both powers symbolic: K - Q as printed.
C. What a minimally coupled massless scalar leaves, in D = 4..8, compared with
   (i) that K - Q and (ii) the trace term of eq. (matter).
Needs sympy. Everything is exact.
"""
import sympy as sp

R, t, r, G = sp.symbols('R t r G', positive=True)


def slice_int(f, n):            # per unit area of the n-sphere
    return sp.integrate(sp.expand(f * r**n), (r, 0, R))


def diamond_int(f_even, n):     # f even in t (|t| written t); per unit n-sphere
    inner = sp.integrate(sp.expand(f_even * r**n), (r, 0, R - t))
    return 2 * sp.integrate(sp.expand(inner), (t, 0, R))


F = (R - t)**2 - r**2
beta = (R**2 - r**2) / (2 * R)

print('A. matter formulas')
for D in range(3, 9):
    n = D - 2
    ok = True
    for i in range(0, 5, 2):
        for j in range(0, 5, 2):
            psi = t**i * r**j   # odd powers of t drop out of every integral
            lap = sp.diff(psi, r, 2) + sp.Rational(n) / r * sp.diff(psi, r)
            box = lap - sp.diff(psi, t, 2)
            # G_ab = -(D-2)(d_a d_b psi - eta_ab box psi) = 8 pi G T_ab
            T = sp.expand((D - 2) * (D - 1) * box / (8 * sp.pi * G))
            T00 = sp.expand(-(D - 2) * lap / (8 * sp.pi * G))
            dVD = D * diamond_int(psi, n)
            dVs = (D - 1) * slice_int(psi.subs(t, 0), n)
            dA = n * R**n * psi.subs({t: 0, r: R})
            FT = diamond_int(sp.expand(F * T), n)
            one = 8 * R * dVs - 4 * (D - 1) * dVD - 16 * sp.pi * G / (D - 2) * FT
            m = sp.Rational((D - 1) * (D - 2), 2) / R**2
            two = -(dA - m * dVD) / (4 * G) - (
                2 * sp.pi * slice_int(beta * T00.subs(t, 0), n)
                - sp.pi / (2 * R**2) * FT)
            ok &= sp.simplify(one) == 0 and sp.simplify(two) == 0
    print('  D =', D, 'both formulas', ok)

print('B. tensor waves on the cone, n symbolic')
n, nu, p, q, u = sp.symbols('n nu p q u', positive=True)
# s = sum c_p u^p; test the bilinear form on (u^p, u^q)
I = lambda e: 1 / (e + 1)       # int_0^1 u^e du, with R = 1
s2 = p + q                      # s*s = u^s2
# (u j)'' = u s'^2/(4n)  ->  j = jc u^(p+q)
jc = p * q / (4 * n) / ((p + q) * (p + q + 1))
# second order of <a theta_k>: -1/2 of  u^(n-2)[-(n-2) n(n-1) j - nu s^2/4]
ath = sp.Rational(1, 2) * (n * (n - 1) * (n - 2) * jc + nu / 4) * I(n - 2 + s2)
dM = ath - n**2 * (n + 1) / 2 * jc * I(n + s2) + n * jc
# reduced field phi = u^(n/2) s
P, Q_ = p + n / 2, q + n / 2
lam = nu + n * (n - 2) / 4
dK = sp.Rational(1, 8) * (P * Q_ * (I(P + Q_ - 2) - I(P + Q_)) + lam * I(P + Q_ - 2))
gap = n * (n + 2) / 32 * I(P + Q_)
print('  slide of R^2 (E_2 + 4GK - 4G gap) vanishes:', sp.simplify(dM - dK + gap) == 0)
print('  (nu = L(L+n-1): the angular number an ordinary scalar has)')

print('C. ordinary massless scalar, per unit n-sphere, <Y^2> = 1')
for D in range(4, 9):
    N = D - 2
    for L, parity in ((2, 'even'), (2, 'odd')):
        # exact polynomial solution of the wave equation, varphi = f(t,r) Y_L
        w = N + 1 + 2 * L
        f = r**L * ((r**2 + w * t**2) if parity == 'even' else (t * r**2 + w * t**3 / 3))
        nuL = L * (L + N - 1)
        wave = -sp.diff(f, t, 2) + sp.diff(f, r, 2) + N / r * sp.diff(f, r) - nuL * f / r**2
        assert sp.simplify(wave) == 0
        ang = sp.expand(nuL * f**2 / r**2)
        X = sp.expand(-sp.diff(f, t)**2 + sp.diff(f, r)**2 + ang)
        T = -sp.Rational(N, 2) * X
        T00 = sp.expand((sp.diff(f, t)**2 + sp.diff(f, r)**2 + ang) / 2)
        boost = 2 * sp.pi * slice_int(beta * T00.subs(t, 0), N)
        K = boost + sp.pi * N / (2 * R) * slice_int(sp.expand(f**2).subs(t, 0), N)
        trace = -sp.pi / (2 * R**2) * diamond_int(sp.expand(F * T), N)
        left = boost + trace - K                         # Q - K
        printed = -sp.pi * N * (N + 2) / (4 * R**2) * diamond_int(sp.expand(f**2), N)
        print('  D =', D, parity, '| Q-K = -pi n(n+2)/(4R^2) int varphi^2:',
              sp.simplify(left - printed) == 0,
              '| trace term/(Q-K) =', sp.simplify(trace / left))
print('  h_ab h^ab = 32 pi G varphi^2 turns pi n(n+2)/4R^2 into',
      sp.pi * n * (n + 2) / 4 / (32 * sp.pi), '/(G R^2)')
