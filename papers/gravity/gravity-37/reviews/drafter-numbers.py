"""Rechecks formulas and numbers printed in the paper. Needs sympy and numpy, and takes a few seconds.
Written and run by the agent that drafted the paper. It isn't a referee's report. It doesn't replace the exact-solution
checks in explorations/most-entangled/checks (referee-4-planewave.py and referee-4-desitter.py)."""
import numpy as np, sympy as sp

R, u, L, r, V, U = sp.symbols("R u Lambda r V U", positive=True)
lam = sp.symbols("lambda", positive=True); mu = lam - 2
f = lambda x: 1 - L*x**2/3
zero = lambda e: sp.simplify(sp.expand(e)) == 0
p = sp.Function("phi")(u)

print("== the proof of Theorem 1 (Theorem 5 in version 1)")
print("slide of R^2/f:", zero(sp.diff(R**2/f(R), R)*(-f(R)/2) + R/f(R)))
print("Lemma 1, background:", zero(-(1 - L*R**2) + 3*f(R) - lam + mu))
th = (2/r)*f(r)/f(R)                                    # expansion of the lower sheet, before the tilt term
rk = lambda v: (-f(R)*r + 3*f(R)/R**2*sp.Rational(2, 3)*r**2/(th - lam*v/R**2)).subs(r, R - f(R)*v/2)
print("Lemma 2, push along k:", zero(sp.diff(rk(V), V).subs(V, 0) - f(R)*mu/2))
n, m = sp.symbols("n m", positive=True)                  # powers stand in for general functions
P, Q = u**n, u**m
s_ = lambda F: F.subs(u, 1)*sp.simplify(u*sp.diff(F, u)/F + 1)/sp.simplify(u*sp.diff(F, u)/F - 1)*F/u   # solves (u phi)' = u^2 s'
chi = lambda F: F*u/sp.simplify(u*sp.diff(F, u)/F - 1)                                                  # solves chi' = u s
print("eq. (c):", zero(sp.powsimp(sp.expand((sp.diff(u*P, u) - u**2*sp.diff(s_(P), u))/P))), zero(sp.powsimp(sp.expand((sp.diff(chi(P), u) - u*s_(P))/P))))
lhs = P*sp.diff(Q, u) - Q*sp.diff(P, u)
rhs = u**2*(s_(P)*sp.diff(s_(Q), u) - s_(Q)*sp.diff(s_(P), u)) - sp.diff(2*(chi(P)*sp.diff(chi(Q), u) - chi(Q)*sp.diff(chi(P), u))/u, u)
print("canonical field:", zero(sp.powsimp(sp.expand((lhs - rhs)/(P*Q)))))
xi, eta = u - u**2/R, (1 - u/R)**2
print("[xi, eta] = -eta:", zero(xi*sp.diff(eta, u) - eta*sp.diff(xi, u) + eta))
print("slide of K:", zero(-(2*R*xi) - R**2*(1 - u/R)**2 + R**2 - u**2))
x = sp.symbols("x", positive=True)
kern = 2*R**2*(R - x)*x - 6*x*sp.integrate(u*(u - x), (u, x, R))
print("kernel:", zero(kern - x**2*(R**2 - x**2)))
print("pointwise identity:", zero((R**2 - u**2)*(sp.diff(p, u) + p/u)**2 - (R**2 - u**2)*sp.diff(p, u)**2 - 2*R**2*p**2/u**2 - sp.diff((R**2 - u**2)*p**2/u, u)))

print("== tiny diamonds, in units of pi R^6")
Q_ = sp.Rational
aE, vE, vB = Q_(8, 135), Q_(17, 945), Q_(3, 945)         # 1904.01034 (area), Zenodo 22051160 (volume)
print("tips and fixed V4: E^2", aE - 3*vE, " B^2", -3*vB, "| stationary edge: both", -Q_(1, 105))
print("ratio of the E^2 terms:", (aE - 3*vE)/(-Q_(1, 105)))
g, d = Q_(1, 12), 4
print("1710.07379 eq. 75 at d = 4, gamma = 1/12: E^2", -1 + 3*d*(d+3)*g**2 - 2*(d+3)*g + Q_(5, 6), " B^2", -1)

print("== matter with a trace, uniform source")
F = sp.integrate(sp.integrate(((R - u)**2 - r**2)*4*sp.pi*r**2, (r, 0, R - u)), (u, 0, R))*2
beta = sp.integrate((R**2 - r**2)/(2*R)*4*sp.pi*r**2, (r, 0, R))
print("int F =", F, "| K = 2 pi * %s * T00 |" % beta, "trace term / (8 pi^2 R^4/15) =", sp.simplify(-sp.pi/(2*R**2)*F/(8*sp.pi**2*R**4/15)))

print("== size of the effect at fixed slice volume")
l = np.array([2, 3, 4, 8, 16, 32, 64, 128, 256])
gap = np.array([.03267541, .02033061, .01399474, .005134082, .001692066, .0005206544, .0001534228, 4.396033e-5, 1.235774e-5])   # blind-gap.py, "with zero point"
ll = np.arange(2, 201)
print("best gain, all odd waves with l <= 200: %.2f" % np.sum((2*ll + 1)*np.interp(np.log(ll), np.log(l), l**2*gap)/ll**2))
lp = 1.616255e-35
print("one-metre ball, l up to R/l_P: (ln l)^2/8 = %.0f, A/4G = %.1e" % (np.log(1/lp)**2/8, np.pi/lp**2))
