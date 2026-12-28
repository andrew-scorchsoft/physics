"""Rechecks numbers printed in the paper. Needs sympy and numpy, and takes a few seconds.
This was run by the agent that drafted the paper. It isn't a referee's report, and it doesn't check the determinant:
for that, run explorations/unstable-worlds/checks/referee-2-rho.py."""
import numpy as np, sympy as sp

u, t, x, e2, e3 = sp.symbols("u t x e2 e3")
R = sp.Rational
Sigma = -(1 - 4*e2)*(5 - 22*e2)**2/9 - R(4, 9)*(19 - 80*e2)*(5 - 22*e2)*e3 + 12*(-15 + 64*e2)*e3**2   # 2610.08939, e1 = 1
E2 = (u**2 - 8*u + 720)/(4*(u**2 + 512))
E3 = (u - 26)*(u**2 - 88*u + 2800)/(54*(u - 48)*(u**2 + 512))

form = (5 - 22*e2)**2*(4*(1728*t**2 + 80*t + 1)*e2 - (1620*t**2 + 76*t + 1))
print("Sigma in terms of t:", sp.expand(9*Sigma.subs(e3, t*(5 - 22*e2)) - form) == 0)
print("Sigma vanishes on the curve:", sp.simplify(Sigma.subs({e2: E2, e3: E3})) == 0)
disc = 4*(u-26)**2*(u-8)*(u**2-72*u+800)*(3*u**2+20*u+1808)/(27*(u-48)**2*(u**2+512)**3)
print("discriminant:", sp.simplify(sp.discriminant(x**3 - x**2 + E2*x - E3, x) - disc) == 0)

for name, v in [("(2,2)", 8), ("end of first piece", 36 - 4*31**.5), ("end of second", 36 + 4*31**.5), ("p2", 59.2867), ("p1", 385.968), ("(4,4)", 1e9)]:
    a = sorted(np.roots([1, -1, float(E2.subs(u, v)), -float(E3.subs(u, v))]).real)
    print("  %-20s u = %-12.6g s = (%.5f, %.5f)" % (name, v, a[2]/a[1], a[2]/a[0]))

roots = {"(2,2)": x*(x-16)*(x-20)*(x-32)*(x-40)*(x-56)*(x**2-60*x-288)*(x**2-48*x+48)*(x**2-28*x+64),
         "(4,4)": (x-72)*(x-40)**2*(x-24)**3*(x-16)**2*(x**2-80*x-512)*(x**2-56*x+256)}
for name, p in roots.items():
    print("rho_1 at", name, "from the masses:", p.subs(x, -4)/4**12, "| lowest root", min(np.roots(sp.Poly(sp.expand(p), x).all_coeffs()).real).round(5))

m = lambda lam: 2*lam + 4 - 2*np.sqrt(16*lam + 4)      # Martin and Reall, lam in units of c^2
print("K-E flag", m(9 - 33**.5), 30 - 6*33**.5, "| quadric", m(8/3), "| products", m(4), 12 - 4*17**.5)
print("1999 eigenvalue / 16:", (144 - 16*33**.5)/16, "=", 9 - 33**.5)
print("e-folds needed: p1 %.2f, p2 %.2f" % tuple(np.pi/np.sqrt(-4 - q) for q in (-6.2513, -7.1997)))
for lead in (-2584, 2584):
    c = [lead, -19752, 8689, -459612, 3496182, -459612, 8689, -19752, lead]
    print("eq. (3.32) with leading", lead, "has real roots", sorted(z.real.round(5) for z in np.roots(c) if abs(z.imag) < 1e-9))
