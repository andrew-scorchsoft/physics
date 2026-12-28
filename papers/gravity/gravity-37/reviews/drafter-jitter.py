"""How far each electric wave moves the edge in the vacuum, in transverse-traceless gauge on the slice t = 0.
Written and run by the agent that drafted the paper. It isn't a referee's report. Needs sympy, numpy and scipy, and takes under a minute.
A mode Y with <Y^2> = 1 has h_nn = p(r) Y/r^3 and K_nn = P(r) Y/r^3."""
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.special import spherical_jn

r, lam = sp.symbols("r lambda", positive=True); mu = lam - 2
p = sp.Function("p")(r); h = p/r**3
zero = lambda e: sp.simplify(sp.expand(e)) == 0

print("== where the edge goes")
div_A = -r*sp.diff(h, r) - 3*h                                    # D^A h_rA, from the transverse condition
div_AB = -r*sp.diff(div_A, r) - 3*div_A                           # D^A D^B h_AB, from the same condition
dH = -h/r - div_A/r - sp.diff(h, r)/2                             # change of the mean curvature of r = const
J = (sp.diff(p, r) + p/r)/(2*r)
print("fixed V3: change of mean curvature = J/r^2:", zero(dH - J/r**2), " so X = -J/mu")
nu0 = div_AB - lam*h + h                                          # r^2 times the change of the sphere's scalar curvature
phinu = sp.diff(p, r, 2) - lam*p/r**2                             # -2 r^3 C_rtrt = r^3 d^2 h_nn/dt^2, and p obeys the radial wave equation
print("fixed V4: Lemmas 1 and 2 give mu X = -(r nu0 - phi_nu)/2 = -J:", zero((r*nu0 - phinu)/2 - J))

print("== variance for each mode, in units of G, at R = 1")
def quadsum(f, K=400.):
    pts = np.linspace(1e-6, K, 801)
    return sum(quad(f, a, b, epsabs=1e-13)[0] for a, b in zip(pts[:-1], pts[1:]))
for l in (2, 3, 5, 10):
    L = l*(l+1); m = L - 2
    X = L/(np.pi*m)*quadsum(lambda k: (2*spherical_jn(l, k) + k*spherical_jn(l, k, True))**2/k**3)
    T = L*m/(np.pi*(l*(l-1))**2)*quadsum(lambda k: spherical_jn(l, k)**2/k)
    print("l = %2d  outwards %.6f, closed form %.6f | in time %.6f, closed form %.6f"
          % (l, X, (L+16)/(6*np.pi*m**2), T, m/(2*np.pi*(l*(l-1))**2)))

print("== summed over the 2l+1 electric modes up to l = N: finite for each l, and growing like ln N")
for N in (10, 100, 1000, 10000, 100000):
    l = np.arange(2, N+1, dtype=float); L = l*(l+1); m = L - 2
    print("N = %6d  outwards %.4f" % (N, np.sum((2*l+1)*(L+16)/(6*np.pi*m**2))))
print("expected change per factor of ten, for large N: ln(10)/(3 pi) = %.4f" % (np.log(10)/(3*np.pi)))
