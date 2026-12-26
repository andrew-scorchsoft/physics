"""Referee's own checks of the algebra behind claims 1 and 3 (none of the author's code is used).
Run: python check_proof.py"""
import sympy as sp, mpmath as mp
e, k = sp.symbols("eta k", positive=True)
ok = True
def rep(n, c):
    global ok; ok &= bool(c); print("PASS " if c else "FAIL ", n)

# A. Helicity 2 by hand: C*C must act on the conformally rescaled wave phi = eta^2 j_l(k eta)
# as (d^2+k^2)^2, and give (l-1)l(l+1)(l+2) phi/eta^4.
for l in (2, 3, 4, 6):
    phi = e**2*sp.expand_func(sp.jn(l, k*e)).rewrite(sp.sin)
    L = lambda f: sp.diff(f, e, 2)+k**2*f
    r = L(L(phi)) - (l-1)*l*(l+1)*(l+2)*phi/e**4
    rep(f"helicity 2, l={l}: C*C eigenvalue", abs(sp.N(r.subs({e: sp.Rational(13, 7), k: sp.Rational(5, 3)}), 40, maxn=400)) < 1e-30)

# B. Electric part of the Weyl tensor of a TT wave h(eta)e^{ikz}: E = -(h''-k^2 h)/4, from the
# Ricci tensor. By adjointness C* on an electric potential is f''-k^2 f, as the proof says.
h = sp.Function("h")(e)
R0i0j = -sp.diff(h, e, 2)/2; Ric = (sp.diff(h, e, 2)+k**2*h)/2       # signature -+++
E = R0i0j + Ric/2                                                     # subtract traces, d=4
rep("electric potential, helicity 2", sp.simplify(E + (sp.diff(h, e, 2)-k**2*h)/4) == 0)

# C. Vector weights for claim 3: Fourier transform of (delta-2xx/x^2)/x^{2D}, D = 3/2+lam
D = sp.symbols("D"); r = 1/(4*D*(sp.Rational(1, 2)-D))                # C(D+1)/C(D)
T = sp.simplify(1+2*r*(2*D-1)); Lg = sp.simplify(1+2*r*(2*D-1)*(2*D-2))
lam = sp.symbols("lam")
rep("vector weights 1:(1/2-lam)/(1/2+lam)",
    sp.simplify((Lg/T).subs(D, sp.Rational(3, 2)+lam)-(sp.Rational(1, 2)-lam)/(sp.Rational(1, 2)+lam)) == 0)

# D. Spin-1 blind waves: transverse A = eta j_l(k eta) solves A''+k^2 A = l(l+1)A/eta^2.
for l in (2, 3):
    A = e*sp.expand_func(sp.jn(l, k*e)).rewrite(sp.sin)
    rep(f"blind current l={l}", sp.simplify(sp.diff(A, e, 2)+k**2*A-l*(l+1)*A/e**2) == 0)

# E. Density step: do eta^-2 j_l(k eta), l>=2, approximate an arbitrary smooth u on [0,eta1]
# together with derivatives, including u(0) != 0?  Least squares on u, u', u''.
import numpy as np
from scipy.special import spherical_jn
x = np.linspace(1e-3, 3, 300)
def j2(l, z):
    f = spherical_jn(l, z); d = spherical_jn(l, z, True); return f, d
def u3(l):
    f, d = j2(l, x); dd = -2*d/x-(1-l*(l+1)/x**2)*f
    return np.concatenate([f/x**2, d/x**2-2*f/x**3, dd/x**2-4*d/x**3+6*f/x**4])
c, s = np.cos(5*x), np.sin(5*x)
target = np.concatenate([1+c, -5*s, -25*c])
errs = []
for N in (8, 14, 20):
    A = np.array([u3(l) for l in range(2, 2+N)]).T; A = A/np.linalg.norm(A, axis=0)
    y = np.linalg.lstsq(A, target, rcond=1e-14)[0]
    errs.append(np.abs(A@y-target).max())
print("   C^2 error with 8, 14, 20 blind waves:", ["%.1e" % q for q in errs])
rep("blind waves are dense, up to eta = 0", errs[-1] < 1e-4)
raise SystemExit(not ok)
