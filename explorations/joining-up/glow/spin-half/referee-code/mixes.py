"""Slow kicks: the least bound over all mixes with Newton's pull at both kicks, against trace-only, J >= 3 only.
Also: a trace-only pull on a nearly massless Dirac particle."""
import numpy as np
from scipy.optimize import minimize
from kicks import *
J = JProj(True, nth=50)
def tens(mat, M, p1, p2):
    X = amp(mat, J.n+0j, M, p1, p2, contact=False); return X-J.low(X)
D = Dirac(1.)
for M in (2.4, 4., 10., 20.):
    for eps in ((1e-2, 1e-3) if M < 20 else (1e-1, 1e-2)):   # much smaller Q^2 drowns in rounding here
        p1 = np.array([M/2, 0, 0, np.sqrt(M*M/4+eps)]); p2 = np.array([M, 0, 0, 0])-p1; X = tens(D, M, p1, p2)
        # f0 = 4 f2 - 3: trace-only at f2 = 0
        t = np.array([[tfun(X, X.conj(), Fmat(p1, *a), Fmat(p2, *b)).real for b in ((0, -3), (1, 4))] for a in ((0, -3), (1, 4))])
        t0 = J.w@abs(t[0, 0]); g = lambda z: J.w@abs(np.einsum('a,b,abn->n', [1, z[0]], [1, z[1]], t))/t0
        best = min((minimize(g, z0, method='Nelder-Mead', options=dict(xatol=1e-9, fatol=1e-8, maxiter=3000)) for z0 in [(0, 0), (-.1, 0), (0, -.1), (-.05, .01), (.1, -.1), (-.5, .5), (-.01, 0)]), key=lambda r: r.fun)
        print(f"pair mass {M}, Q^2 = {eps}: least/trace-only {best.fun:.3f} at f2 = {best.x[0]:.4f}, {best.x[1]:.4f};  Einstein/trace-only {g((1, 1)):.3g}")
print("trace-only bound / Einstein bound for a light Dirac particle, J >= 3 (should fall as m^4):")
p1 = np.array([1.1, .7, .3, 1.5]); p2 = np.array([2., 0, 0, 0])-p1
for m in (.3, .1, .03, .01):
    X = tens(Dirac(m), 2., p1, p2); I = lambda f: J.w@abs(tfun(X, X.conj(), Fmat(p1, *f), Fmat(p2, *f)))
    r = I((0, 1))/I((1, 1)); print(f"  m = {m}: {r:.2e},  / m^4 = {r/m**4:.3f}")
