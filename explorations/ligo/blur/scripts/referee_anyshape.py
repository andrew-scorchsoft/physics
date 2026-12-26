"""Does letting R rise above 1 or go negative beat the any-shape bound? Uses the balance's linear templates from
dual.py (their code; referee_force.py checks the underlying fit separately). The energy goes as the square of
int k |R| sqrt(w) dk, so a negative stretch costs as much as a positive one.
    python dual.py build 40 j 3 DIR   for j = 0, 1, 2, then   python referee_anyshape.py DIR"""
import sys
import numpy as np
from scipy.optimize import lsq_linear, brentq
import dual, anyshape as A, blur as B
a, T, r0 = dual.load(40, sys.argv[1]); n = T.shape[1]; one = np.ones(n)
def least(name, up, down, rise=6.17):
    v, v0 = A.cost(name); rho = np.sqrt((r0**2).sum()+rise); sc = v.max(); u = v/sc
    M = np.hstack([T, -T]); vv = np.append(u, u); lo = np.zeros(2*n); hi = np.append(up*one, max(down, 1e-9)*one)
    def best(w):
        x = lsq_linear(np.vstack([M, w*vv, 1e-7*np.eye(2*n)]), np.concatenate([T @ one-a, [0], np.zeros(2*n)]), (lo, hi), method="bvls", tol=1e-13, max_iter=5000).x
        return x, np.linalg.norm(a-T @ one+M @ x)
    w = np.exp(brentq(lambda y: best(np.exp(y))[1]-rho, np.log(1e-5), np.log(1e7), xtol=1e-5)); x = best(w)[0]
    return B.RH**3/(6*np.pi**2)/B.TESTS[name][1]*(sc*(vv @ x)+v0)**2/B.QB, x[:n]-x[n:], v0/(sc*(vv @ x)+v0)
for name in ("pathfinder", "sodium"):
    for up, down in ((1, 0), (1.1, 0), (2, 0), (1, 1), (2, 2), (10, 10)):
        q, c, f = least(name, up, down)
        print("%-10s R from %5.1f to %4.1f: at least 10^%.2f   (largest R %.2f, least %.2f; share of the cost from k < 1/mm %.1e)" % (name, -down, up, np.log10(q), c.max(), c.min(), f), flush=True)
