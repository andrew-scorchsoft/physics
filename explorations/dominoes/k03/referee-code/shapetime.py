"""Shape exponent p by step number and by time, with delete-one-block errors, from bundle.cpp .shape output (fresh seeds)."""
import sys, numpy as np
from ptime import NS, P, bm
G = {(z, q): np.array([[bm(p, k, q) for k in range(z, NS)] for p in P]) for z in (1, 4) for q in (1, 2)}
def fit(y, e, z, q):
    g = G[z, q]; w = 1/e[z:]**2; y = y[z:]; A = (w*g*y).sum(1)/(w*g*g).sum(1); c = (w*(A[:, None]*g-y)**2).sum(1); return P[c.argmin()], c.min(), c[abs(P-.5).argmin()]
for f in sys.argv[1:]:
    a = np.array([l.split() for l in open(f)], float); n = len(a); A = a[:, 2:2+6*NS].reshape(n, NS, 6); J = A.sum(0)-A; F = A.sum(0)
    for lab, i, j, q in (('step number, rms', 1, 0, 2), ('time, mean radius', 4, 3, 1), ('time, rms', 5, 3, 2)):
        h = lambda X: (X[..., i]/X[..., j])**(1/q if q == 2 else 1); m = h(F); jk = h(J); e = np.sqrt((n-1)/n*((jk-jk.mean(0))**2).sum(0))
        for z in (1, 4):
            p, c, ce = fit(m, e, z, q); pj = np.array([fit(x, e, z, q)[0] for x in jk]); print(f"{f} by {lab}, s > {z/32:.3f}: p = {p:.3f}({np.sqrt((n-1)/n*((pj-pj.mean())**2).sum()):.3f}) chi2 {c:.0f}, ellipsoid chi2 {ce:.0f} on {NS-z-1}")
