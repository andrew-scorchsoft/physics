"""Desk check of idea T13-41. Conformal gravity's expansion law E^2 = -q0 + (1+q0)(1+z)^2, open space, against DESI DR2 distances
with the overall scale free. Put the two DESI DR2 files named in ../../expansion/SOURCES.md in EXPANSION_DATA."""
import os, numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
P = os.environ['EXPANSION_DATA']+'/dr2_desi_gaussian_bao_ALL_GCcomb_'
L = [l.split() for l in open(P+'mean.txt') if l[0] != '#']; Ci = np.linalg.inv(np.loadtxt(P+'cov.txt')); z = [float(l[0]) for l in L]; v = np.array([float(l[1]) for l in L]); kind = [l[2] for l in L]
def one(E, ok, z, k):
    I = quad(lambda x: 1/E(x), 0, z)[0]; dm = np.sinh(np.sqrt(ok)*I)/np.sqrt(ok) if ok > 0 else I; dh = 1/E(z)
    return dm if 'DM' in k else dh if 'DH' in k else (z*dm*dm*dh)**(1/3)
def chi2(E, ok): m = np.array([one(E, ok, a, b) for a, b in zip(z, kind)]); r = v-m*(m@Ci@v)/(m@Ci@m); return r@Ci@r
cg = lambda q: chi2(lambda x: np.sqrt(-q+(1+q)*(1+x)**2), 1+q); lc = lambda m: chi2(lambda x: np.sqrt(m*(1+x)**3+1-m), 0)
for n, f, b in (('conformal gravity', cg, (-.999, -.001)), ('standard cosmology', lc, (.1, .6))): r = minimize_scalar(f, bounds=b, method='bounded'); print(n, 'best parameter %.3f, chi-squared %.1f for %d numbers' % (r.x, r.fun, len(v)))
print('conformal gravity at q0 = -0.37: chi-squared %.1f' % cg(-.37))
