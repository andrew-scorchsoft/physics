#!/usr/bin/env python3
"""L4[X0 K_v] on the D531 chart: two resolutions, two X0 radii, two R-seam radii.  alpha=3, rho_U=1/6.
Usage: check_lower_integral.py [alpha rho_U]   (no arguments: asserted reference run, under a minute on 2+ cores)"""
import os; os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys, numpy as np
from multiprocessing import Pool
import lower_kv as K
K.CT = np.complex128          # long double gives the same 13 digits, ten times slower
REF = (-1.0803187706e-6, 5.9198113753e-6)
def go(kw): return K.integrate(**kw)
if __name__ == '__main__':
    al, rho = (float(sys.argv[1]), float(sys.argv[2])) if len(sys.argv) > 2 else (3, 1/6)
    runs = [dict(nq=10, nt=20, Np=32, Na=24), dict(nq=8, nt=24, Np=40, Na=32, Ra=.4, seam='sqrt'), dict(nq=12, nt=24, Np=40, center=True)]
    with Pool(3) as p: out = p.map(go, [dict(al=al, rho=rho, **r) for r in runs])
    T = []
    for r, (res, P) in zip(runs, out):
        print(r, ' P =', complex(sum(P.values()))); T.append(K.table(res))
    assert max(abs(a-b) for a, b in zip(T[0], T[1])) < 1e-13
    assert all(abs(v.real) < 1e-15 for v in T[0])
    if len(sys.argv) < 3:
        assert all(abs(v.imag-r) < 2e-14 for v, r in zip(T[0], REF))
        assert abs(sum(out[0][1].values())+2.21468107005e-7j) < 1e-17
        # the centre value X(f_A(0)) is a different (wrong) state: even the signs differ
        assert T[2][0].imag > 0 > T[2][1].imag
        print('PASS  word1 =', T[0][0].imag, 'i  word2 =', T[0][1].imag, 'i  word1-word2 =', (T[0][0]-T[0][1]).imag, 'i')
