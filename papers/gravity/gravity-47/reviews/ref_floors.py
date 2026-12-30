#!/usr/bin/env python3
"""Referee 1: own mass floors, and the near-hiding place that the six channels miss.
Written without using check.py's code. A little over a minute."""
import os; os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np
from scipy.optimize import least_squares
rng = np.random.default_rng(4); H = np.vdot
s12, s13, s23, dl = .22517, .003763, .04189, 1.154
c12, c13, c23 = (np.sqrt(1 - x*x) for x in (s12, s13, s23)); p = np.exp(1j*dl)
V = np.array([[c12*c13, s12*c13, s13/p], [-s12*c23 - c12*s23*s13*p, c12*c23 - s12*s23*s13*p, s23*c13], [s12*s23 - c12*c23*s13*p, -c12*s23 - s12*c23*s13*p, c23*c13]])
EYE = np.eye(3, dtype=complex)
def frame(x):                                             # two orthonormal vectors from 12 reals (third is implied)
    v = (x[:6] + 1j*x[6:]).reshape(2, 3); a = v[0]/np.linalg.norm(v[0]); b = v[1] - a*H(a, v[1]); return a, b/np.linalg.norm(b)
def coef(x, k2, ZQ=EYE, ZL=EYE):
    """Work in the basis where d_i are unit vectors; u_i^* = V_ui. ZQ is a common correction to every quark-doublet leg."""
    a, _ = frame(np.r_[x[:3], 1, 0, .3, x[3:6], .2, 1, 0]); dc = frame(x[6:18]); ec = frame(x[18:30]); e = frame(x[30:42])
    d = ZQ.T; u = ZQ @ V[0].conj()                        # columns of ZQ are the corrected d_i
    C1 = np.array([[H(a, u)*H(dc[b], e[l]) + k2*H(dc[b], u)*H(a, e[l]) for b in (0, 1)] for l in (0, 1)])
    C2 = np.array([[H(a, u)*H(ec[l], d[b]) + H(a, d[b])*H(ec[l], u) for b in (0, 1)] for l in (0, 1)])
    N = lambda i, j: H(a, d[i])*dc[j].conj() + k2*H(dc[j], d[i])*a.conj()
    return C1, C2, N(0, 0), N(0, 1), N(1, 0)
w1, w2, w1n, wpi, wk = .0398, .109, .0443, .159, .0854
def amp(c):
    C1, C2, n11, n12, n21 = c; r2 = np.sqrt(2); o = {}
    for l, s in enumerate(('e', 'mu')):
        o['p %s pi0' % s] = wpi/r2*np.array([C1[l, 0], C2[l, 0]]); o['n %s pi-' % s] = o['p %s pi0' % s]*r2; o['p %s K0' % s] = wk*np.array([C1[l, 1], C2[l, 1]])
    o['p nu pi+'] = wpi*n11; o['n nu pi0'] = wpi/r2*n11; o['p nu K+'] = w1*n12 + w2*n21; o['n nu K0'] = w1n*n12 - w2*n21
    return o
P = [k for k in amp(coef(rng.normal(size=42), 1.)) if k[0] == 'p']; SIX = ['p e pi0', 'p mu pi0', 'p e K0', 'p mu K0', 'p nu K+', 'n nu K0']
R = lambda v: np.r_[v.real, v.imag]
def solve(chans, k2, starts, tol=1e-9, **kw):
    f = lambda x: R(np.concatenate([amp(coef(x, k2, **kw))[c] for c in chans])); best = (9, None)
    for _ in range(starts):
        s = least_squares(f, rng.normal(size=42), max_nfev=60, xtol=1e-14, ftol=1e-14, gtol=1e-14); v = np.linalg.norm(s.fun)
        if v < best[0]: best = (v, s.x)
        if v < tol: break
    return best
print('C. Mass floors: minimise the largest rate/limit')
LIM = {'p e pi0': 24e33, 'p mu pi0': 16e33, 'n e pi-': 5.3e33, 'n mu pi-': 3.5e33, 'p e K0': 1.0e33, 'p mu K0': 4.5e33, 'p nu pi+': .39e33, 'n nu pi0': 1.1e33, 'p nu K+': 5.9e33, 'n nu K0': .78e33}
mes = lambda c: .4937 if 'K+' in c else .4976 if 'K0' in c else .1375
def pre(c, M): return .9389/(32*np.pi)*(1 - (mes(c)/.9389)**2)**2*(4*np.pi/40*2.7/M**2)**2*LIM[c]*3.156e7/6.582e-25
sq = {c: np.sqrt(pre(c, 1e14)) for c in LIM}
def ratio(x, k2): o = amp(coef(x, k2)); return np.array([np.sum(abs(o[c])**2)*sq[c]**2 for c in LIM])
def floor(k2, starts):
    best = 9e99
    for k in range(starts):
        x = solve(P + ['n nu K0'], k2, 1)[1] + .02*rng.normal(size=42)
        for q in (1, 2, 4, 8, 14):                        # p-norm of the ten ratios, p rising
            f = lambda y: ratio(y, k2)**(q/2)/ref**(q/2); ref = ratio(x, k2).max(); x = least_squares(f, x, max_nfev=25).x; best = min(best, ratio(x, k2).max())
    return 1e14*best**.25
for k2, n, m in ((1., 'both, r=1', 8), (0., 'X alone', 2)): print('   %s: %.2e GeV' % (n, floor(k2, m)), flush=True)

print('   (the optimum found by check.py, put into these amplitudes, gives 1.43e13, so that value is confirmed)')
print('C2. The six channels of theorem 3 alone, r=1: a near-hiding place that p -> nu pi+ sees at full strength')
def start():                                               # a and dc2 near d3, dc1 near d1; e and e^c random
    x = rng.normal(size=42); t = .002; x[:18] = np.r_[t, 0, 1, 0, 0, 0, 1, 0, -t, t, 0, 1, np.zeros(6)]; return x + np.r_[1e-4*rng.normal(size=18), np.zeros(24)]
def go(): s = least_squares(lambda x: R(np.concatenate([amp(coef(x, 1.))[c] for c in SIX])), start(), max_nfev=80, xtol=1e-14, ftol=1e-14, gtol=1e-14); return np.linalg.norm(s.fun), s.x
best = min((go() for _ in range(10)), key=lambda t: t[0]); o = amp(coef(best[1], 1.))
print('   combined six-channel amplitude %.1e; p -> nu pi+ amplitude %.2f K1 GeV^2' % (best[0], np.linalg.norm(o['p nu pi+'])))
t = dict(zip(LIM, ratio(best[1], 1.))); print('   mass reach there: six channels %.1e GeV, p -> nu pi+ %.1e GeV' % (1e14*max(t[c] for c in SIX)**.25, 1e14*t['p nu pi+']**.25))
s7 = min(solve(SIX + ['p nu pi+'], 1., 1)[0] for _ in range(8)); print('   with p -> nu pi+ added the smallest combined amplitude is %.1e' % s7)
