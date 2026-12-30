#!/usr/bin/env python3
"""Referee 1: own search for counterexamples, the loop (leg) argument, and the ceiling test
with three-body decays included. Written without using check.py's code. About 90 seconds."""
import os; os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np
from scipy.optimize import least_squares
rng = np.random.default_rng(1); H = np.vdot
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
print('A. Smallest combined amplitude reached from random starts (units K1 GeV^2)')
for r in (.3, 1., 9., 20., 23., 40.):
    print('   r=%-4g proton only %.1e | six channels %.1e' % (r, solve(P, 1/r, 8)[0], solve(SIX, 1/r, 3)[0]), flush=True)
print('   r=1, one of the six dropped:', {c: '%.0e' % solve([x for x in SIX if x != c], 1., 12)[0] for c in SIX}, flush=True)
print('   X alone: five-channel set %.1e' % solve(P, 0., 5)[0])

print('B. Loop corrections that sit on external legs keep the exact zero (it moves)')
vub = V[2]; yt = np.outer(vub.conj(), vub)                 # (Yu^dag Yu) in the down basis, top only
for eps in (.03, .3): print('   leg factor 1+%.2f*top projector: proton-only residual %.1e' % (eps, solve(P, 1., 12, ZQ=EYE + eps*yt)[0]), flush=True)
Z = EYE + .3*(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))); print('   arbitrary matrix on the doublet legs: %.1e' % solve(P, 1., 15, ZQ=Z)[0])

print('D. Total proton rate including nu K pi, against the X-alone minimum (chiral perturbation theory widths of arXiv:2605.17525)')
# units (0.1 GeV)^5 |C|^2 ; C_dsu = -N12, C_sud = N21 ; pseudoscalar-only (B.2f,g) and with vector mesons (C.10c,d)
three = {'no vectors': (.137 + .019, .135 + .075, .2 - .037), 'with vectors': (.136 + .02, .277 + .152, .23 - .061)}
def three_body(n12, n21, k): a, b, c = three[k]; return a*np.sum(abs(n12)**2) + b*np.sum(abs(n21)**2) + c*np.real(H(n21, -n12))
def two_body(c):
    C1, C2, n11, n12, n21 = c
    return 19.7*sum(abs(C1[:, 0])**2 + abs(C2[:, 0])**2) + 6.6*sum(abs(C1[:, 1])**2 + abs(C2[:, 1])**2) + 39.2*np.sum(abs(n11)**2) + .73*np.sum(abs(n12)**2) + 11.3*np.sum(abs(n21)**2) + 5.76*np.real(H(n21, n12))
sqrtm = lambda c: np.concatenate([R(np.sqrt(19.7)*np.r_[c[0][:, 0], c[1][:, 0]]), R(np.sqrt(6.6)*np.r_[c[0][:, 1], c[1][:, 1]]), R(np.sqrt(39.2)*c[2]), R(np.sqrt(11.3)*(c[4] + .2549*c[3]))])
def mintot(k2, starts): return min(2*least_squares(lambda x: sqrtm(coef(x, k2)), rng.normal(size=42), max_nfev=60).cost for _ in range(starts))
m0 = mintot(0., 12); y = abs(V[0, 2])/np.hypot(abs(V[0, 1]), abs(V[0, 2]))
print('   minimum two-body rate, X alone: %.2e K1^2 (case c of the 2005 paper: %.2e)' % (m0, 13.2*abs(V[0, 2])**2))
for r in (.3, 1., 5., 14.):
    for name, x in (('lattice ratio', w2/w1), ('ChPT ratio', 5.76/1.46)):
        if x*(1 + r)*y > 1: continue
        n21 = np.array([y*(1 + 1/r)]); n12 = -x*n21
        print('   r=%-4g %-13s nuKpi rate at the exact zero / X-alone minimum:' % (r, name), {k: round(three_body(n12, n21, k)/m0, 1) for k in three})
n21 = 2*y*y; print('   near-zero of section 5, r=1: two-body %.1e + three-body %.1e K1^2, so %.0f times below the X-alone minimum' % (11.3*n21**2, .429*n21**2, m0/(11.73*n21**2)))
tau = lambda G: 6.582e-25/(G*1e-5*(4*np.pi*2.7/40/1e32)**2)/3.156e7
print('   total proton lifetime at M=1e16 GeV, r=1: exact zero %.1e yr, X-alone ceiling %.1e yr' % (tau(three_body(-2.739*2*y*np.ones(1), 2*y*np.ones(1), 'with vectors')), tau(m0)))
al = .003; case = 2*(.9383**2 - .4976**2)**2/(8*np.pi*.9383**3*.139**2)*(1.43*al)**2*(1 + .9383/1.15*(.81 - .44))**2*.0037**2*(4*np.pi)**2/1e64
print('E. 2005 paper, eq. (9) from its own inputs: %.2e yr/alpha^2 (quoted 1.5e39); with g^2/2M^2 before the Fierz step: %.2e' % (6.582e-25/case/3.156e7, 4*6.582e-25/case/3.156e7))
print('F. Is case c the minimum for X alone? Same check with the chiral coefficients of the 2005 paper')
D_, F_, b_ = .81, .44, .9383/1.15; ph = lambda m: (1 - (m/.9383)**2)**2
kp, kk, kn, g1, g2 = ph(.138)*(1 + D_ + F_)**2, ph(.4976)*(1 + b_*(D_ - F_))**2, ph(.4937), 2*b_*D_/3, 1 + b_*(D_ + 3*F_)/3
def s05(c): return np.concatenate([R(np.sqrt(kp/2)*np.r_[c[0][:, 0], c[1][:, 0]]), R(np.sqrt(kk)*np.r_[c[0][:, 1], c[1][:, 1]]), R(np.sqrt(kp)*c[2]), R(np.sqrt(kn)*(g1*c[3] + g2*c[4]))])
sols = [least_squares(lambda x: s05(coef(x, 0.)), rng.normal(size=42), max_nfev=80) for _ in range(12)]; m = 2*min(s.cost for s in sols); cc = 2*kk*abs(V[0, 2])**2
print('   lowest total found %.2e, case c %.2e: with X alone the proton can live %.2f times longer than case c' % (m, cc, cc/m))
