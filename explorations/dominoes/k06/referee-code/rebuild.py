"""Referee's own rebuild of the K06 example. Only the potential and tuned.json are taken from the authors.
Modes: flat-gauge field perturbation Q, not zeta:  Q'' + (3-e)Q' + [(k/aH)^2 + M]Q = 0,
M = (3-e)(s^2 - s') - 2 f f'' - f^2 (3-e), f = phi', e = f^2/2, s = -dlnV/dphi. P = k^3/2pi^2 |Q/f|^2."""
import json, os, sys
import numpy as np
from numba import njit
H0 = os.path.dirname(os.path.abspath(__file__))
T = json.load(open(os.path.join(H0, '..', 'tuned.json')))

@njit(cache=True)
def sds(p, q):
    r = np.sqrt((p + .7)**2 + .09); A = .00774 + .0161*r
    th = np.tanh((p - q[0])/q[1]); D = .5*(1 - th); dD = -.5*(1 - th*th)/q[1]
    y = (p - q[4])/q[5]
    if y > 0: sp = y + np.log1p(np.exp(-y)); lg = 1/(1 + np.exp(-y))
    else: sp = np.log1p(np.exp(y)); lg = np.exp(y)/(1 + np.exp(y))
    return A*D + q[2] + q[3]*q[5]*sp, .0161*(p + .7)/r*D + A*dD + q[3]*lg

@njit(cache=True)
def bgd(q, L0, p0, h, n):
    o = np.zeros((n, 3)); y = np.array([p0, sds(p0, q)[0], L0])
    def F(y):
        s = sds(y[0], q)[0]
        return np.array([y[1], -(3 - y[1]**2/2)*(y[1] - s), -s*y[1]])
    for i in range(n):
        o[i] = y
        if y[1]**2 >= 2: return o[:i+1]
        a = F(y); b = F(y + h/2*a); c = F(y + h/2*b); d = F(y + h*c)
        y = y + h/6*(a + 2*b + 2*c + d)
    return o

@njit(cache=True)
def mode(lk, o, q, h, sub, late):
    """P_zeta at the end of the integration; background step h, mode step 2h."""
    n = len(o)
    def co(i):
        p, f, L = o[i]; e = f*f/2; s, ds = sds(p, q); ff = -(3 - e)*(f - s)
        lH = .5*(L - np.log(3 - e)); x2 = np.exp(2*(lk - i*h - lH))
        return 3 - e, x2 + (3 - e)*(s*s - ds) - 2*f*ff - f*f*(3 - e), x2, lH
    i = 0
    while co(i)[2] > sub**2: i += 1
    x = np.sqrt(co(i)[2]); Q = 1 + 0j; R = (-1 - 1j*x)*Q; ln0 = 2*(lk - i*h) - np.log(4*np.pi**2)
    G = 2*h
    while i < n - 3:
        c0, c1, c2 = co(i), co(i+1), co(i+2)
        k1, l1 = R, -c0[0]*R - c0[1]*Q
        k2, l2 = R + h*l1, -c1[0]*(R + h*l1) - c1[1]*(Q + h*k1)
        k3, l3 = R + h*l2, -c1[0]*(R + h*l2) - c1[1]*(Q + h*k2)
        k4, l4 = R + G*l3, -c2[0]*(R + G*l3) - c2[1]*(Q + G*k3)
        Q += G/6*(k1 + 2*k2 + 2*k3 + k4); R += G/6*(l1 + 2*l2 + 2*l3 + l4); i += 2
    return np.exp(ln0)*abs(Q/o[i, 1])**2

class M:
    def __init__(self, conv, h=5e-4, q=None, L0=None):
        t = T[conv]; self.q = np.array(t['q'] if q is None else q); self.h = h
        self.o = bgd(self.q, t['lnV0'] if L0 is None else L0, -.14, h, int(75/h))
        o = self.o; e = o[:, 1]**2/2; self.lH = .5*(o[:, 2] - np.log(3 - e)); N = h*np.arange(len(o))
        self.i0 = np.searchsorted(o[:, 0], 0.); self.N = N - N[self.i0]; self.l0 = N[self.i0] + self.lH[self.i0]
        self.sig = np.exp(self.lH)/2/np.pi
    def P(self, lk, sub=100.): return np.array([mode(x + self.l0, self.o, self.q, self.h, sub, 0) for x in np.atleast_1d(lk)])

if __name__ == '__main__':
    print('conv      A_s       n_s     running     r       N_end  lnk_end  P_peak  lnk_pk  min(phi\')/sig  min s/sig  efolds with phi\'<1.5 min')
    for c in sys.argv[1:] or T:
        m = M(c); d = .5; p = np.log(m.P([-2*d, -d, 0, d, 2*d])); o = m.o
        ns = 1 + (p[3] - p[1])/2/d; al = (p[4] - 2*p[2] + p[0])/4/d**2
        lk = np.linspace(28, 46, 91); P = m.P(lk); i = P.argmax(); eps = o[m.i0, 1]**2/2
        w = (o[:, 0] > .8) & (o[:, 0] < m.q[4] + .05); f = o[w, 1]/m.sig[w]; j = np.where(w)[0][f.argmin()]
        x = np.linspace(.86, m.q[4], 400001); smin = min(sds(y, m.q)[0] for y in x)/m.sig[j]
        print(f"{c:9s} {np.exp(p[2]):.3e} {ns:.4f} {al:+.5f} {16*eps:.4f} {m.N[-1]:.2f} {m.N[-1]+m.lH[-1]-m.lH[m.i0]:.2f} {P[i]:.4f} {lk[i]:.1f} {f.min():.2f} {smin:.3f} {(f<1.5*f.min()).sum()*m.h:.2f}  1/alpha^2={1/smin**2:.4f}", flush=True)
        if c == 'zeta1.0':
            print('  lnk:', ' '.join(f'{a:.0f}:{b:.1e}' for a, b in zip(lk[::5], P[::5])))
            mm = M(c, 2.5e-4); print('  halved step: P(34), P(36) ratio', mm.P([34, 36])/m.P([34, 36]))
