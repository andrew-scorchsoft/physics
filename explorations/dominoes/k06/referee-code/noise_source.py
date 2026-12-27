"""Referee: (1) noise in Z = phi + phi'/3 from exact modes on the background, whole range; bound max_kappa min(kappa s - kappa^2 S^2/2).
(2) source models I-III: distance minimum to maximum in kicks, and whether V falls for that distance before the minimum."""
import numpy as np
from numba import njit
from scipy.optimize import brentq
from rebuild import M, T, sds
@njit(cache=True)
def zn(lk, o, q, h, sc):
    n = len(o); i = 0
    def co(i):
        p, f, L = o[i]; e = f*f/2; s, ds = sds(p, q); ff = -(3 - e)*(f - s); lH = .5*(L - np.log(3 - e)); x2 = np.exp(2*(lk - i*h - lH))
        return 3 - e, x2 + (3 - e)*(s*s - ds) - 2*f*ff - f*f*(3 - e), x2, lH
    while co(i)[2] > 1e4: i += 1
    x = np.sqrt(co(i)[2]); Q = 1 + 0j; R = (-1 - 1j*x)*Q; A = 2*(lk - i*h) - np.log(4*np.pi**2); G = 2*h
    while i < n - 3 and co(i)[2] > sc*sc:
        c0, c1, c2 = co(i), co(i+1), co(i+2)
        k1, l1 = R, -c0[0]*R - c0[1]*Q
        k2, l2 = R + h*l1, -c1[0]*(R + h*l1) - c1[1]*(Q + h*k1)
        k3, l3 = R + h*l2, -c1[0]*(R + h*l2) - c1[1]*(Q + h*k2)
        k4, l4 = R + G*l3, -c2[0]*(R + G*l3) - c2[1]*(Q + G*k3)
        Q += G/6*(k1 + 2*k2 + 2*k3 + k4); R += G/6*(l1 + 2*l2 + 2*l3 + l4); i += 2
    s2 = np.exp(2*co(i)[3])/4/np.pi**2
    return o[i, 0], np.exp(A)*abs(Q + R/3)**2/s2, np.exp(A)*abs(Q)**2/s2
def bound(m, sc):
    r = np.array([zn(l + m.l0, m.o, m.q, m.h, sc) for l in np.linspace(5, 50, 1801)]); ph, S2 = r[:, 0], r[:, 1]
    x = np.unique(np.concatenate([np.linspace(.2, .86, 20001), np.linspace(.86, m.q[4] + .002, 400001)]))
    sig = np.interp(x, m.o[:, 0], m.sig); s = np.array([sds(y, m.q)[0] for y in x]); S = np.interp(x, ph, S2)*sig**2; j = (s/sig).argmin()
    k0 = s[j]/sig[j]**2; b = max(np.min(k*s - k*k*S/2) for k in k0*np.linspace(.05, 2, 400))
    loc = s*s/2/S; i = loc.argmin()
    return b, S2.max(), ph[S2.argmax()], (s/sig)[j]**2/2, loc[i], x[i]
if __name__ == '__main__':
    for c in ('zeta1.0', 'comp0.587', 'comp0.42'):
        m = M(c)
        for sc in (.5, .1, .01): b = bound(m, sc); print(f"{c} sigma_c={sc}: bound with path noise {b[0]:.1f} (H/2pi: {b[3]:.1f}); largest S^2/sigma^2 {b[1]:.2f} at phi={b[2]:.5f}; smallest s^2/2S^2 anywhere {b[4]:.1f} at phi={b[5]:.5f}", flush=True)
    def V1(p):
        from scipy.integrate import quad
        xi = 80.0118; F = lambda y: quad(lambda z: np.sqrt(1 + z*z*(xi + 6*xi*xi))/(1 + xi*z*z), 0, y)[0]
        y = brentq(lambda y: F(y) - p, 1e-6, 100); return (7.7334e-8*y**2 - 1.05442e-6*y**3 + 2.1e-5/4*y**4)/(1 + xi*y*y)**2
    V2 = lambda p: 1.89e-10*(np.tanh(p/6**.5) + .130383*np.sin(np.tanh(p/6**.5)/.129576))**2
    V3 = lambda p: 7.03e-11*p*p/(.25 + p*p)*(1 + 1.17e-3*np.exp(-(p - 2.188)**2/2/1.59e-2**2))
    for n, V, a, b, H in (('I', V1, .45, .7, 4.98e-6), ('II', V2, .9, 1.3, 3.23e-6), ('III', V3, 2.19, 2.215, 4.72e-6)):
        p = np.linspace(a, b, 2001); v = np.array([V(x) for x in p]) if n == 'I' else V(p); d = np.diff(v)
        z = np.where(d[:-1]*d[1:] < 0)[0]; ex = p[z + 1]; l = (ex[-1] - ex[0]) if len(ex) > 1 else np.nan
        print(f"model {n}: stationary points {ex} V~{v[len(v)//2]:.2e}, distance/sigma = {l*2*np.pi/H:.0f}, V rises above the minimum for that distance: {bool((d[(p[:-1] > ex[-1] + 1e-9) & (p[:-1] < ex[-1] + l)] > 0).all()) if l == l else None}")
