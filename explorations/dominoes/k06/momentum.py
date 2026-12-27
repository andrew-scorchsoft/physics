"""K06: what changes when momentum and the true noise are kept.
1. Noise. Z = phi + phi'/3 has drift exactly s(phi) (up to O(eps)). Its true noise is
   S^2 = k^3/(2 pi^2) |dphi_k + dphi_k'/3|^2 dln(k)/dN at k = sc a H, with dphi = phi' zeta along the background.
   Prints the largest S^2/sigma^2. The bound becomes lambda_1 >= min(s)^2/(2 max S^2).
2. Rate. Simulates d phi = pi dN + sigma dW, d pi = -3(pi - s(phi)) dN with many copies, noise tilted by -min(s)/sigma
   (Girsanov), and resampling. The growth of the total weight gives the lowest rate of the two-variable problem."""
import json, sys
import numpy as np
from numba import njit
from model import solve, slope, rhs
from rate import survives, bisect

@njit(cache=True)
def znoise(lnk, bg, q, h, sc):
    n = len(bg); i = 0
    while i < n - 3 and lnk - (i*h + bg[i, 3]) > np.log(100.): i += 1
    v = bg[i, 1]; x = np.exp(lnk - i*h - bg[i, 3])
    # start from the vacuum for u = dphi_k, then evolve z = zeta_k = u/phi', which has no large mass terms
    u = 1.0 + 0j; w = (-1j*x - 1)*u; lnA = 2*(lnk - i*h) - np.log(4*np.pi**2)
    z, y = u/v, (w - rhs(bg[i, 0], v, q)/v*u)/v
    H2 = 2*h; f = np.empty(3); g = np.empty(3)
    while i < n - 3 and lnk - (i*h + bg[i, 3]) > np.log(sc):
        for j in range(3):
            v = bg[i+j, 1]; f[j] = 3 - v*v/2 + 2*rhs(bg[i+j, 0], v, q)/v; g[j] = np.exp(2*(lnk - (i+j)*h - bg[i+j, 3]))
        k1, l1 = y, -f[0]*y - g[0]*z
        k2, l2 = y + h*l1, -f[1]*(y + h*l1) - g[1]*(z + h*k1)
        k3, l3 = y + h*l2, -f[1]*(y + h*l2) - g[1]*(z + h*k2)
        k4, l4 = y + H2*l3, -f[2]*(y + H2*l3) - g[2]*(z + H2*k3)
        z += H2/6*(k1 + 2*k2 + 2*k3 + k4); y += H2/6*(l1 + 2*l2 + 2*l3 + l4); i += 2
    v = bg[i, 1]; dv = rhs(bg[i, 0], v, q); u = v*z; w = v*y + dv*z
    c = u + w/3; sig2 = np.exp(2*bg[i, 3])/(4*np.pi**2)
    return i*h, np.exp(lnA)*(c.real**2 + c.imag**2)/sig2*(1 - v*v/2), np.exp(lnA)*(u.real**2 + u.imag**2)/sig2

@njit(cache=True)
def copies(q, sig, p0, smin, dt, nT, burn, M, seed, block=0.1, pe=1e9, fric=3.0):
    """Lowest rate minus smin^2/(2 sigma^2), field and momentum. With f = exp(-c Z), Z = phi + pi/3, c = smin/sigma^2,
    survival = f(Z_0) E_Q[exp(-int(c s - c^2 sigma^2/2)) / f(Z_N)], where Q lowers the phi drift by c sigma^2 = smin.
    So the copies move with drift pi - smin and are killed at the extra rate c (s - smin) >= 0. No absorbing wall.
    With smin = 0 this is plain simulation, and pe is an exit wall. fric = 3 is the true friction."""
    np.random.seed(seed); c = smin/sig**2
    p = np.full(M, p0); v = np.full(M, smin); W = np.zeros(M); lg = np.empty(nT); per = int(round(block/dt)); sd = sig*np.sqrt(dt)
    pn = np.empty(M); vn = np.empty(M)
    for t in range(nT):
        for i in range(M):
            P, V, A = p[i], v[i], 0.0
            for _ in range(per):
                s = slope(P, q); A += c*(s - smin)*dt
                P += (V - smin)*dt + sd*np.random.normal(); V -= fric*(V - s)*dt
                if P > pe: A = 1e9; break
            p[i], v[i], W[i] = P, V, np.exp(-A)
        tot = W.sum(); lg[t] = np.log(tot/M); cum = 0.0; U = np.random.random(); j = 0
        for i in range(M):                                 # systematic resampling
            cum += W[i]/tot*M
            while j < M and U + j < cum: pn[j], vn[j] = p[i], v[i]; j += 1
        while j < M: pn[j], vn[j] = p[M-1], v[M-1]; j += 1
        p[:] = pn; v[:] = vn
    return -lg[burn:]/block

def rate_with(S, phs, q, p0, p1, h):
    x = np.arange(p0 + h/2, p1, h); sg = np.interp(x, phs, S); a = np.array([slope(y, q) for y in x])/sg
    return bisect(lambda l: survives(a, sg, h, l), 0, (a.min()**2 + 1)), a.min()**2/2

if __name__ == '__main__':
    r = json.load(open('tuned.json'))
    for conv in sys.argv[1:] or ['zeta1.0', 'comp0.587']:
        t = r[conv]; q = np.array(t['q']); sig = t['sigma']; m = solve(q, t['lnV0']); b = m['bg']
        ph = np.linspace(q[0], q[4], 200001); sl = np.array([slope(x, q) for x in ph]); smin = sl.min(); a = smin/sig
        for sc in (0.5, 0.1, 0.01):
            o = np.array([znoise(l + m['lk0'], b, q, m['h'], sc) for l in np.linspace(26, 50, 961)])
            f = np.interp(o[:, 0] - m['i0']*m['h'], m['N'], b[:, 0]); S = np.sqrt(o[:, 1])*sig
            lam, lo = rate_with(S, f, q, q[0], q[4] + 2e-3, sig/2)
            near = abs(f - ph[sl.argmin()]) < 100*sig
            print(f"{conv} sc={sc}: S/sigma where the slope is smallest {np.interp(ph[sl.argmin()], f, S)/sig:.3f}; "
                  f"min s^2/(2S^2) = {lo:.1f}; one-variable rate with noise S(phi) = {lam:.1f}", flush=True)
        for dt in (4e-3, 2e-3):
            g = copies(q, sig, ph[sl.argmin()], smin, dt, 6000, 2000, 1500, 7); bl = g.reshape(8, -1).mean(1)
            print(f"{conv} two-variable rate, dt={dt}: {a*a/2:.4f} + {g.mean():.4f} +- {bl.std()/7**.5:.4f}", flush=True)
