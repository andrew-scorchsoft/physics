"""The left-right potential with a bidoublet and two triplets, copied from eq. (LRV-4) of arXiv:1907.07153v2,
the published stability list from the same paper, and two ways to look for a direction with V4 < 0.
Couplings are a dict. Anything left out is zero."""
import numpy as np
from math import sqrt
from scipy.optimize import minimize

NAMES = 'l1 l2 l3 l4 r1 r2 r3 r4 a1 a2 a3 b1 b2 b3'.split()
def full(c): return {n: c.get(n, 0) for n in NAMES}

def fields(v):
    """v has shape (n, 20). Returns the bidoublet and the two traceless triplets as complex 2x2 matrices."""
    z = v[:, :10] + 1j*v[:, 10:]
    P = z[:, :4].reshape(-1, 2, 2)
    def tri(w): return np.stack([w[:, 0], w[:, 1], w[:, 2], -w[:, 0]], 1).reshape(-1, 2, 2)
    return P, tri(z[:, 4:7]), tri(z[:, 7:10])

def V4(c, P, L, R):
    """Quartic part from explicit matrices."""
    c = full(c); s2 = np.array([[0, -1j], [1j, 0]]); dag = lambda M: np.conj(np.swapaxes(M, -1, -2))
    tr = lambda *Ms: np.trace(np.linalg.multi_dot(Ms) if Ms[0].ndim == 2 else _chain(Ms), axis1=-2, axis2=-1)
    Q = s2 @ np.conj(P) @ s2; Pd, Qd, Ld, Rd = dag(P), dag(Q), dag(L), dag(R)
    x, A, B = tr(Pd, P).real, tr(L, Ld).real, tr(R, Rd).real
    z = tr(Q, Pd); zl, zr = tr(L, L), tr(R, R)
    v = c['l1']*x**2 + 2*c['l2']*(z**2).real + c['l3']*abs(z)**2 + 2*c['l4']*x*z.real
    v = v + c['r1']*(A**2 + B**2) + c['r2']*(abs(zl)**2 + abs(zr)**2) + c['r3']*A*B + 2*c['r4']*(zl*np.conj(zr)).real
    v = v + c['a1']*x*(A + B) + c['a3']*(tr(P, Pd, L, Ld) + tr(Pd, P, R, Rd)).real + 2*c['a2']*z.real*(A + B)
    if c['b1'] or c['b2'] or c['b3']:
        v = v + 2*(c['b1']*tr(P, R, Pd, Ld) + c['b2']*tr(Q, R, Pd, Ld) + c['b3']*tr(P, R, Qd, Ld)).real
    return v
def _chain(Ms):
    out = Ms[0]
    for M in Ms[1:]: out = out @ M
    return out

def lowest(c, starts=60, seed=0, stop_below=None):
    """Lowest V4/|field|^4 over all 20 real components, by many local searches. Returns (value, field vector)."""
    rng = np.random.default_rng(seed); h = 1e-4; I = np.eye(20)*h
    def f(v): return V4(c, *fields(v))/np.sum(v*v, 1)**2
    def fg(w):
        n = np.linalg.norm(w); w = w/n
        e = f(np.concatenate([w[None], w + I, w - I])); return e[0], (e[1:21] - e[21:])/(2*h)/n
    pool = rng.normal(size=(4000, 20))
    # rescale the three multiplets at random, so that lopsided directions are tried too
    ix = np.array([0, 0, 0, 0, 1, 1, 1, 2, 2, 2]*2); pool = pool*np.exp(1.0*rng.normal(size=(4000, 3)))[:, ix]
    order = np.argsort(f(pool)); picks = np.concatenate([order[:starts//2], rng.choice(4000, starts - starts//2)])
    best, arg = np.inf, None
    for k in picks:
        r = minimize(fg, pool[k]/np.linalg.norm(pool[k]), jac=True, method='L-BFGS-B', options=dict(maxiter=400))
        if r.fun < best: best, arg = r.fun, r.x/np.linalg.norm(r.x)
        if stop_below is not None and best < stop_below: break
    return best, arg

def reduced(c, n=9, full_scan=True):
    """Second method, for alpha2 = beta = 0 only: scan the shape variables of T18-25 on a grid, and treat the sizes
    x, A, B exactly with the copositivity test for 3x3 matrices. Returns the lowest margin found (negative: unstable)."""
    c = full(c); assert not (c['a2'] or c['b1'] or c['b2'] or c['b3'])
    xi = np.linspace(0, 1, n)[:, None, None]; s = np.linspace(0, 1, n)
    s1, s2_ = s[None, :, None], s[None, None, :]
    # lowest bidoublet part over the phase, exactly
    lo = c['l1'] + (c['l3'] + 2*c['l2'])*xi**2 - 2*abs(c['l4'])*xi
    if c['l2'] > 0:
        inside = 4*c['l2']*xi >= abs(c['l4'])
        lo = np.where(inside, c['l1'] + (c['l3'] - 2*c['l2'])*xi**2 - c['l4']**2/(4*c['l2']), lo)
    u = np.sqrt(1 - xi**2); p, q = np.sqrt(1 - s1**2), np.sqrt(1 - s2_**2); D = abs(c['a3'])/2; m = c['a1'] + c['a3']/2
    a, b, d = np.broadcast_arrays(lo, c['r1'] + c['r2']*p**2, c['r1'] + c['r2']*q**2)
    ab, ad, bd = np.broadcast_arrays((m - D*u*s1)/2, (m - D*u*s2_)/2, (c['r3'] - 2*abs(c['r4'])*p*q)/2)
    if min(a.min(), b.min(), d.min()) <= 0: return min(a.min(), b.min(), d.min())
    A1, A2, A3 = ab + np.sqrt(a*b), ad + np.sqrt(a*d), bd + np.sqrt(b*d)
    t = np.minimum(np.minimum(A1, A2), A3)
    last = np.sqrt(a*b*d) + ab*np.sqrt(d) + ad*np.sqrt(b) + bd*np.sqrt(a) + np.sqrt(2*np.maximum(A1, 0)*np.maximum(A2, 0)*np.maximum(A3, 0))
    return np.where(t < 0, t, last).min()

def published_list(c):
    """The boxed list 'Analytic Conditions for Vacuum Stability in LRSM' of 1907.07153v2. It assumes alpha2 = beta = 0."""
    c = full(c); l1, l2, l3, l4, r1, r2, r3, r4, a1, a3 = [c[k] for k in 'l1 l2 l3 l4 r1 r2 r3 r4 a1 a3'.split()]
    L = abs(l4); f2, f4 = 2*l2 + l3 > L, abs(4*l2) > L
    F3 = l1 + l3 + 2*(l2 - L); F2 = l1 - l4**2/(2*l2 + l3) if f2 else None; F4 = l1 + l3 - 2*l2 - l4**2/(4*l2) if f4 else None
    G = [r1, r1 + r2, (r3 + 2*r1)/4, (r3 - 2*abs(r4) + 2*(r1 + r2))/4]
    if min([l1, F3] + G + [x for x in (F2, F4) if x is not None]) <= 0: return False
    t = []
    for g0, g1 in ((G[0], G[1]), (G[2], G[3])):
        t += [a1 + 2*sqrt(l1*g0), a1 + a3 + 2*sqrt(l1*g0), a1 + a3/2 + 2*sqrt(l1*g1)]
        if f2:
            q = sqrt(1 - l4**2/(2*l2 + l3)**2)
            t += [a1 + a3/2*(1 + e*q) + 2*sqrt(F2*g0) for e in (1, -1)] + [a1 + a3/2 + 2*sqrt(F2*g1)]
    if f4: t.append(a1 + a3/2 + 2*sqrt(F4*min(G)))
    t.append(a1 + a3/2 + 2*sqrt(F3*min(G)))
    return min(t) > 0

PLANTED = {
 'T18-25 gap 1 (compromise bidoublet angle)': dict(l1=1, l3=-24/25, r1=1, r2=1/10, r3=3, a1=-97/50, a3=31/10),
 'T18-25 gap 2 (unequal triplets)': dict(l1=34/5, r1=1, r2=-19/20, r3=1/4, a1=-7/2, a3=5),
}
