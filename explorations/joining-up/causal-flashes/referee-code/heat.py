"""Referee's code. Shares nothing with ../scripts.  Real compactly supported bumps (not Gaussians).
m_2 = 3, m_1 = 1, d = d0/gamma^4. The flash that sees a pusher particle at rest with boost G has rapidity eta, G = cosh(eta).
Part 1: is the heat caused by, and the damage done to, a SLOW particle finite when summed over flashes at all speeds?"""
import numpy as np
bump = lambda u: np.where(abs(u) < 1, np.exp(1 - 1/np.maximum(1 - u*u, 1e-300)), 0.)
s = (np.arange(4000) + .5)/4000
def ghat(w, k, R, tau):
    o = np.zeros_like(w)
    for i in range(0, len(w), 500):
        ww, q = w[i:i+500, None], k[i:i+500, None]
        o[i:i+500] = 2*np.sum(bump(s)*np.cos(ww*tau*s), 1)*tau/4000*4*np.pi*np.sum(bump(s)*(R*s)**2*np.sinc(q*R*s/np.pi), 1)*R/4000
    return o
m2, d0, deta = 3., .3, .0025; eta = (np.arange(3200) + .5)*deta; G, sh = np.cosh(eta), np.sinh(eta); mu = 4*np.pi*sh**2*deta
print("1. Pusher particle at rest. Integrals over all flash frames u of |g(u^-1 k)|^2 times a weight (scaled to weight 1)")
for R in (.25, .5, 1., 2.):
    f = ghat(m2*G, m2*sh, R, R)**2; tot = np.sum(mu*f)
    row = [np.sum(mu*f*G**p)/tot for p in (4, 5)]
    cum = np.cumsum(mu*f*G**5); cut = G[np.searchsorted(cum, .99*cum[-1])]
    late = cum[-1]/cum[np.searchsorted(G, 200.)] - 1
    print(f"   bump size {R:4}: 'heat' weight gamma^4: {row[0]:.3g};  heat in energy, gamma^5: {row[1]:.3g};  99% of it from gamma < {cut:.1f};  rest from gamma > 200: {late:.0e}")
print("   So |heat| = lambda |g|^2 x (these)/d0. Finite, as bumps' transforms beat every power.")
print("2. The other part of the heat: the left-over b, only known through its norm <= d.")
print("   packet with bounded momentum density: sum over frames of d^2/d =", round(np.sum(mu*d0/G**4), 4), " and in energy", round(np.sum(mu*G*d0/G**4), 4))
print("   one exact momentum: |b(u^-1 k)|^2/d is NOT bounded by the norm. A left-over with a spike of width w at the wrong momentum:")
for w in (.1, .01, .001): print(f"      norm^2 = d^2, spike width {w}: value there {1/(4*np.pi*w**3/3):.1e} d^2")
print("3. Is a sum over VELOCITIES unchanged by boosts when g isn't round? (Theorem 1, item 4)")
def frames(n=3_000_000, seed=2, top=4.5):
    r = np.random.default_rng(seed); e = r.uniform(0, top, n); c = r.uniform(-1, 1, n); p = r.uniform(0, 2*np.pi, n); q = np.sqrt(1 - c*c)
    return np.sinh(e)**2*4*np.pi*top, np.cosh(e), np.sinh(e)*np.array([q*np.cos(p), q*np.sin(p), c])
def seen(U0, U, k):                                         # canonical boost u^-1 applied to k
    kv = np.array(k[1:])[:, None]; dot = (U*kv).sum(0); return U0*k[0] - dot, kv + U*(dot/(1 + U0) - k[0])
wt, U0, U = frames()
def F(k0, kv, A): return np.exp(-(k0 - 3)**2/2 - A[0]*kv[0]**2 - A[1]*kv[1]**2 - A[2]*kv[2]**2)
def pulls(A, A1, P, p, pp):
    out = []
    for e, ax in ((0, None), (1.2, 'x'), (1.2, 'z')):
        def B(v):
            v = np.array(v, float)
            if ax is None: return v
            i = {'x': 1, 'z': 3}[ax]; c, h = np.cosh(e), np.sinh(e); o = v.copy(); o[0], o[i] = c*v[0] + h*v[i], h*v[0] + c*v[i]; return o
        f = wt*F(*seen(U0, U, B(P)), A)*F(*[z if j else z + 1.5 for j, z in enumerate(seen(U0, U, B(p)))], A1)*F(*[z if j else z + 1.5 for j, z in enumerate(seen(U0, U, B(pp)))], A1)
        out.append((f.mean(), f.std()/len(f)**.5))
    return out
q = np.sqrt(9/4 - 1); P, p, pp = (3, 0, 0, 0), (1.5, 0, 0, q), (1.5, 0, 0, -q)
for nm, A, A1 in (("round", (.3, .3, .3), (.2, .2, .2)), ("not round", (.05, .3, 1.), (.02, .2, 1.))):
    print(f"   {nm:10s}: at rest, boosted along x, along z:", "  ".join(f"{x[0]:.4f} +- {x[1]:.4f}" for x in pulls(A, A1, P, p, pp)))
