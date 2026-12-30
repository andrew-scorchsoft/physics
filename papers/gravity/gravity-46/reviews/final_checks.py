#!/usr/bin/env python3
"""Final read of Gravity 46: explicit tests of the three late steps. Needs numpy, scipy, sympy. About a minute.
A. The lift used where I4 touches zero: symbolic identity, then a circle on the surface I4=0 of real two- and three-centre solutions.
B. Lemma 2 with (y,y)=0 but w, y independent, by direct integration for two centres.
C. Corollary 3 with horizons: random 5D solutions, and pairs just either side of a zero eigenvalue."""
import numpy as np, sympy as sp
from scipy.optimize import brentq, minimize
rng = np.random.default_rng(4646); np.seterr(all='ignore')
g = np.array([[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]])/2
T = lambda A, B: A.T @ g @ B
sy = lambda A, B: 2*(T(A, B)[0, 1] - T(A, B)[1, 0])
def Hat(G, h, X, p): return h + sum(Ga/np.linalg.norm(p - x) for Ga, x in zip(G, X))
def omega(G, X, p):
    w = np.zeros(3); n = len(G)
    for a in range(n):
        for b in range(a + 1, n):
            u, v = p - X[a], p - X[b]; ra, rb, R = map(np.linalg.norm, (u, v, X[a] - X[b]))
            w += sy(G[a], G[b])*np.cross(u, v)/(ra*rb*R*(ra + rb + R))
    return w
def matrix(G, h, X):
    n = len(G); M = np.zeros((2*n, 2*n))
    for a in range(n):
        Ha = h + sum(G[b]/np.linalg.norm(X[a] - X[b]) for b in range(n) if b != a)
        for b in range(n): M[2*a:2*a+2, 2*b:2*b+2] = 2*T(G[a], Ha) if a == b else -2*T(G[a], G[b])/np.linalg.norm(X[a] - X[b])
    return M
def bw(H):
    """V, Z_I V, m = mu V^2 from the usual five-dimensional formulas, multiplied through by V so V=0 is harmless."""
    V, K2, K1, L0, K0, L1, L2, M = H[0,0], -H[0,1], -H[1,0], -H[1,1], -H[2,0], -H[2,1], -H[3,0], -H[3,1]/2
    return V, np.array([K1*K2 + V*L0, K0*K2 + V*L1, K0*K1 + V*L2]), K0*K1*K2 + V*(K0*L0 + K1*L1 + K2*L2)/2 + M*V*V
def I4(H): return np.linalg.det(T(H, H))

# ---------- A
V, W, I, m, tau, s, x2, d = sp.symbols('V W I m tau s x2 delta', real=True)   # W = ZV, with m^2 = W^3 - I V^2
Z, mu = W/V, m/V**2
ds = -(tau + mu*s)**2/Z**2 + Z*(s**2/V + V*x2); ds = ds.subs(s, m*tau/(I + d)); ds = sp.expand(sp.together(ds)*W**2*(I + d)**2)
target = (-W*(tau**2*(I + 2*d)/(I + d)**2 - x2) - d**2*tau**2*V**2/(W**2*(I + d)**2))*W**2*(I + d)**2
print('A. lifted metric minus the printed formula:', sp.simplify(sp.expand(sp.simplify(ds - target).subs(m, sp.sqrt(W**3 - I*V**2)))))
def d6(q, P): return np.array([[q, -q*P[2]], [-q*P[1], q*P[1]*P[2]], [-q*P[0], q*P[0]*P[2]], [q*P[0]*P[1], -q*P[0]*P[1]*P[2]]])
def fluxed(n):
    """Collinear fluxed D6 solution: random charges and gaps for the first n-1 constraints, solved by least squares on the gaps."""
    from scipy.optimize import least_squares
    q = rng.choice([-1., 1, 2], n); q[0] += 1 - q.sum(); G = [d6(q[i], rng.normal(size=3)*2) for i in range(n)]
    if (q == 0).any(): return
    h = np.zeros((4, 2)); h[1, 1] = h[2, 1] = h[3, 0] = -1.                  # -L0, -L1, -L2 = -1
    h[3, 1] = 0.; tot = sum(G); h[3, 1] = -(sy(tot, h))/sy(tot, np.array([[0, 0], [0, 0], [0, 0], [0, 1.]]))
    pos = lambda t: np.array([[0, 0, z] for z in np.r_[0, np.cumsum(np.exp(t))]])
    def den(t):
        X = pos(t); return [sy(G[a], h + sum(G[b]/np.linalg.norm(X[a] - X[b]) for b in range(n) if b != a)) for a in range(n - 1)]
    r = least_squares(den, rng.normal(size=n - 1))
    return (G, h, pos(r.x)) if r.cost < 1e-22 and abs(r.x).max() < 4 else None
done = {2: 0, 3: 0}; worst = -9; naive = 0
for trial in range(6000):
    n = 2 + trial % 2
    if done[n] >= 15: continue
    s_ = fluxed(n)
    if s_ is None: continue
    G, h, X = s_
    if np.linalg.eigvalsh(matrix(G, h, X))[0] > -1e-6: continue
    for z in rng.uniform(X[0][2] - 1, X[-1][2] + 1, 6):
        f = lambda R: I4(Hat(G, h, X, np.array([R, 0, z]))); Rs = np.geomspace(1e-2, 20, 60); v = [f(R) for R in Rs]
        i = [k for k in range(59) if v[k]*v[k+1] < 0]
        if not i: continue
        R = brentq(f, Rs[i[-1]], Rs[i[-1]+1], xtol=1e-15); p = np.array([R, 0, z]); H = Hat(G, h, X, p); V_, ZV, m_ = bw(H); wp = omega(G, X, p)[1]
        if ZV.min() <= 0.01 or abs(wp)*R < 1e-3: continue
        # circle x = R(cos l, sin l), run so that omega.xdot > 0. There F = -omega.xdot, and tdot = F + eps = 0 closes t at once.
        eps = abs(wp)*R; w3 = ZV.prod()**(1/3); I_ = max(f(R), 0); de = eps**2/R**2; ta = np.sqrt(I_)*R + eps; psi = m_*ta/(I_ + de)
        Zs = w3/V_; mu_ = m_/V_**2; val = -(ta + mu_*psi)**2/Zs**2 + Zs*(psi**2/V_ + V_*R*R)
        worst = max(worst, val/(w3*R*R)); done[n] += 1; break
print('   closed timelike circles on I4=0 with every Z_I V>0: %d two-centre, %d three-centre; largest ds^2/(ZV R^2) = %.2e (all must be <0)' % (done[2], done[3], worst))

# ---------- B
def identity(nullw, seed):
    r_ = np.random.default_rng(seed); ip = lambda a, b: a @ g @ b
    # null w, null y, (w,y)=0, independent; or (w,w)>0 with y null and orthogonal
    P = np.array([[0, .5, .5, 0], [.5, 0, 0, -.5], [0, .5, -.5, 0], [.5, 0, 0, .5]])   # rows: basis, first two positive
    sg = np.array([P[i] @ g @ P[i] for i in range(4)]); assert (sg[:2] > 0).all() and (sg[2:] < 0).all()
    P = P/np.sqrt(abs(sg))[:, None]; al, be = r_.uniform(0, 6.28, 2)
    pos2 = lambda t: np.cos(t)*P[0] + np.sin(t)*P[1]; neg2 = lambda t: np.cos(t)*P[2] + np.sin(t)*P[3]
    n1, n2 = pos2(al) + neg2(be), pos2(al + np.pi/2) + neg2(be + np.pi/2)          # null, orthogonal
    w, y = (n1, .8*n2) if nullw else (n1*0 + pos2(al), .8*(pos2(al + np.pi/2) + neg2(be)))
    G1 = np.outer(w, [1., 0]); L = 1.
    for _ in range(4000):
        G2 = np.outer(pos2(r_.uniform(0, 6.28)), [1, 0]) + np.outer(pos2(r_.uniform(0, 6.28)), [0, 1]) + .3*np.outer(neg2(r_.uniform(0, 6.28)), r_.normal(size=2))
        if np.linalg.eigvalsh(T(G2, G2))[0] < .1: continue
        h = np.zeros((4, 2)); h[:, 1] = y - G2[:, 1]/L; h[:, 0] = r_.normal(size=4)
        e = np.zeros((4, 2)); base = sy(G1 + G2, np.c_[0*y, h[:, 1]]); grad = np.array([sy(G1 + G2, np.c_[np.eye(4)[i], 0*y]) for i in range(4)])
        h[:, 0] -= grad*(base + grad @ h[:, 0])/(grad @ grad)
        # H_+ must be invertible everywhere
        zs, rs = np.meshgrid(np.r_[-np.geomspace(.01, 100, 60), np.linspace(0, 1, 41), 1 + np.geomspace(.01, 100, 60)], np.geomspace(1e-4, 100, 80))
        r1, r2 = np.hypot(zs, rs), np.hypot(zs - 1, rs); H = h + G1/r1[..., None, None] + G2/r2[..., None, None]
        pl = np.array([P[0] @ g, P[1] @ g]); dt = np.linalg.det(np.einsum('ij,...jk->...ik', pl, H))*r1*r2**2/(1 + r2)**3
        if dt.min()*dt.max() > 0 and abs(dt).min() > .03*abs(dt).max(): break
    else: return None
    X = np.array([[0, 0, 0], [0, 0, L]]); G = [G1, G2]; M = matrix(G, h, X); Pn = np.array([-(P[2] @ g), -(P[3] @ g)])
    zz = r_.normal(size=(2, 2)); psi = np.array([G[a] @ zz[a] for a in (0, 1)])
    out = []
    for N in (60, 120):
        t, wt = np.polynomial.legendre.leggauss(N); eta, we = t, wt; u = (t + 1)/2; xi = 1 + 2*u/(1 - u); wx = wt/2*2/(1 - u)**2
        XI, ET = np.meshgrid(xi, eta, indexing='ij'); WW = np.outer(wx, we)*(L/2)**3*(XI**2 - ET**2)*2*np.pi
        r1, r2 = L/2*(XI + ET), L/2*(XI - ET); z = L/2*(1 + XI*ET); R = L/2*np.sqrt(np.maximum((XI**2 - 1)*(1 - ET**2), 0))
        dr = [np.stack([R/r1, z/r1], -1), np.stack([R/r2, (z - L)/r2], -1)]                 # (rho, z) gradients
        H = h + G1/r1[..., None, None] + G2/r2[..., None, None]; Ps = psi[0]/r1[..., None] + psi[1]/r2[..., None]
        dH = [-(G1/r1[..., None, None]**2*dr[0][..., k, None, None] + G2/r2[..., None, None]**2*dr[1][..., k, None, None]) for k in (0, 1)]
        dP = [-(psi[0]/r1[..., None]**2*dr[0][..., k, None] + psi[1]/r2[..., None]**2*dr[1][..., k, None]) for k in (0, 1)]
        Hp = np.einsum('ij,...jk->...ik', pl, H); ze = np.linalg.solve(Hp, (Ps @ pl.T)[..., None])[..., 0]
        dz = [np.linalg.solve(Hp, (dP[k] @ pl.T - np.einsum('ij,...jk,...k->...i', pl, dH[k], ze))[..., None])[..., 0] for k in (0, 1)]
        dchi = [np.einsum('...ij,...j->...i', dH[k], ze) + np.einsum('...ij,...j->...i', H, dz[k]) - dP[k] for k in (0, 1)]
        S = np.einsum('...ai,ab,...bj->...ij', H, g, H)
        kin = sum(np.einsum('...i,...ij,...j', dz[k], S, dz[k]) + np.sum((dchi[k] @ Pn.T)**2, -1) for k in (0, 1))
        # at (rho,0,z): (p-x1)x(p-x2) = L*rho*yhat*(+1): (rho,0,z)x(rho,0,z-L) -> y component z*rho-(z-L)*rho = L rho
        om = sy(G1, G2)*L*R/(r1*r2*L*(r1 + r2 + L)); cr = dz[0][..., 1]*dz[1][..., 0] - dz[0][..., 0]*dz[1][..., 1]   # y component of grad1 x grad2
        out.append(np.sum(WW*(kin - 2*om*cr)))
    lhs = 2*np.pi*zz.ravel() @ M @ zz.ravel(); yv = (h + G2/L)[:, 1]
    return lhs, out, ip(w, w), ip(yv, yv), np.linalg.matrix_rank(np.c_[w, yv], 1e-6), abs(M - M.T).max()
print('B. energy identity with (y,y)=0 and w, y independent')
for nw in (True, False):
    for sd in range(4):
        r = identity(nw, sd)
        if r: print('   (w,w)=%.2f (y,y)=%.0e rank %d | left %.9f right %.9f, rel. error %.0e (half the grid: %.0e, extrapolated: %.0e)' % (r[2], r[3], r[4], r[0], r[1][1], abs(r[1][1]/r[0] - 1), abs(r[1][0]/r[0] - 1), abs((4*r[1][1] - r[1][0])/3/r[0] - 1)))

# ---------- C
def rand5(n, scale=1.):
    """5D infinity, random centres: rank two with T>=0 (horizons) or fluxed D6; total D6 charge 1; Denef solved exactly for the constants
    and, for n=3, by adjusting one charge component of each remaining centre."""
    X = rng.normal(size=(n, 3)); G = []
    for a in range(n):
        if a == 0 or rng.random() < .6:
            while True:
                c = rng.normal(size=(4, 2)); c[0, 0] = rng.choice([-1, 0, 1, 1])
                if np.linalg.eigvalsh(T(c, c))[0] > .02: break
            G.append(c*1.)
        else: G.append(d6(rng.choice([-1., 1.]), rng.normal(size=3)))
    sh = 1 - sum(c[0, 0] for c in G); G[0] = G[0].copy(); G[0][0, 0] += sh
    l = np.exp(.5*rng.normal(size=3)); h = np.zeros((4, 2)); h[1, 1], h[2, 1], h[3, 0] = -l
    # solve the n-1 independent equations with the 2M entries: of h, and of rank-two centres only
    free = [('h', None)] + [('G', a) for a in range(n) if np.linalg.matrix_rank(G[a]) == 2]
    def res(t):
        h2 = h.copy(); G2 = [c.copy() for c in G]
        for (k, a), v in zip(free, t):
            if k == 'h': h2[3, 1] += v
            else: G2[a][3, 1] += v
        return np.array([sy(G2[a], h2 + sum(G2[b]/np.linalg.norm(X[a] - X[b]) for b in range(n) if b != a)) for a in range(n)]), G2, h2
    k = len(free); r0 = res(np.zeros(k))[0]; J = np.array([res(np.eye(k)[i])[0] - r0 for i in range(k)]).T
    t = np.linalg.lstsq(J, -r0, rcond=None)[0]
    for _ in range(4): q = res(t); J = np.array([(res(t + 1e-6*np.eye(k)[i])[0] - q[0])/1e-6 for i in range(k)]).T; t = t - np.linalg.lstsq(J, q[0], rcond=None)[0]
    q = res(t)
    if abs(q[0]).max() > 1e-9 or min(np.linalg.eigvalsh(T(c, c))[0] for c in q[1]) < -1e-12: return
    return q[1], q[2], X
def bad(G, h, X, p):
    """The smallest of normalised Z_I V and 1-|w|^2/I4: negative means one of Corollary 3's two conditions fails at p."""
    H = Hat(G, h, X, p); V_, ZV, _ = bw(H); sc = 1e-12 + (abs(H)**2).sum(); i4 = I4(H); w = omega(G, X, p)
    return min(ZV.min()/sc, (i4 - w @ w)/(sc**2 + 1e-12))
def irregular(G, h, X, more=False):
    c = np.concatenate([X + s*rng.normal(size=(60, len(X), 3)) for s in (.01, .1, .5, 2., 10, 50, 300)]).reshape(-1, 3); v = np.array([bad(G, h, X, p) for p in c])
    if v.min() < 0: return True
    if more:
        for i in np.argsort(v)[:12]:
            if minimize(lambda p: bad(G, h, X, p), c[i], method='Nelder-Mead', options=dict(maxiter=400, fatol=1e-16, xatol=1e-9)).fun < 0: return True
    return False
cnt = dict(pos=0, pos_bad=0, neg=0, neg_missed=0); near = []; close = -9
import time; t0 = time.time()
while time.time() - t0 < 15:
    s_ = rand5(rng.choice([1, 2, 3]))
    if s_ is None: continue
    ev = np.linalg.eigvalsh(matrix(*s_)); ev = ev/abs(ev).max()
    if ev[0] > -1e-11: cnt['pos'] += 1; cnt['pos_bad'] += irregular(*s_)
    else:
        if cnt['neg'] > 1.5*cnt['pos'] + 20: continue
        cnt['neg'] += 1; close = max(close, ev[0]); k = not irregular(*s_, more=True); cnt['neg_missed'] += k
        if k: near.append(ev[0])
print('C. 5D with horizons:', cnt, '| closest negative eigenvalue tested %.1e | least eigenvalues of missed cases' % close, np.round(near, 6))
