"""Referee's own test of PROOF-bubbles.md, written from the formulas of arXiv:1709.03985
(Abelian case, g -> infinity) without looking at the author's scripts.
Seed functions, M^i, omega_5 and I4 are typed in the paper's notation.
Run: python referee_check.py   (about a minute)"""
import numpy as np, mpmath as mp, time
rng = np.random.default_rng(20261230); T0 = time.time()

def geom(X):
    d = np.linalg.norm(X[:, None]-X[None], axis=2); return d
def flux(P): return P[None, :]-P[:, None]                 # Pi_ab = P_b - P_a
def Mfull(q, r, Pi, Pj, l):                              # n x n version, rows sum to zero
    R = r+np.eye(len(q)); a = np.outer(q, q)*(flux(Pi)*flux(Pj)/R-l); np.fill_diagonal(a, 0)
    return a-np.diag(a.sum(1))
def M(*a): return Mfull(*a)[1:, 1:]                      # the paper's (n-1)x(n-1) matrix
def solveP2(q, r, P0, P1, l):
    b = np.outer(q, q)*(l[0]*flux(P0)+l[1]*flux(P1)); B = b.sum(1)[1:]
    return np.concatenate([[0], np.linalg.solve(M(q, r, P0, P1, l[2]), B)])
def bubble_res(q, r, P, l):
    R = r+np.eye(len(q)); qq = np.outer(q, q)
    A = qq*flux(P[0])*flux(P[1])*flux(P[2])/R; C = qq*sum(l[i]*flux(P[i]) for i in range(3))
    return abs((A-C).sum(1)).max()/(abs(A).max()+abs(C).max())
def fields(q, X, P, l, p, one=1.0, lib=np):
    """paper's H, Phi, L, M -> Z_i H (three), I4.  p: (m,3)"""
    ir = 1/np.sqrt(((p[:, None]-X[None])**2).sum(2))
    k = P*q
    H = ir@q; Ph = [ir@k[i] for i in range(3)]
    L = [l[0]-ir@(k[1]*k[2]/q), l[1]-ir@(k[0]*k[2]/q), l[2]-ir@(k[0]*k[1]/q)]
    Mm = -0.5*sum(l[i]*k[i].sum() for i in range(3))+ir@(k[0]*k[1]*k[2]/(2*q*q))
    ZH = [L[0]*H+Ph[1]*Ph[2], L[1]*H+Ph[0]*Ph[2], L[2]*H+Ph[0]*Ph[1]]
    LP = sum(L[i]*Ph[i] for i in range(3)); 
    # I4 = Z0 Z1 Z2 H - w5^2 H^2 expanded (no division by H), paper eq. (CTC)
    I4 = (-Mm**2*H**2-LP**2/4-2*Mm*Ph[0]*Ph[1]*Ph[2]-Mm*H*LP+H*L[0]*L[1]*L[2]
          + L[0]*L[1]*Ph[0]*Ph[1]+L[0]*L[2]*Ph[0]*Ph[2]+L[1]*L[2]*Ph[1]*Ph[2])
    size = Mm**2*H**2+LP**2/4+abs(H*L[0]*L[1]*L[2])+abs(L[0]*L[1]*Ph[0]*Ph[1])+abs(L[0]*L[2]*Ph[0]*Ph[2])+abs(L[1]*L[2]*Ph[1]*Ph[2])
    return ZH, I4, size
def fields_mp(q, X, P, l, p, dps=60):
    with mp.workdps(dps):
        f = lambda v: mp.mpf(float(v)); n = len(q)
        ql = [f(v) for v in q]; Xl = [[f(v) for v in x] for x in X]; Pl = [[f(v) for v in P[i]] for i in range(2)]
        ll = [f(v) for v in l]; pp = [f(v) for v in p]
        dist = lambda a, b: mp.sqrt(sum((s-t)**2 for s, t in zip(a, b)))
        A = mp.zeros(n-1); B = mp.zeros(n-1, 1)            # re-solve the bubble equations in mp
        for a in range(1, n):
            for b in range(n):
                if b == a: continue
                al = ql[a]*ql[b]*((Pl[0][b]-Pl[0][a])*(Pl[1][b]-Pl[1][a])/dist(Xl[a], Xl[b])-ll[2])
                A[a-1, a-1] -= al
                if b: A[a-1, b-1] += al
                B[a-1] += ql[a]*ql[b]*(ll[0]*(Pl[0][b]-Pl[0][a])+ll[1]*(Pl[1][b]-Pl[1][a]))
        ev = min(mp.eigsy(A, eigvals_only=True))
        s = mp.lu_solve(A, B); P2 = [mp.mpf(0)]+[s[i] for i in range(n-1)]
        PP = Pl+[P2]; ir = [1/dist(pp, x) for x in Xl]
        S = lambda c: mp.fsum(c[a]*ir[a] for a in range(n))
        H = S(ql); k = [[ql[a]*PP[i][a] for a in range(n)] for i in range(3)]; Ph = [S(k[i]) for i in range(3)]
        L = [ll[i]-S([k[(i+1) % 3][a]*k[(i+2) % 3][a]/ql[a] for a in range(n)]) for i in range(3)]
        Mm = -sum(ll[i]*mp.fsum(k[i]) for i in range(3))/2+S([k[0][a]*k[1][a]*k[2][a]/(2*ql[a]**2) for a in range(n)])
        Z = [L[i]+Ph[(i+1) % 3]*Ph[(i+2) % 3]/H for i in range(3)]
        w5 = Mm+sum(L[i]*Ph[i] for i in range(3))/(2*H)+Ph[0]*Ph[1]*Ph[2]/H**2
        I4 = Z[0]*Z[1]*Z[2]*H-w5**2*H**2
        return ev, [Z[i]*H for i in range(3)], I4, I4/(ll[0]*ll[1]*Z[2]*H)
def omega2(q, X, r, P, l, p):
    """|breve omega|^2 from string-free pair pieces; normalisation checked by a numerical curl."""
    n = len(q); w = np.zeros_like(p)
    for a in range(n):
        for b in range(a+1, n):
            c = q[a]*q[b]*(P[0][b]-P[0][a])*(P[1][b]-P[1][a])*(P[2][b]-P[2][a])
            u = (X[a]-X[b])/r[a, b]; d = p-X[b]; z = d@u; perp = d-z[:, None]*u; rho2 = (perp**2).sum(1)+1e-300
            ra = np.linalg.norm(p-X[a], axis=1); rb = np.linalg.norm(d, axis=1)
            f = (rho2+(z-r[a, b]+ra)*(z-rb))/(r[a, b]*ra*rb)
            w += (KAP*c*f/rho2)[:, None]*np.cross(u, perp)
    return w
KAP = -0.5
def charges(n):
    while True:
        q = rng.choice([-3, -2, -1, 1, 2, 3], n).astype(float); q[0] = 1-q[1:].sum()
        if q[0] != 0 and abs(q[0]) <= 6 and (q < 0).any(): return q
def lam(q, r, P0, P1, l):
    e = np.linalg.eigvalsh(M(q, r, P0, P1, l[2])); return e[0]/max(abs(e[0]), abs(e[-1]))
def make(n, steps=3000):
    """climb to a positive definite M^2 from a random start, mixed-sign charges"""
    q = charges(n); X = rng.normal(size=(n, 3))*np.array([1, 1, rng.choice([0, 1])]); r = geom(X)
    l = np.exp(rng.normal(size=3)*.7); l /= np.prod(l)**(1/3)
    P0, P1 = rng.normal(size=(2, n))*np.exp(rng.normal()); s = .5; best = lam(q, r, P0, P1, l)
    for _ in range(steps):
        a, b = P0.copy(), P1.copy(); i = rng.integers(n)
        a[i] += rng.normal()*s*np.exp(rng.normal()*2-1); b[i] += rng.normal()*s*np.exp(rng.normal()*2-1)
        v = lam(q, r, a, b, l)
        if v > best: P0, P1, best = a, b, v
        if best > 1e-4*rng.random(): break
    return (q, X, r, l, P0, P1) if best > 0 else None
def points(X, m=400):
    n = len(X); i = rng.integers(n, size=m); s = 10**rng.uniform(-5, 2.5, m)
    v = rng.normal(size=(m, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    a, b = X[rng.integers(n, size=m)], X[rng.integers(n, size=m)]
    return np.concatenate([X[i]+v*s[:, None], a+(b-a)*rng.uniform(-.5, 1.5, m)[:, None]+1e-3*v])
def refine(fun, p, it=60):
    s = .3; f = fun(p[None])[0]
    for _ in range(it):
        c = p+rng.normal(size=(24, 3))*s*np.exp(rng.normal(size=(24, 1))); g = fun(c); j = np.argmin(g)
        if g[j] < f: p, f = c[j], g[j]
        else: s *= .75
    return p, f

# 0. curl check of omega normalisation and pair formula
def curlcheck():
    c = make(3); q, X, r, l, P0, P1 = c; P = np.array([P0, P1, solveP2(q, r, P0, P1, l)]); p = rng.normal(size=3)*1.5; h = 1e-4
    E = np.eye(3)*h; J = np.array([(omega2(q, X, r, P, l, (p+e)[None])-omega2(q, X, r, P, l, (p-e)[None]))[0]/(2*h) for e in E])
    curl = np.array([J[1, 2]-J[2, 1], J[2, 0]-J[0, 2], J[0, 1]-J[1, 0]])
    def seeds(p):
        ir = 1/np.linalg.norm(p-X, axis=1); k = P*q
        H = ir@q; Ph = np.array([ir@k[i] for i in range(3)]); L = np.array([l[i]-ir@(k[(i+1) % 3]*k[(i+2) % 3]/q) for i in range(3)])
        return H, Ph, L, -.5*(l*k.sum(1)).sum()+ir@(k[0]*k[1]*k[2]/(2*q*q))
    g = [(np.array(u, dtype=object)-np.array(v, dtype=object))/(2*h) for u, v in ((seeds(p+e), seeds(p-e)) for e in E)]
    H, Ph, L, Mm = seeds(p); rhs = np.array([H*G[3]-Mm*G[0]+.5*(Ph@G[2]-L@G[1]) for G in g]); return curl, rhs
for _ in range(20):
    try: cu, rh = curlcheck(); break
    except TypeError: pass
print("curl omega vs RHS (must agree):", cu, rh)

# 1. positive M^2, 2..8 centres: look for a violation
stat = {}; sols = []
for n in [2, 3, 4, 5, 6, 7, 8]:
    N = bad = 0; wr = np.inf; res = 0; m01 = 0; wom = 0; wev = np.inf; t = time.time()
    while time.time()-t < 3:
        c = make(n)
        if c is None: continue
        q, X, r, l, P0, P1 = c; P2 = solveP2(q, r, P0, P1, l); P = np.array([P0, P1, P2]); N += 1
        res = max(res, bubble_res(q, r, P, l))
        m01 += min(lam(q, r, P1, P2, [0, 0, l[0]]), lam(q, r, P0, P2, [0, 0, l[1]])) <= 0
        def ratio(p):
            Z, I, s = fields(q, X, P, l, p); return np.where(s*1e-13 > abs(I), 9e9, I/abs(l[0]*l[1]*Z[2]))
        def neg(p): Z, I, s = fields(q, X, P, l, p); return np.min(Z, axis=0)
        p = points(X); f = ratio(p); p0, f0 = refine(ratio, p[np.argmin(f)])
        bad += (neg(p) <= 0).any() or f0 <= 0
        if f0 < wr: wr = f0; keep = (c, p0)
        Z, I, s = fields(q, X, P, l, p); w = (omega2(q, X, r, P, l, p)**2).sum(1); g = np.where(s*1e-10 >= abs(I), 0, w/np.where(I == 0, 1, I)); wom = max(wom, g.max())
        sols.append((c, p0))
    c, p0 = keep; ev, Z, I, R = fields_mp(c[0], c[1], np.array([c[4], c[5]]), c[3], p0)
    print(f"n={n}: {N} solutions M2>0, violations {bad}, min I4/(l0 l1 Z2H)={wr:.8f} (mp: {mp.nstr(R,12)}, min eig {mp.nstr(ev,3)}, min ZH {mp.nstr(min(Z),3)}), "
          f"M0 or M1 not >0: {m01}, bubble residual {res:.0e}, max |w|^2/I4 {wom:.3f}")

# 2. adversarial: walk the parameters (staying M2>0) to push the ratio, and |omega|^2/I4, as far as possible
def worst(c, mode, m=150, p=None):
    q, X, r, l, P0, P1 = c; P = np.array([P0, P1, solveP2(q, r, P0, P1, l)])
    pts = points(X, m); pts = pts if p is None else np.concatenate([pts, p[None], p+rng.normal(size=(40, 3))*10**rng.uniform(-3, 0, (40, 1))])
    Z, I, s = fields(q, X, P, l, pts); ok = s*1e-11 < abs(I)
    v = I/abs(l[0]*l[1]*Z[2]) if mode == 0 else -(omega2(q, X, r, P, l, pts)**2).sum(1)/np.where(I == 0, 1, I)
    v = np.where(ok, v, 9e9); j = np.argmin(v); return v[j], pts[j]
for mode, name in ((0, "min I4/(l0 l1 Z2H)"), (1, "max |omega|^2/I4")):
    top = 9e9; t = time.time(); runs = 0
    while time.time()-t < 8:
        c = sols[rng.integers(len(sols))][0]; f, p = worst(c, mode); runs += 1
        for _ in range(250):
            q, X, r, l, P0, P1 = c; s = 10**rng.uniform(-3, 0); n = len(q)
            X2 = X+rng.normal(size=X.shape)*s*(rng.random((n, 1)) < .4); l2 = l*np.exp(rng.normal(size=3)*s)
            d = (q, X2, geom(X2), l2, P0+rng.normal(size=n)*s*(rng.random(n) < .4), P1+rng.normal(size=n)*s*(rng.random(n) < .4))
            if min(d[2][np.triu_indices(n, 1)]) < 1e-3 or lam(d[0], d[2], d[4], d[5], d[3]) < 1e-7: continue
            g, pg = worst(d, mode, p=p)
            if g < f: c, f, p = d, g, pg
        if f < top: top = f; kc, kp = c, p
    ev, Z, I, R = fields_mp(kc[0], kc[1], np.array([kc[4], kc[5]]), kc[3], kp)
    print(f"adversarial {name}: {abs(top):.8f} after {runs} walks; n={len(kc[0])}, q={kc[0]}, mp ratio {mp.nstr(R,12)}, min eig {mp.nstr(ev,3)}, min ZH {mp.nstr(min(Z),3)}")

# 3. counterexample to the general theorem as worded: n=1, h=-l0 x0-l1 x1, P=0 (N=0, S_h=l0 l1>0)
qv, rv, l0, l1 = 2., .7, 1.3, .4; A = lambda x2: qv*x2/rv
S = [(-l0)*(-l1)-A(x)*0 for x in (0., 1., -1.)]; S2 = S[0]; S0 = (S[1]+S[2])/2-S2; S1 = (S[1]-S[2])/4
print("degenerate case: S =", S, " I4 =", S0*S2-S1**2)

# 5. referee's own route: S - S_h = sum_ab N_ab t_a t_b G_ab, G_ab = (r_a+r_b-r_ab)/(2 r_a r_b); G strictly positive
w5 = 0; gmin = 9
for c, _ in sols[::10]:
    q, X, r, l, P0, P1 = c; P2 = solveP2(q, r, P0, P1, l); P = np.array([P0, P1, P2]); p = rng.normal(size=3)*2; x2 = rng.normal()*3
    ra = np.linalg.norm(p-X, axis=1); G = (ra[:, None]+ra[None]-r)/(2*np.outer(ra, ra)); N_ = Mfull(q, r, P0, P1, l[2])+l[2]*np.outer(q, q)
    t = x2-P2; lhs = t@(N_*G)@t+l[0]*l[1]
    Ph, L = P*q@(1/ra), [l[i]-(q*P[(i+1) % 3]*P[(i+2) % 3])@(1/ra) for i in range(3)]
    V = q@(1/ra); D = -L[2]*x2+l@(P@q)-(q*P0*P1*P2)@(1/ra)
    S_ = (Ph[1]*x2+L[0])*(Ph[0]*x2+L[1])-(V*x2-Ph[2])*D
    sc = abs(Ph[1]*Ph[0])*x2**2+abs(L[0]*L[1])+abs(V*x2*D)+abs(Ph[2]*D)
    w5 = max(w5, abs(lhs-S_)/sc); gmin = min(gmin, np.linalg.eigvalsh(G*np.sqrt(np.outer(ra, ra)))[0])
print(f"Schur-product form of the identity: worst relative error {w5:.0e}; smallest eigenvalue of scaled G {gmin:.1e} (>0)")

# 6. walls: can M2 be singular, positive semidefinite, and still admit a solution (v.B = 0)?  n = 3 to 5
def wall(q, r, P0, P1, l, psd):
    """rescale P1 so that M2 is singular; return cosine between null vector and B, or None"""
    A = M(q, r, P0, P1, 0.); Lm = M(q, r, P0, P1, l[2])-A
    e = np.linalg.eigvals(-np.linalg.solve(A, Lm)); e = e[abs(e.imag) < 1e-9].real
    for s in e:
        ev, U = np.linalg.eigh(A*s+Lm); k = np.argmin(abs(ev)); rest = np.delete(ev, k)
        if (rest.min() > 0) if psd else (rest.min() < 0 < rest.max() or rest.max() < 0):
            B = (np.outer(q, q)*(l[0]*flux(P0)+l[1]*flux(s*P1))).sum(1)[1:]; return abs(U[:, k]@B)/np.linalg.norm(B)
for psd in (True, False):
    best = 9; t = time.time()
    while time.time()-t < 5:
        n = rng.integers(3, 6); q = charges(n); X = rng.normal(size=(n, 3)); r = geom(X); l = np.ones(3); P0, P1 = rng.normal(size=(2, n))
        f = wall(q, r, P0, P1, l, psd)
        if f is None: continue
        s = .5
        for _ in range(200):
            a, b = P0+rng.normal(size=n)*s, P1+rng.normal(size=n)*s; g = wall(q, r, a, b, l, psd)
            if g is not None and g < f: P0, P1, f = a, b, g
            else: s *= .96
        best = min(best, f)
    print(f"wall, M2 {'positive semidefinite' if psd else 'not semidefinite'}: smallest |cos(null vector, B)| = {best:.1e}")

# 4. control: indefinite M2 must be able to give negative I4 or Z_iH
N = hit = 0
for _ in range(1500):
    n = rng.integers(2, 7); q = charges(n); X = rng.normal(size=(n, 3)); r = geom(X); l = np.ones(3); P0, P1 = rng.normal(size=(2, n))*2
    if lam(q, r, P0, P1, l) > 0: continue
    P = np.array([P0, P1, solveP2(q, r, P0, P1, l)]); Z, I, s = fields(q, X, P, l, points(X)); N += 1; hit += (np.min(Z, axis=0) < 0).any()
print(f"control: {hit} of {N} indefinite-M2 solutions show Z_iH<0 at a sampled point; time {time.time()-T0:.0f}s")
