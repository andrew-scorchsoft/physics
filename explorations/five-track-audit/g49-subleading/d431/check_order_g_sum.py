"""Full order-g_B sum for the charge-one tau F+^4 amplitude (ORDER-G-SUM.md).  Run: python -B check_order_g_sum.py (numpy; seconds)
[num] exact Grassmann integration at random complex momenta and spinors; [ward] fixed by an identity, not fitted;
[arg] sectors set to zero by hand arguments in the note are NOT tested here unless stated.
Conventions: Euclidean SO(10), legs e^{ikx}, dA_M = eps.G_M.psi, dpsi = (1/2)F.G eps, D3 goldstino shift dpsi = 2 zeta."""
import numpy as np
rng = np.random.default_rng(431)
c = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
# ---------- gamma matrices ----------
s0, sx, sy, sz = np.eye(2), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)
def kr(*a):
    r = np.eye(1)
    for x in a: r = np.kron(r, x)
    return r
G = [kr(*([sz]*i + [s] + [s0]*(4-i))) for i in range(5) for s in (sx, sy)]     # 0..3 along the D3, 4..9 transverse
G11 = np.eye(32, dtype=complex)
for g in G: G11 = G11 @ g
G11 = (-1j)**5 * G11
def findC():
    for sel in (0, 1):
        C = np.eye(32, dtype=complex)
        for i in range(5): C = C @ G[2*i+sel]
        for t in (1, -1):
            if all(np.allclose(C@g, t*g.T@C) for g in G) and np.allclose(C@G[0], (C@G[0]).T): return C
C = findC(); CG = [C@g for g in G]
chir, d4 = np.diag(G11).real > 0, np.diag(G[0]@G[1]@G[2]@G[3]).real
U = np.where(chir & (d4 > 0))[0]; D = np.where(chir & (d4 < 0))[0]              # undotted, dotted
# ---------- Grassmann algebra: bits 0-7 theta, bits 8-11 kappa^A ----------
N = 4096; pop = np.array([bin(i).count('1') for i in range(N)])
pre = np.arange(N) >> 1
for s in (1, 2, 4, 8): pre = pre ^ (pre >> s)                                  # parity prefix: sign = (-1)^|pre(m)&n|
def gm(a, b):
    r = np.zeros(N, complex); n = np.nonzero(b)[0]
    for m in np.nonzero(a)[0]:
        k = n[(n & m) == 0]; np.add.at(r, m | k, (1 - 2*(pop[pre[m] & k] & 1)) * a[m] * b[k])
    return r
def bil(x, M, y):
    r = np.zeros(N, complex); My = M @ y
    for i in np.nonzero(np.abs(x).sum(1))[0]: r += gm(x[i], My[i])
    return r
th = np.zeros((32, N), complex)
for j, i in enumerate(U): th[i, 1 << j] = 1
fG = lambda f: .5*sum(f[a, b]*G[a]@G[b] for a in range(4) for b in range(4) if a != b)
sl = lambda p, r: sum(p[m]*G[m] for m in r)
sig = [sx, sy, sz, 1j*np.eye(2)]
def vec(l, lt): K = np.outer(l, lt); return np.array([np.trace(K@s)/2 if i < 3 else np.trace(K)/2j for i, s in enumerate(sig)])
an = lambda a, b: a[0]*b[1] - a[1]*b[0]
wed = lambda a, b: np.outer(a, b) - np.outer(b, a)
flux = lambda l: wed(vec(l, [1, 0]), vec(l, [0, 1]))                           # undotted null F = l l
fluxd = lambda t: wed(vec([1, 0], t), vec([0, 1], t))                          # dotted  null F = t t
X_ = fG(flux(c(2))); assert np.linalg.norm(X_[np.ix_(D, D)]) < 1e-12 < np.linalg.norm(X_[np.ix_(U, U)])
# ---------- descendants of an F+ photon under exp(theta Q+) ----------
def chain(k, f):
    psi = fG(f) @ th
    X = np.zeros((10, N), complex)
    for I in range(4, 10): X[I] = .5*bil(th, CG[I], psi)
    L = np.zeros((32, N), complex)
    for I in range(4, 10):
        M = 1j/3 * sl(k, range(4)) @ G[I] @ th
        for s in np.nonzero(np.abs(M).sum(1))[0]: L[s] += gm(X[I], M[s])
    A = np.array([.25*bil(th, CG[m], L) for m in range(4)])
    f4 = 1j*(np.einsum('a,bn->abn', k, A) - np.einsum('b,an->abn', k, A))
    return X, L, f4
def nullperp(s2): v, u = c(6), c(6); a, b, d = u@u, 2*u@v, v@v - s2; return v + (-b + np.sqrt(b*b - 4*a*d))/(2*a)*u
def threeform(z, p):                                                           # b_{Mn} = z.G_{MnP}.z p^P
    b = np.zeros((10, 4, N), complex)
    for M in range(10):
        for n in range(4):
            if M != n: b[M, n] = bil(z, C@G[M]@G[n]@sum(p[P]*G[P] for P in range(10) if P not in (M, n)), z)
    return b
perp = lambda p, X: sum(p[I]*X[I] for I in range(4, 10))
dot = lambda a, b: sum(gm(a[I], b[I]) for I in range(4, 10))

# ===== 1. [ward] strength of the NSNS two-form in (1/2)(zeta Q-)^2 tau, B = N_B (dtau/y) zeta.G_MNP.zeta p^P =====
# Q' of the fluxed D3 with <theta l1>=0 leaves an F+ leg l1 inert, so  y leg.B = (1/2) dtau (p.Phi_s) F.leg .
nb = []
for _ in range(3):
    l1, t1, e = c(3, 2); k1 = vec(l1, t1); p = np.concatenate([-k1, nullperp(0)]); fs, leg = flux(e), flux(l1)
    t = fG(leg) @ th; ps = fG(fs) @ t
    P = sum(p[I]*.5*bil(t, CG[I], ps) for I in range(4, 10))
    lhs = np.einsum('ab,abn->n', leg, threeform(-.5*ps, p)[:4]); rhs = .5*P*np.sum(fs*leg)
    i = np.argmax(abs(lhs)); nb.append(rhs[i]/lhs[i]); assert np.allclose(rhs, nb[-1]*lhs)
assert np.allclose(nb, .25); NB = .25
# independent: type IIB gravitino rule, string frame, dtaubar=0.  psi_N = (1/2)G_N^P d_P(sigma) + (1/8)e^phi F1slash G_N(i s2);
# sigma=-dy/4y, dy=dtau/2i, F1=dtau/2: both give (i/16)G_N^P, sum (i/8); B=(1/2)*2*(i/8)*(i)*2 G_MNP -> |N_B|=1/4
assert np.isclose(abs(.5*2*(1j/16 + 1j/16)*1j*2), NB)
print('[ward] N_B =', np.round(nb[0].real, 12), ' (gravitino rule gives the same size)')

# ===== 2. [num] W coupling: exponent pi y |f-|^2, from SWY (3.7),(3.13),(A.35); and from the D(-1)-D3 phase =====
gs = 16*np.pi**2.5                                                             # SWY (A.35): g_s = 16 pi^(5/2) a'^2 / y
swy = .5*(2**-1.5*np.pi**-.75)**2*gs*(2*np.pi)**3                              # coefficient of |F_can|^2
phase = np.pi*(2*np.pi)**2*(2*np.pi)                                           # pi y f^2, f=2 pi a' sqrt(2 pi/y) F_can
assert np.isclose(swy, phase); print('[num] W coupling: SWY', round(swy, 6), '= pi y f^2', round(phase, 6))

# ===== 3. [num] all sectors.  Unit: N' (2 pi i dtau) S, with S = 2<1e>^2<2e>^2 (k_par^2)^2 =====
def photons():
    l1, l2, e, t1, t2 = c(5, 2); k1, k2 = vec(l1, t1), vec(l2, t2); par = -(k1+k2)
    p = np.concatenate([par, nullperp(-(par@par))]); assert abs(p@p) < 1e-7
    return l1, l2, e, k1, k2, p, chain(k1, flux(l1)), chain(k2, flux(l2))
def wsector(f4, kphi, X, p, b, top, extra=None):                               # i N_B f-.P[b], pulled back to the displaced D3
    tot = 0; Pd = perp(p, X)
    for m in range(4):
        for n in range(4):
            if m == n: continue
            pb = 1j*gm(b[m, n], Pd) + sum(1j*kphi[m]*gm(X[I], b[I, n]) - 1j*kphi[n]*gm(X[I], b[I, m]) for I in range(4, 10))
            tot += top(gm(gm(f4[m, n], pb), extra) if extra is not None else gm(f4[m, n], pb))
    return 1j*NB*tot
def flux_sum():
    l1, l2, e, k1, k2, p, (X1, L1, f1), (X2, L2, f2) = photons(); top = lambda a: a[255]
    ps = fG(flux(e)) @ th; Xs = np.zeros((10, N), complex)
    for I in range(4, 10): Xs[I] = .5*bil(th, CG[I], ps)
    P1, P2, Ps = (perp(p, X) for X in (X1, X2, Xs)); CP = C @ sl(p, range(4))
    q1, q2 = .5*bil(ps, CP, L1), .5*bil(ps, CP, L2); PP = gm(Ps, Ps); b = threeform(-.5*ps, p)
    R = [1j**4*.5*top(gm(gm(P1, P2), PP)),                                     # (2,2|4) two displacements
         1j**2*.5*(k1@k2)*top(gm(dot(X1, X2), PP)),                            # (2,2|4) tilt Jacobian 1 - dphi1.dphi2
         1j**3*top(gm(Ps, gm(P2, q1) + gm(P1, q2))),                           # (3,2|3)+(2,3|3)
         1j**2*top(gm(q1, q2)),                                                # (3,3|2)
         wsector(f1, k2, X2, p, b, top) + wsector(f2, k1, X1, p, b, top)]      # (4,2|2)+(2,4|2)
    return np.array(R)/(2*(an(l1, e)*an(l2, e))**2*(p[:4]@p[:4])**2)
names = ['(2,2|4) displacement', '(2,2|4) tilt Jacobian', '(3,2|3)+(2,3|3)', '(3,3|2)', '(4,2|2)+(2,4|2)']
for _ in range(3):
    R = flux_sum(); assert np.allclose(R, [1, 3, -4, 6, -6], atol=1e-5), R
for n, r in zip(names, R): print(f'[num] {n:24s} {r.real:+.6f}')
print('[num] SUM', f'{R.sum().real:+.1e}', '   (3,3|2)+(4,2|2) alone:', f'{(R[3]+R[4]).real:+.1e}', '(a partial sum, not a test)')
assert abs(R.sum()) < 1e-5

# ===== 4. [ward] control without flux: bulk leg exp(kappa Q-)tau, kappa = e kappa^A, order kappa^4, two F+ photons =====
# Linear supersymmetry forces zero (Grassmann degree 4 < 8).  Same building blocks, different combinatorial weights.
def ward():
    l1, l2, e, k1, k2, p, (X1, L1, f1), (X2, L2, f2) = photons(); top = lambda a: a[N-1]
    Im = fG(flux(e))[np.ix_(U, U)]; u, s, v = np.linalg.svd(Im); basis = u[:, :4]; assert s[3] > 1e-6 > s[4]
    ka = np.zeros((32, N), complex)
    for A in range(4): ka[U, 1 << (8+A)] = basis[:, A]
    T = -2*sum(p[I]*bil(ka, CG[I], th) for I in range(4, 10)); CP = C @ sl(p, range(4))
    q1, q2 = bil(ka, CP, L1), bil(ka, CP, L2); P1, P2 = perp(p, X1), perp(p, X2)
    T2 = gm(T, T); T3 = gm(T2, T); T4 = gm(T2, T2); b = threeform(ka, p)
    R = [1j**6/24*top(gm(gm(P1, P2), T4)), 1j**4/24*(k1@k2)*top(gm(dot(X1, X2), T4)),
         1j**5/6*top(gm(gm(P2, q1) + gm(P1, q2), T3)), 1j**4/2*top(gm(gm(q1, q2), T2)),
         wsector(f1, k2, X2, p, b, top, 1j**2*T2/2) + wsector(f2, k1, X1, p, b, top, 1j**2*T2/2)]
    return np.array(R)
for _ in range(2):
    W = ward(); w = W/W[0]; print('[ward] kappa^4 control, sectors/first:', np.round(w.real, 5), ' sum', f'{abs(w.sum()):.1e}')
    assert np.allclose(w, [1, 3, -4, 4, -4], atol=1e-5) and abs(w.sum()) < 1e-5
    # discriminating: losing the tilt Jacobian, flipping any one sector, or N_B -> 2 N_B breaks the control
    assert abs(w.sum() - w[1]) > 1 and all(abs(w.sum() - 2*x) > 1 for x in w) and abs(w.sum() + w[4]) > 1

# ===== 5. [num] what one unit means for h = e^(2 pi i tau)(1 + c1/y): |c1| = 4 r/(pi a), a from the leading F-F-F+F+ term =====
def unit():
    l = c(4, 2); t = np.zeros((4, 2), complex); t[:2] = c(2, 2)
    t[2:] = np.linalg.solve(l[2:].T, -(np.outer(l[0], t[0]) + np.outer(l[1], t[1])))
    k = [vec(l[i], t[i]) for i in range(4)]; assert np.allclose(sum(k), 0)
    f = [chain(k[i], flux(l[i]))[2] for i in (0, 1)]; g = [fluxd(t[i]) for i in (2, 3)]
    ff = sum(gm(f[0][a, b], f[1][a, b]) for a in range(4) for b in range(4))
    con = lambda A, B: np.einsum('abn,ab->n', A, B)
    tot = 4*(ff*np.sum(g[0]*g[1]) + gm(con(f[0], g[0]), con(f[1], g[1])) + gm(con(f[0], g[1]), con(f[1], g[0])))
    s, tt, u = k[0]@k[1], k[0]@k[2], k[0]@k[3]                                 # k_i.k_j
    return tot[255]/(an(l[0], l[1])**2*an(t[2], t[3])**2*4*(s*s + tt*tt + u*u))  # (k_i+k_j)^2 = 2 k_i.k_j
a = [unit() for _ in range(2)]; assert np.isclose(a[0], a[1])
print('[num] a =', np.round(a[0], 8), ' -> one unit is |c1| = 4/(pi a) =', round(4/(np.pi*abs(a[0])), 8), ' (1/pi =', round(1/np.pi, 8), ')')
print('all assertions passed')
