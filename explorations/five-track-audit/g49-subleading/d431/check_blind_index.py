"""Checks for BLIND-INDEX.md (D3 wrapped on K3, and on a theta divisor of flat T^6).
Every block compares two separately coded routes. Run: python3 check_blind_index.py"""
from fractions import Fraction as Fr
from itertools import combinations
import numpy as np, sympy as sp, mpmath as mp
N = 12
rng = np.random.default_rng(7)

# ---------- series helpers (exact) ----------
def mul(a, b):
    c = [Fr(0)]*(N+1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:N+1-i]): c[i+j] += x*y
    return c
def log(a):                                  # a[0]=1;  n a_n = sum m l_m a_{n-m}
    l = [Fr(0)]*(N+1)
    for n in range(1, N+1):
        l[n] = a[n] - sum(m*l[m]*a[n-m] for m in range(1, n))/Fr(n)
    return l
def eta_inv(chi):                            # prod (1-q^m)^-chi
    c = [Fr(1)]+[Fr(0)]*N
    for m in range(1, N+1):
        for _ in range(chi):
            for n in range(m, N+1): c[n] += c[n-m]
    return c
sig = lambda k: sum(Fr(1, d) for d in range(1, k+1) if k % d == 0)

# ---------- 1. Euler numbers of Hilb^k: coloured partitions against the product ----------
def parts(n, mx=None):
    mx = mx or n
    if n == 0: yield (); return
    for i in range(min(n, mx), 0, -1):
        for r in parts(n-i, i): yield (i,)+r
def coloured(n, chi):                        # torus-fixed points: chi-tuples of partitions
    tot = 0
    for lam in parts(n) if n else [()]:
        w = 1
        for p in set(lam): w *= sp.binomial(lam.count(p)+chi-1, chi-1)
        tot += w
    return int(tot)
for chi in (24, 6):
    e = eta_inv(chi)
    assert all(coloured(n, chi) == e[n] for n in range(9))
    assert all(log(e)[k] == chi*sig(k) for k in range(1, N+1))
assert eta_inv(24)[:4] == [1, 24, 324, 3200]
print("1. log prod(1-q^m)^-chi = chi*sigma_{-1}(k) q^k, chi = 24, 6, k <=", N)

# ---------- 2. theta divisor: topology and flux lattice ----------
h = sp.symbols('h'); ser = sp.series(1/(1+h), h, 0, 3).removeO()
c1, c2 = ser.coeff(h, 1), ser.coeff(h, 2)
chi, p1, K2 = 6*c2, 6*(c1**2-2*c2), 6*c1**2
assert (chi, p1, K2) == (6, -6, 6)
b2 = chi-2+12; sgn = p1/3
assert (b2, sgn) == (16, -2)
pairs = list(combinations(range(6), 2))      # H^2(T^6); D = 01+23+45
def perm_sign(p):
    if len(set(p)) < 6: return 0
    return (-1)**sum(p[i] > p[j] for i in range(6) for j in range(i+1, 6))
G = sp.Matrix(15, 15, lambda i, j: sum(perm_sign((2*a, 2*a+1)+pairs[i]+pairs[j]) for a in range(3)))
ev = np.linalg.eigvalsh(np.array(G, float))
assert abs(G.det()) == 2 and all(G[i, i] % 2 == 0 for i in range(15))
assert ((ev > 0).sum(), (ev < 0).sum()) == (7, 8)
# so one extra anti-self-dual class v, v^2 = -2; check v = theta-2x on Sym^2(genus 3): x^2=1,x.th=3,th^2=6
assert 6-4*3+4 == -2 and 6-2*3 == 0
Dvec = sp.Matrix([1 if p in [(0, 1), (2, 3), (4, 5)] else 0 for p in pairs])
assert all(x.q == 1 for x in (G*Dvec/2)) and (Dvec.T*G*Dvec)[0]/4 == sp.Rational(3, 2)  # glue vector D/2
print("2. chi=6, sigma=-2, b2=16=15+1; ambient flux lattice has |det|=2, extra class v^2=-2")

# ---------- 3. U-duality index c(4k-l^2) against flux sum x pointlike instantons ----------
# route A: expand -theta_1(z)^2/eta^6 from its product form, as a two-variable Laurent series
def phi():
    s = {(0, 1): 1, (0, 0): -2, (0, -1): 1}   # (y^1/2-y^-1/2)^2;  -theta1^2/eta^6 = + this * products
    def times(s, n, l, e):                   # multiply by (1-q^n y^l)^e, e=+1 or -1
        out = {}
        if e > 0:
            for (a, b), c in s.items():
                out[a, b] = out.get((a, b), 0)+c
                if a+n <= N: out[a+n, b+l] = out.get((a+n, b+l), 0)-c
        else:
            for (a, b), c in s.items():
                i = 0
                while a+i*n <= N: out[a+i*n, b+i*l] = out.get((a+i*n, b+i*l), 0)+c; i += 1
        return out
    for n in range(1, N+1):
        for l in (1, 1, -1, -1): s = times(s, n, l, 1)
        for _ in range(4): s = times(s, n, 0, -1)
    return s
A = phi(); ctab = {}
for (k, l), c in A.items():
    if c: assert ctab.setdefault(4*k-l*l, c) == c        # depends on 4k-l^2 only
assert [ctab[u] for u in (-1, 0, 3, 4, 7, 8)] == [1, -2, 8, -12, 39, -56]
e6 = eta_inv(6)
th0 = [Fr(sum(m*m+m == n for m in range(-20, 20))) for n in range(N+1)]    # sum q^{(m+1/2)^2-1/4}
th1 = [Fr(sum(m*m == n for m in range(-20, 20))) for n in range(N+1)]      # sum q^{m^2}
B0, B1 = mul(th0, e6), mul(th1, e6)
assert all(-ctab[4*k] == B0[k] for k in range(N+1))
assert all(ctab[4*k-1] == B1[k] for k in range(N+1))
L0, L1 = log([x/2 for x in B0]), log(B1)
t0, t1 = log([x/2 for x in th0]), log(th1)
assert all(L0[k] == 6*sig(k)+t0[k] and L1[k] == 6*sig(k)+t1[k] for k in range(1, N+1))
assert (L0[1], L0[2], L1[1], L1[2]) == (6, 10, 8, 7)
print("3. index = flux theta x prod(1-q^n)^-6; flux part of the log, sector 0:", [str(t0[k]) for k in range(1, 7)],
      " sector 1:", [str(t1[k]) for k in range(1, 7)])

# ---------- 4. y dependence on K3: unfolded one-loop integral, quadrature against Bessel ----------
mp.mp.dps = 25
def ratio(y, V, k, s, quad=False):
    """charge-1 D3 with D(-1) number k over k=0, e^{-2 pi y k} removed; S=2 pi y(V+k-1)."""
    def I(n):
        S = 2*mp.pi*y*(V+n)
        if quad:                              # int dt t^{s-1} exp(-a/t-b t), 2 sqrt(ab)=S, a = pi V y^2
            a = mp.pi*V*y*y; b = S*S/(4*a); c = mp.sqrt(a/b)
            f = lambda u: mp.exp(s*(u+mp.log(c))-S*(mp.cosh(u)-1))
            return mp.quad(f, mp.linspace(-4, 4, 17))
        a = mp.pi*V*y*y; b = S*S/(4*a)
        return 2*(a/b)**(mp.mpf(s)/2)*mp.besselk(s, S)*mp.exp(S)
    return I(k-1)/I(-1)
for s in (mp.mpf(1)/2, mp.mpf(3)/2, mp.mpf(-5)/2):
    assert abs(ratio(2, 40, 2, s)-ratio(2, 40, 2, s, True)) < 1e-10
    for y in (mp.mpf(1)/2, 1, 5):
        r = [V*(ratio(y, V, 2, s)-1) for V in (1e3, 1e4, 1e5)]
        assert abs(r[2]-r[1]) < abs(r[1])*0.01+1e-3 and abs(r[2]) < 10       # correction is O(1/V) at fixed y
print("4. relative y-dependence of the q^k coefficient is O(k/V) at fixed y; none at V^0")

# ---------- 5. quartic second-fundamental-form invariants ----------
def invs(O, g):                               # O[a,mu,nu], traceless; g inverse metric; basis (B.4)
    Ou = np.einsum('amn,nr->amr', O, g)       # one index up -> matrices
    Tab = np.einsum('amr,brm->ab', Ou, Ou)
    M = np.einsum('amr,brs->abms', Ou, Ou)
    return np.array([np.trace(Tab)**2, np.sum(Tab*Tab),
                     np.einsum('aams,bbsm', M, M), np.einsum('abms,absm', M, M)])
def tensors(O, g):                            # BBG (2.14) with flat ambient, and Gauss-Bonnet
    R = np.einsum('amr,ans->mnrs', O, O)-np.einsum('ams,anr->mnrs', O, O)
    up = lambda T: np.einsum('mnrs,ma,nb,rc,sd->abcd', T, g, g, g, g)
    Ric = np.einsum('mnrs,mr->ns', R, g); Rs = np.einsum('ns,ns', Ric, g)
    Ric2 = np.einsum('mn,rs,mr,ns', Ric, Ric, g, g)
    F = np.einsum('amr,bns,rs->mnab', O, O, g)-np.einsum('bmr,ans,rs->mnab', O, O, g)
    F2 = np.einsum('mnab,rsab,mr,ns', F, F, g, g)
    Rb = np.einsum('amr,bns,mn,rs->ab', O, O, g, g)
    R2 = np.sum(R*up(R))
    return R2-2*Ric2-F2+2*np.sum(Rb*Rb), R2-4*Ric2+Rs**2
E4 = np.eye(4)
def rnd():
    O = rng.normal(size=(6, 4, 4)); O = O+O.transpose(0, 2, 1)
    return O-np.einsum('arr->a', O)[:, None, None]*E4/4
X = [rnd() for _ in range(12)]
M = np.array([invs(O, E4) for O in X]); T = np.array([tensors(O, E4) for O in X])
sol, res, rk, _ = np.linalg.lstsq(M, T, rcond=None); assert rk == 4 and np.allclose(M@sol, T)
bbg, gb = np.round(sol.T, 9)
# holomorphic surface w = A_ij z^i z^j/2 in C^3
def holo(Am):
    P = np.array([[1, 0, 1j, 0], [0, 1, 0, 1j]]); H = P.T@Am@P
    O = np.zeros((6, 4, 4)); O[0], O[1] = H.real, H.imag; return O
As = []
for _ in range(8):
    a = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)); As.append(a+a.T)
Y = np.array([[abs(np.linalg.det(a))**2, np.trace(a@a.conj().T).real**2] for a in As])
Hv, *_ = np.linalg.lstsq(Y, np.array([invs(holo(a), E4) for a in As]), rcond=None)   # 2 x 4
vb, vg = Hv@bbg, Hv@gb
assert np.allclose(vb, vg) and abs(vb[1]) < 1e-8 and vb[0] > 1                # equal, purely |det A|^2
assert np.linalg.matrix_rank(Hv, 1e-8) == 2
# on-shell four-scalar amplitude: coefficient of delta_12 delta_34
eta = np.diag([-1., 1, 1, 1])
def null4():
    a, b = rng.normal(size=3), rng.normal(size=3); a /= np.linalg.norm(a); b /= np.linalg.norm(b); E = rng.uniform(1, 2)
    return [E*np.r_[1, a], E*np.r_[1, -a], -E*np.r_[1, b], -E*np.r_[1, -b]]
def amp(vec, ps):                              # multilinear part by inclusion-exclusion
    z = [0, 0, 1, 1]; tot = 0
    for r in range(1, 5):
        for c in combinations(range(4), r):
            O = np.zeros((6, 4, 4))
            for i in c: O[z[i]] += np.outer(eta@ps[i], eta@ps[i])
            tot += (-1)**(4-r)*invs(O, eta)@vec
    return tot
rows = []; tgt = []; st = []
for _ in range(8):
    ps = null4(); d = lambda i, j: 2*ps[i]@eta@ps[j]; s, t, u = d(0, 1), d(0, 2), d(0, 3)
    rows.append([amp(np.eye(4)[i], ps) for i in range(4)]); tgt.append(t*u*(s*s+t*t+u*u)); st.append(1)
rows, tgt = np.array(rows), np.array(tgt)
assert np.allclose(rows@gb, 0, atol=1e-7*abs(rows).max())
c = (rows@bbg)/tgt; assert np.allclose(c, c[0]) and abs(c[0]) > 1e-3
assert np.linalg.matrix_rank(rows, tol=1e-7*abs(rows).max()) == 3
aug = np.c_[rows, -tgt]; assert aug.shape[1]-np.linalg.matrix_rank(aug, tol=1e-7*abs(aug).max()) == 2
print("5. flat holomorphic S: BBG = Gauss-Bonnet = %.0f |det A|^2; 4-scalar amplitude: BBG -> %.4f tu(s2+t2+u2), GB -> 0;"
      " supersymmetric quartics: 2 parameters, 1 visible in the amplitude" % (vb[0], c[0]))

# ---------- 6. two-graviton amplitude off a flat D3 ----------
def two_grav(tangential=False):
    def nullvec(perps, n):                     # complex null vector orthogonal to perps
        Q = np.array(perps).reshape(-1, n); _, _, vh = np.linalg.svd(Q); B = vh[np.linalg.matrix_rank(Q):].conj()
        a, b = [(rng.normal(size=len(B))+1j*rng.normal(size=len(B)))@B for _ in range(2)]
        r = np.roots([b@b, 2*a@b, a@a]); return a+r[0]*b
    par = rng.normal(size=4)+1j*rng.normal(size=4)
    if tangential: par[3] = 1j*np.sqrt(par[:3]@par[:3])
    F = []
    for sg in (1, -1):
        p = np.zeros(10, complex); p[:4] = sg*par
        if not tangential:
            q = rng.normal(size=6)+1j*rng.normal(size=6); q *= np.sqrt(-(par@par)/(q@q)); p[4:] = q
        if tangential:
            z = np.zeros(10, complex); z[:4] = nullvec([p[:4]], 4)
        else: z = nullvec([p], 10)
        assert abs(p@p) < 1e-8 and abs(z@z) < 1e-8 and abs(z@p) < 1e-8
        F.append(np.outer(p, z)-np.outer(z, p))
    R = [np.einsum('mn,rs->mnrs', f, f) for f in F]
    t, n = slice(0, 4), slice(4, 10)
    Tt = [r[t, t, t, t] for r in R]; Rt = [np.einsum('cacb->ab', r[t, t, t, t]) for r in R]
    Rn = [np.einsum('cacb->ab', r[t, n, t, n]) for r in R]; Rm = [r[n, n, t, t] for r in R]
    d = lambda P: 2*np.sum(P[0]*P[1])
    tr = [np.trace(x) for x in Rt]
    B = d(Tt)-2*d(Rt)-d(Rm)+2*d(Rn); Gs = d(Tt)-4*d(Rt)+2*tr[0]*tr[1]
    return B, Gs, abs(d(Tt))+abs(d(Rt))+abs(d(Rm))
for _ in range(5):
    B, Gs, sc = two_grav(); assert abs(Gs) < 1e-9*sc and abs(B) > 1e-6*sc
    B, Gs, sc = two_grav(True); assert abs(B)+abs(Gs) < 1e-9
print("6. two gravitons: GB -> 0, BBG -> nonzero with transverse momentum; purely tangential kinematics -> both 0")

# ---------- 7. same background data, different amplitudes ----------
y = sp.symbols('y', positive=True); a = sp.symbols('a')
hk = 1+a/sp.sqrt(y); ek = -a/sp.sqrt(y)       # h*BBG + e*GB
assert sp.simplify(hk+ek-1) == 0 and sp.diff(hk, y) != 0
print("7. (h,e)=(1+a/sqrt y, -a/sqrt y) gives index-compatible action for every a. ALL CHECKS PASS")
