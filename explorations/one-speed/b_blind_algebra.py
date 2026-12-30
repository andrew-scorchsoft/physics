"""D268 blind solve: exact and numerical checks behind parts (a) and (b).

1. [E(xi),E(eta)] = c^2 P(xi grad eta - eta grad xi) for a scalar and a Dirac field (sympy, exact).
2. Two scalars with V(phi1,phi2): what the current sum c_a^2 P_a is, and by how much it fails to be conserved.
3. Soft emission residual for 1+2 -> 1+2 with c1 != c2 (numbers).
4. Linear gravity with a source: solvable or not, with and without a preferred slicing (matrix ranks).
"""
import numpy as np, sympy as sp

t, x, y, z = sp.symbols('t x y z', real=True); X = (x, y, z)
c, m = sp.symbols('c m', positive=True)
grad = lambda f: [sp.diff(f, q) for q in X]
xi, eta = [sp.Function(n)(*X) for n in ('xi', 'eta')]
v = [xi*b - eta*a for a, b in zip(grad(xi), grad(eta))]

# 1a scalar: E(xi) acts linearly on (phi, pi)
def A(s, f, p):
    return s*p, sum(sp.diff(c**2*s*sp.diff(f, q), q) for q in X) - s*m**2*c**4*f
f, p = [sp.Function(n)(*X) for n in ('f', 'p')]
a1, a2 = A(xi, *A(eta, f, p)), A(eta, *A(xi, f, p))
lie = (sum(v[i]*sp.diff(f, X[i]) for i in range(3)), sum(sp.diff(v[i]*p, X[i]) for i in range(3)))
r = [sp.simplify(sp.expand(a1[i]-a2[i]-c**2*lie[i])) for i in range(2)]
print('1a scalar residual', r); assert r == [0, 0]

# 1b Dirac: one-particle operator (xi h + h xi)/2, h = c alpha.p + beta m c^2
s = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
al = [sp.kronecker_product(s[0], q) for q in s]; be = sp.kronecker_product(s[2], sp.eye(2))
Sg = [sp.kronecker_product(sp.eye(2), q) for q in s]
psi = sp.Matrix([sp.Function('u%d' % i)(*X) for i in range(4)])
h = lambda w: sum((-sp.I*c*al[i]*w.diff(X[i]) for i in range(3)), sp.zeros(4, 1)) + be*w*m*c**2
D = lambda s_, w: (s_*h(w) + h(s_*w))/2
com = D(xi, D(eta, psi)) - D(eta, D(xi, psi))
curl = [sp.diff(v[2], y)-sp.diff(v[1], z), sp.diff(v[0], z)-sp.diff(v[2], x), sp.diff(v[1], x)-sp.diff(v[0], y)]
P = lambda w: sum((-sp.I*(v[i]*w.diff(X[i]) + sp.diff(v[i], X[i])*w/2) for i in range(3)), sp.zeros(4, 1)) \
    + sum((curl[i]*Sg[i]*w/4 for i in range(3)), sp.zeros(4, 1))
r = {k: sp.simplify(sp.expand(com - k*c**2*P(psi))) for k in (sp.I, -sp.I)}
ok = [k for k, q in r.items() if q == sp.zeros(4, 1)]
print('1b Dirac: [E,E] = k c^2 (momentum + spin curl/4), k =', ok); assert len(ok) == 1

# 2 two interacting scalars in 1 space dimension (enough: V has no derivatives)
c1, c2 = sp.symbols('c1 c2', positive=True); q1, q2 = sp.symbols('q1 q2')
F = [sp.Function('F%d' % i)(t, x) for i in (1, 2)]; V = sp.Function('V')(q1, q2)
Vs = V.subs({q1: F[0], q2: F[1]}).doit(); C = (c1, c2)
dV = [sp.Function('V%d' % i)(t, x) for i in (1, 2)]    # dV/dphi_a on shell
eom = {sp.diff(F[i], t, 2): C[i]**2*sp.diff(F[i], x, 2) - dV[i] for i in range(2)}
Pm = [-sp.diff(g, t)*sp.diff(g, x) for g in F]
Et = sum(sp.diff(sp.diff(F[i], t)**2/2 + C[i]**2*sp.diff(F[i], x)**2/2, t) + dV[i]*sp.diff(F[i], t) for i in range(2))
r1 = sp.simplify(sp.expand((Et + sum(C[i]**2*sp.diff(Pm[i], x) for i in range(2))).subs(eom)))
# flux with V taken as c1^2 V: all that is left must be the exchange term
kin = [sp.diff(F[i], t)**2/2 + C[i]**2*sp.diff(F[i], x)**2/2 for i in range(2)]
r2 = sum(C[i]**2*(sp.diff(Pm[i], t) + sp.diff(kin[i], x)) for i in range(2)).subs(eom)
r2 = sp.simplify(sp.expand(r2) - sum(C[i]**2*dV[i]*sp.diff(F[i], x) for i in range(2)))
print('2  energy current = c1^2 P1 + c2^2 P2, residual', r1, '; its own failure = sum c_a^2 V_a dphi_a + d(flux), residual', r2)
assert r1 == 0 and r2 == 0

# 3 soft residual: weights g_a=1 on energy; leg identity fixes the momentum weights to c_a^2/cg^2
rng = np.random.default_rng(1)
def soft(C1, C2, cg=1.0, m1=1.0, m2=0.7):
    E = lambda k, C_, m_: np.sqrt(C_**2*k**2 + m_**2*C_**4)
    k = 0.8; a, b = rng.normal(size=3), rng.normal(size=3); a *= k/np.linalg.norm(a); b *= k/np.linalg.norm(b)
    legs = [(1, C1, m1, a), (1, C2, m2, -a), (-1, C1, m1, b), (-1, C2, m2, -b)]   # centre-of-momentum frame
    dt = sum(s_*E(k, C_, m_) for s_, C_, m_, _ in legs)
    dx = sum(s_*C_**2/cg**2*k_ for s_, C_, m_, k_ in legs)
    return abs(dt), np.linalg.norm(dx)/np.linalg.norm(a-b)
for C2 in (1.0, 1.001, 1.1):
    print('3  c1=1 c2=%.3f  time residual %.1e  space residual / momentum transfer %.4e  (c2^2-c1^2 = %.4e)' % ((C2,)+soft(1.0, C2)+(C2**2-1,)))

# 4 linear canonical gravity, 16 pi G = c_g = 1, one Fourier mode exp(-i w t + i k x)
pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]; dl = np.eye(3)
def system(w, k, lam, src):
    n = 17 if lam else 16                                  # h6 pi6 n N3 (lambda)
    def res(u, rho, P_, T):
        sym = lambda q: np.array([[q[0], q[3], q[4]], [q[3], q[1], q[5]], [q[4], q[5], q[2]]])
        H, Pi, nn, N = sym(u[:6]), sym(u[6:12]), u[12], u[13:16]; L = u[16] if lam else 0
        k2 = k@k; tr = np.trace
        Ric = .5*(-np.outer(k, H@k) - np.outer(H@k, k) + k2*H + np.outer(k, k)*tr(H)); R = tr(Ric)
        e1 = -1j*w*H - (2*Pi - dl*tr(Pi)) - 1j*(np.outer(k, N) + np.outer(N, k)) - L*dl
        e2 = -1j*w*Pi + (Ric - .5*dl*R) - nn*(-np.outer(k, k) + dl*k2) - .5*T
        out = [e1[i] for i in pairs] + [e2[i] for i in pairs] + [-R + rho] + list(-2j*(Pi@k) - P_)
        return np.array(out + ([tr(Pi)] if lam else []))
    b = -res(np.zeros(n, complex), *src)
    zero = (0, np.zeros(3), np.zeros((3, 3)))
    M = np.array([res(np.eye(n, dtype=complex)[i], *zero) for i in range(n)]).T
    return M, b
k = np.array([.3, -.5, .8]); K = np.linalg.norm(k)
def source(w, delta):
    T = rng.normal(size=(3, 3)); T = T + T.T; P_ = T@k/w            # total momentum conserved
    d = rng.normal(size=3); S = P_ + delta*d                        # energy current = P + mismatch
    return (S@k/w, P_, T), 0.5*(1j*k@(S-P_))/(-K**2)
rank = lambda M: np.linalg.matrix_rank(M, tol=1e-9)
for lam in (False, True):
    for delta in (0, .1):
        src, pred = source(.37, delta); M, b = system(.37, k, lam, src)
        u = np.linalg.lstsq(M, b, rcond=None)[0]; rs = np.linalg.norm(M@u-b)
        msg = '' if not lam else '  lambda %s predicted %s' % (np.round(u[16], 6), np.round(pred, 6))
        print('4  slicing field %-5s mismatch %.1f  unsolvable part %.1e%s' % (lam, delta, rs, msg))
    M0 = system(.37, k, lam, src)[0]; Mk = system(K, k, lam, src)[0]
    print('   free modes: generic w -> %d (gauge); w = c_g k -> %d extra (polarisations)' % (M0.shape[1]-rank(M0), rank(M0)-rank(Mk)))
