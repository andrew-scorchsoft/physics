"""How many free functions does gravitational closure leave?  (D263, route B)

Part 1. Take the published input coefficients for two scalar fields on two
metrics (Dull, Schuller, Stritzelberger, Wolz, arXiv:1611.08878, eq. 118).
For a Lagrangian with no derivatives, L = C(phi), their closure equations C1-C7
collapse to
    C1:  C delta^g_m + C_{:A} F^A_m^g = 0     (9 equations)
    C5:  C_{:A} M^{A g} = 0                   (3 equations)
We (a) rebuild F and M from the frame conditions and compare with the printed
ones, (b) find the rank, (c) insert sqrt(-det G) * f(four invariants of G^-1 H).

Part 2. Count derivative-free invariants for other backgrounds:
    number = components - rank of the GL(4) action at a generic point.
"""
import itertools
import numpy as np
rng = np.random.default_rng(1)
pairs = [(a, b) for a in range(3) for b in range(a, 3)]

def unpack(v):
    g00, ga, gab, hab = v[0], v[1:4], np.zeros((3, 3)), np.zeros((3, 3))
    for n, (a, b) in enumerate(pairs):
        gab[a, b] = gab[b, a] = v[4+n]; hab[a, b] = hab[b, a] = v[10+n]
    return g00, ga, gab, hab

def pack(d0, da, dg, dh):
    return np.concatenate([[d0], da, [dg[p] for p in pairs], [dh[p] for p in pairs]])

def printed(v):
    """F[A,mu,gamma], M[A,gamma] exactly as printed in eq. (118)."""
    f, fa, g, h = unpack(v); d = np.eye(3)
    F = np.zeros((16, 3, 3)); M = np.zeros((16, 3))
    for m, c in itertools.product(range(3), range(3)):
        sym = lambda s: np.outer(d[m], s[c]) + np.outer(s[c], d[m])
        F[:, m, c] = pack(0, d[m]*fa[c], sym(g), sym(h))
    S = g + f**2*h
    for c in range(3):
        s1 = (np.outer(fa, S[c]) + np.outer(S[c], fa))/2
        s3 = np.outer(fa, fa)*fa[c]
        M[:, c] = pack(-2*fa[c], .5*(f**2*h[c]-g[c]) - 2/f*fa*fa[c],
                       s1/f - 4/f**2*s3, -s1/f**3 + 4/f**4*s3)
    return F, M

def full(v):
    f, fa, g, h = unpack(v)
    G = np.block([[np.array([[f]]), fa[None]], [fa[:, None], g]])
    H = np.block([[np.array([[1/f]]), -fa[None]/f**2], [-fa[:, None]/f**2, h]])
    return G, H

def rebuilt_M(v, eps=1e-6):
    """Tilt the slice: eps^0 -> eps^0 - s.eps, eps^a -> eps^a - t^a eps^0, with t
    fixed by keeping P(e0,e0,e0,ea)=0 for P = sym(G x H), i.e. t = -3 p s."""
    G, H = full(v)
    p = np.zeros((3, 3))
    for a, b in itertools.product(range(3), range(3)):
        p[a, b] = (G[0, 0]*H[a+1, b+1]+H[0, 0]*G[a+1, b+1]
                   + 2*(G[0, a+1]*H[0, b+1]+G[0, b+1]*H[0, a+1]))/6
    out = np.zeros((16, 3))
    for c in range(3):
        L = np.zeros((4, 4)); L[0, 1+c] = -1; L[1:, 0] = 3*p[:, c]
        dG, dH = L@G+G@L.T, L@H+H@L.T
        # frame conditions must stay satisfied to first order
        assert abs(dG[0, 0]*H[0, 0]+G[0, 0]*dH[0, 0]) < 1e-9
        out[:, c] = pack(dG[0, 0], dG[0, 1:], dG[1:, 1:], dH[1:, 1:])
    return out

def random_point():
    A = np.diag([1, 1, 1.]) + .2*rng.normal(size=(3, 3)); B = np.eye(3)+.2*rng.normal(size=(3, 3))
    g, h = -(A@A.T), -1.3*(B@B.T)
    return pack(1+.2*rng.random(), .2*rng.normal(size=3), g, h)

def C_test(v, fun):
    G, H = full(v)
    X = np.linalg.inv(G)@H
    tr = [np.trace(np.linalg.matrix_power(X, k)).real for k in (1, 2, 3, 4)]
    return abs(np.linalg.det(G))**-.5*fun(tr)

def grad(fn, v, e=1e-5):
    return np.array([(fn(v+e*u)-fn(v-e*u))/(2*e) for u in np.eye(16)])

print("PART 1: two metrics, published coefficients")
v = random_point(); F, M = printed(v)
print("  printed M against M rebuilt from the frame conditions, largest gap: %.1e" % np.abs(M-rebuilt_M(v)).max())
D = np.concatenate([F.reshape(16, 9), M], 1)
print("  unknowns 16, equations 12, rank", np.linalg.matrix_rank(D, tol=1e-9))
tests = {"1 (vacuum energy)": lambda t: 1., "tr X": lambda t: t[0], "tr X^2": lambda t: t[1], "tr X^3": lambda t: t[2],
         "tr X^4": lambda t: t[3], "exp(-tr X^2/9) sin(tr X)": lambda t: np.exp(-t[1]/9)*np.sin(t[0])}
for n, fun in tests.items():
    fn = lambda w: C_test(w, fun); dC = grad(fn, v); C0 = fn(v)
    r1 = np.einsum('a,amc->mc', dC, F) + C0*np.eye(3); r5 = dC@M
    print("  %-26s C1 residual %.0e   C5 residual %.0e   (size of C %.2f)" % (n, np.abs(r1).max(), np.abs(r5).max(), abs(C0)))
bad = lambda w: abs(np.linalg.det(full(w)[0]))**-.5*full(w)[0][0, 0]
print("  control, not covariant:    C5 residual %.2f" % np.abs(grad(bad, v)@M).max())
grads = np.array([grad(lambda w, k=k: C_test(w, lambda t: t[k])/C_test(w, lambda t: 1.), v) for k in range(4)])
print("  the four invariants are independent: rank", np.linalg.matrix_rank(grads, tol=1e-6))

print("PART 2: derivative-free invariants of other backgrounds")
E = [np.outer(np.eye(4)[i], np.eye(4)[j]) for i in range(4) for j in range(4)]
def act(T, L):
    out = np.zeros_like(T)
    for ax in range(T.ndim):
        out += np.moveaxis(np.tensordot(L, T, axes=(1, ax)), 0, ax)
    return out
def metric():
    B = np.eye(4)+.2*rng.normal(size=(4, 4)); return B@np.diag([-1, 1, 1, 1.])@B.T
def area():
    G = rng.normal(size=(4,)*4); G = G-G.transpose(1, 0, 2, 3); G = G-G.transpose(0, 1, 3, 2); return G+G.transpose(2, 3, 0, 1)
geos = {"one metric": ([metric()], 10), "metric + scalar": ([metric(), None], 11), "metric + vector": ([metric(), rng.normal(size=4)], 14),
        "two metrics": ([metric(), metric()], 20), "three metrics": ([metric() for _ in range(3)], 30), "area metric": ([area()], 21)}
for n, (Ts, r) in geos.items():
    J = np.array([np.concatenate([act(T, L).ravel() if T is not None else np.zeros(1) for T in Ts]) for L in E])
    k = np.linalg.matrix_rank(J, tol=1e-9)
    print("  %-16s components %2d  rank %2d  invariants %2d" % (n, r, k, r-k))
