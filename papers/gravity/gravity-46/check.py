"""Tests the matrix criterion of Gravity 46 on random multi-centre solutions. Needs only numpy. Takes under a minute.

    python3 check.py            the worked example, the conventions, then about 200 random solutions
    from check import report    report(G, h, X) tests your own solution

A charge is a 4x2 array. The columns are the x2 part and the constant part. The rows are x0x1, x0, x1, 1. In the usual
harmonic functions that's
    [[ V,  -K2], [-K1, -L0], [-K0, -L1], [-L2, -2M]].
G is a list of charges, h the constants at infinity (also 4x2), X an n x 3 array of positions.
"""
import sys
import numpy as np

form = .5*np.array([[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0.]])


def T(G, K): return G.T @ form @ K
def pair(G, K): t = T(G, K); return 2*(t[0, 1]-t[1, 0])


def matrix(G, h, X):
    """The 2n x 2n matrix, and the largest failure of Denef's equations (relative)."""
    n = len(G); M = np.zeros((n, 2, n, 2)); bad = 0
    for a in range(n):
        Ha = np.array(h, float); size = abs(pair(G[a], h))
        for b in range(n):
            if b != a:
                r = np.linalg.norm(X[a]-X[b]); Ha += G[b]/r; M[a, :, b, :] = -2*T(G[a], G[b])/r; size += abs(pair(G[a], G[b]))/r
        M[a, :, a, :] = 2*T(G[a], Ha); bad = max(bad, abs(pair(G[a], Ha))/(size+1e-300))
    M = M.reshape(2*n, 2*n)
    return (M+M.T)/2, bad


def omega(G, X, p):
    w = np.zeros_like(p); d = p[:, None]-X[None]; r = np.linalg.norm(d, axis=2)
    for a in range(len(G)):
        for b in range(a+1, len(G)):
            R = np.linalg.norm(X[a]-X[b])
            w += pair(G[a], G[b])*np.cross(d[:, a], d[:, b])/(r[:, a]*r[:, b]*R*(r[:, a]+r[:, b]+R))[:, None]
    return w


def fields(G, h, X, p):
    H = np.asarray(h)[None]+np.einsum('pa,aij->pij', 1/np.linalg.norm(p[:, None]-X[None], axis=2), np.array(G))
    S = np.einsum('pai,ab,pbj->pij', H, form, H)
    return H, S, S[:, 0, 0]*S[:, 1, 1]-S[:, 0, 1]**2


def points(X, rng, N):
    s = max(np.abs(X-X.mean(0)).max(), 1e-9); d = rng.normal(size=(N, 3)); d /= np.linalg.norm(d, axis=1)[:, None]
    return X[rng.integers(len(X), size=N)]+d*(s*10**rng.uniform(-4, 3, N))[:, None]


def kernel_size(G):
    """Trivial null directions: one for each centre whose two columns are proportional."""
    return sum(np.linalg.matrix_rank(g, tol=1e-9*np.abs(g).max()) < 2 for g in G)


def report(G, h, X, rng=None, N=4000):
    """dict with the least non-trivial eigenvalue (relative), and the sampled minimum of (I4-|w|^2)/bound^2 or of I4."""
    rng = rng or np.random.default_rng(0); X = np.asarray(X, float)
    M, bad = matrix(G, h, X); assert bad < 1e-6, "Denef's equations fail"
    for g in G:
        t = np.linalg.eigvalsh(T(g, g)); assert t[0] > -1e-9*max(1, abs(t).max()), "a charge fails T(G,G) >= 0"
    k = kernel_size(G); e = np.linalg.eigvalsh(M); order = np.argsort(np.abs(e)); e = np.sort(np.delete(e, order[:k]))/np.abs(e).max()
    p = points(X, rng, N); _, S, I4 = fields(G, h, X, p); w2 = (omega(G, X, p)**2).sum(1); r = np.linalg.norm(p[:, None]-X[None], axis=2)
    root = lambda t: np.sqrt(max(np.linalg.det(t), 0))
    bound = root(T(h, h))+sum(root(T(g, g))/r[:, a]**2 for a, g in enumerate(G))
    size = (np.abs(S).max((1, 2)))**2                       # to judge rounding error
    return dict(eig=e[0], gap=((I4-w2)/size).min(), causal=bool((I4 > w2).all() and (S[:, 0, 0] > 0).all()),
                ratio=(np.sqrt(np.maximum(I4-w2, 0))/np.maximum(bound, 1e-300)).min(), S11=S[:, 0, 0].min(), bound=bound.min())


def cubic(c):                                               # c[i][j][k] -> x0^(1-i) x1^(1-j) x2^(1-k)
    return np.moveaxis(np.asarray(c, float), 2, -1).reshape(4, 2)


def black_hole(rng, s=.7):
    z = rng.normal(size=3)*s+1j*np.exp(rng.normal(size=3)*s); c = np.exp(2j*np.pi*rng.random()+rng.normal())
    return cubic((c*np.einsum('a,b,c', [z[0], 1], [z[1], 1], [z[2], 1])).real)


def d6(q, P): return cubic(q*np.einsum('a,b,c', [1, -P[0]], [1, -P[1]], [1, -P[2]]))


def factor_ok(h):
    """h on the BPS branch: the quadratic form is positive for each choice of the open variable."""
    c = h.reshape(2, 2, 2)
    for f in range(3):
        g = np.moveaxis(c, f, -1).reshape(4, 2)
        if np.linalg.eigvalsh(T(g, g))[0] <= 0: return False
    return True


def random_4d(rng):
    """Random charges and positions. Denef's equations are linear in h, so solve them for h."""
    n = rng.integers(2, 5); X = rng.normal(size=(n, 3))*10**rng.uniform(-1.5, 1)
    G = [black_hole(rng) if rng.random() < .6 else d6(rng.choice([-2, -1, 1, 2]), rng.normal(size=3)) for _ in range(n)]
    E = np.eye(8).reshape(8, 4, 2); A = np.array([[pair(g, e) for e in E] for g in G])
    b = -np.array([sum(pair(G[a], G[c])/np.linalg.norm(X[a]-X[c]) for c in range(n) if c != a) for a in range(n)])
    h0 = np.linalg.lstsq(A, b, rcond=None)[0]; ker = np.linalg.svd(A)[2][np.linalg.matrix_rank(A):]
    for _ in range(20):
        h = (h0+ker.T@rng.normal(size=len(ker))*10**rng.uniform(-1, 1)*max(np.abs(h0).max(), 1e-3)).reshape(4, 2)
        if factor_ok(h): return G, h, X


def random_5d(rng):
    """Fluxed D6 centres in five-dimensional flat space, total charge 1. The bubble equations are linear in P2."""
    n = rng.integers(2, 5); q = rng.choice([-2, -1, 1, 2], n)
    q[-1] = 1-q[:-1].sum()
    if q[-1] == 0: return None
    X = rng.normal(size=(n, 3)); P = rng.normal(size=(n, 3))*10**rng.uniform(0, 1); l = np.exp(rng.normal(size=3))
    P[:, :2] *= np.sign(P[:, :1]*P[:, 1:2])*rng.choice([-1, 1]) if rng.random() < .5 else 1
    r = np.linalg.norm(X[:, None]-X[None], axis=2)+np.eye(n); d = lambda i: P[None, :, i]-P[:, None, i]
    al = np.outer(q, q)*(d(0)*d(1)/r-l[2]); np.fill_diagonal(al, 0); M2 = al-np.diag(al.sum(1))
    P[:, 2] = np.linalg.lstsq(M2, q*(l[0]*(q@P[:, 0]-P[:, 0])+l[1]*(q@P[:, 1]-P[:, 1])), rcond=None)[0]
    c = sum(l[i]*(q@P[:, i]) for i in range(3))
    h = np.array([[0, 0], [0, -l[0]], [0, -l[1]], [-l[2], c]])
    return [d6(q[a], P[a]) for a in range(n)], h, X, np.linalg.eigvalsh(M2[1:, 1:])[0]


def conventions(rng):
    """The cubic form against the usual five-dimensional formulas, and curl(omega) by finite differences."""
    V, M, *z = rng.normal(size=8); K = np.array(z[:3]); L = np.array(z[3:])
    Z = L+np.array([K[1]*K[2], K[0]*K[2], K[0]*K[1]])/V; mu = K.prod()/V**2+K@L/(2*V)+M
    H = np.array([[V, -K[2]], [-K[1], -L[0]], [-K[0], -L[1]], [-L[2], -2*M]]); t = T(H, H)
    e1 = abs(np.linalg.det(t)-(Z.prod()*V-mu**2*V**2)); e2 = abs(t[0, 0]-Z[2]*V)
    while True:
        s = random_4d(rng)
        if s: break
    G, h, X = s; p = X.mean(0)+rng.normal(size=3)*np.abs(X-X.mean(0)).max(); eps = 1e-5*np.abs(X-X.mean(0)).max(); I = np.eye(3)*eps
    J = np.array([(omega(G, X, (p+I[i])[None])-omega(G, X, (p-I[i])[None]))[0]/(2*eps) for i in range(3)])
    dH = np.array([(fields(G, h, X, (p+I[i])[None])[0]-fields(G, h, X, (p-I[i])[None])[0])[0]/(2*eps) for i in range(3)])
    H = fields(G, h, X, p[None])[0][0]; rhs = np.array([pair(H, dH[i])/2 for i in range(3)])
    curl = np.array([J[1, 2]-J[2, 1], J[2, 0]-J[0, 2], J[0, 1]-J[1, 0]])
    return e1, e2, np.abs(curl-rhs).max()/np.abs(rhs).max()


if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    sym = lambda a, b, c, d: np.array([[a, b], [b, c], [b, c], [c, d.__float__()]])      # a x0x1x2 + b s2 + c s1 + d
    h, G = sym(0, -1, 0, 1), [sym(-2, -2, -1, 0), sym(-1, -1, 0, 2)]; X = np.array([[0, 0, 0], [0, 0, 1.]])
    M, bad = matrix(G, h, X)
    print("worked example\n", M.round(12), "\n eigenvalues", np.linalg.eigvalsh(M).round(4), " Denef error", bad)
    a = report(G, h, X, N=40000); print(" least sqrt(I4-w^2)/bound = %.6f (theorem: at least 1)" % a['ratio'])
    c = np.array([conventions(rng) for _ in range(50)]).max(0)
    print("conventions: I4 %.0e, Z2 V %.0e, curl omega %.0e" % tuple(c))
    for name, make in (("4D asymptotics, black holes and fluxed D6s", random_4d), ("5D asymptotics, fluxed D6s", random_5d)):
        want = {True: 60, False: 40}; got = {True: 0, False: 0}; wrong = 0; ratio = np.inf; ends = [np.inf, -np.inf]; m2 = 0; near = 0
        while min(want[k]-got[k] for k in want) > 0 or max(want[k]-got[k] for k in want) > 0:
            s = make(rng)
            if s is None: continue
            M, bad = matrix(s[0], s[1], s[2])
            if bad > 1e-8: continue
            k = kernel_size(s[0]); e = np.linalg.eigvalsh(M); e = np.delete(e, np.argsort(np.abs(e))[:k])/np.abs(e).max()
            if abs(e.min()) < 1e-7: near += 1; continue     # too close to zero to call
            pos = bool(e.min() > 0)
            if got[pos] >= want[pos]: continue
            a = report(*s[:3], rng=rng)
            if not pos and a['causal']: a = report(*s[:3], rng=rng, N=100000)
            got[pos] += 1; wrong += a['causal'] != pos
            if pos: ratio = min(ratio, a['ratio']); ends[0] = min(ends[0], e.min())
            else: ends[1] = max(ends[1], e.min())
            if len(s) > 3: m2 += (s[3] > 0) != pos
        print("%s\n  matrix positive: %d, not positive: %d, disagreements with the sampled I4 > |w|^2: %d (%d too close to call were skipped)"
              % (name, got[True], got[False], wrong, near))
        print("  least eigenvalue nearest zero (relative): %+.1e and %+.1e" % tuple(ends), end="")
        print("; least sqrt(I4-w^2)/bound %.6f" % ratio if len(s) < 4 else "; disagreements with the 2017 matrix M2: %d" % m2)
