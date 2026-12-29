"""D269 builder, part 2a: how local is H = -ln T for interacting chains with 2 or 4 states per site?
T = D^(1/2) (time-link matrices) D^(1/2): row-to-row matrix of a two-dimensional classical model with the SAME
couplings on space and time links. T > 0. H found by full diagonalisation on a ring of L sites, then expanded in
products of Pauli matrices. w(r) = sum of |coefficient| per site over products whose shortest covering arc has r sites;
it bounds the operator norm of the range-r part. n(j) = the same, sorted by number of sites acted on.
"""
import numpy as np, time
t0 = time.time()

def fwht(a):                     # Walsh-Hadamard along the last axis, unnormalised
    n = a.shape[-1]; h = 1; sh = a.shape
    while h < n:
        a = a.reshape(sh[:-1]+(-1, 2, h)); a = np.stack((a[..., 0, :]+a[..., 1, :], a[..., 0, :]-a[..., 1, :]), axis=-2)
        a = a.reshape(sh); h *= 2
    return a

def hamiltonian(L, K, g=0., field=0., Kt=None, gt=None):
    """K = (K1,) or (K1, K2). Qubits: species s at site i is bit s*L+i. Returns H in the X basis and lowest eigenvalue data."""
    ns = len(K); Kt = Kt or K; gt = g if gt is None else gt
    n = ns*L; dim = 1 << n; idx = np.arange(dim)
    sp = [[1-2*((idx >> (s*L+i)) & 1) for i in range(L)] for s in range(ns)]
    V = np.zeros(dim)
    for i in range(L):
        b = [sp[s][i]*sp[s][(i+1) % L] for s in range(ns)]
        V += sum(K[s]*b[s] for s in range(ns)) + (g*b[0]*b[1] if ns == 2 else 0) + field*sum(sp[s][i] for s in range(ns))
    # time links are diagonal in the X basis; eigenvalues of one site's link matrix
    lam = {}
    for p in np.ndindex(*(2,)*ns):
        tot = 0
        for u in np.ndindex(*(2,)*ns):
            z = [1-2*x for x in u]
            tot += np.exp(sum(Kt[s]*z[s] for s in range(ns))+(gt*z[0]*z[1] if ns == 2 else 0))*np.prod([z[s]**p[s] for s in range(ns)])
        lam[p] = tot
    assert min(lam.values()) > 0, "T not positive"
    W = np.ones(dim)
    for i in range(L):
        code = [(idx >> (s*L+i)) & 1 for s in range(ns)]
        tab = np.array([lam[p] for p in np.ndindex(*(2,)*ns)]).reshape((2,)*ns)
        W *= tab[tuple(code)]
    # X basis: T = S diag(W) S with S = Hadamard e^{V/2} Hadamard, S_xy = f(x xor y)
    f = fwht(np.exp(V/2))/dim
    # block by conserved parities
    par = np.zeros(dim, int)
    for s in range(ns):
        q = np.zeros(dim, int)
        for i in range(L): q ^= (idx >> (s*L+i)) & 1
        par += q << s
    if field: par[:] = 0
    H = np.zeros((dim, dim)); lo = []; hi = []
    for q in np.unique(par):
        I = idx[par == q]; S = f[I[:, None] ^ I]
        e, v = np.linalg.eigh((S*W[I])@S)
        lo.append(e[0]); hi.append(e[-1]); H[np.ix_(I, I)] = -(v*np.log(e))@v.T
    return H, n, ns, min(lo)/max(hi)

def weights(H, L, ns):
    n = ns*L; dim = 1 << n; idx = np.arange(dim)
    mask = lambda b: (b | (b >> L)) & ((1 << L)-1) if ns == 2 else b
    rng = np.zeros(1 << L, int); cnt = np.zeros(1 << L, int)
    for m in range(1, 1 << L):
        on = [i for i in range(L) if m >> i & 1]; cnt[m] = len(on)
        gaps = [(on[(j+1) % len(on)]-on[j]-1) % L if len(on) > 1 else L-1 for j in range(len(on))]
        rng[m] = L-max(gaps)
    w = np.zeros(L+1); c = np.zeros(L+1)
    for x in np.array_split(idx, max(1, dim//256)):
        A = np.abs(fwht(H[(idx[None, :] ^ x[:, None]), idx[None, :]]))/dim
        m = mask(x[:, None] | idx[None, :])
        w += np.bincount(rng[m].ravel(), A.ravel(), L+1); c += np.bincount(cnt[m].ravel(), A.ravel(), L+1)
    return w/L, c/L

Kc = 0.5*np.log(1+np.sqrt(2))
fmt = lambda a: " ".join(f"{v:.1e}" for v in a[1:])
def run(tag, L, K, **kw):
    H, n, ns, small = hamiltonian(L, K, **kw); w, c = weights(H, L, ns)
    print(f"{tag} L={L:2d}  w(1..L): {fmt(w)}\n{'':{len(tag)}}       n(1..L): {fmt(c)}   (round-off floor ~{1e-16/small:.0e})", flush=True)

print("ONE species, 2 states per site. field = 0 is a free fermion; field > 0 is interacting.")
for K, f in ((Kc, 0.), (Kc, 0.1), (0.2, 0.1), (0.7, 0.1)):
    for L in ((8, 10) if K == Kc else (10,)): run(f" K={K:.3f} field={f}", L, (K,), field=f)
print("TWO species, 4 states per site, different couplings, joined by g s s' t t' on every link.")
for K, g in (((.42, .34), .1), ((.30, .15), .25), ((.8, .6), .2)):
    for L in ((4, 5, 6) if (K, g) == ((.42, .34), .1) else (6,)): run(f" K={K} g={g}", L, K, g=g)
print(f"time {time.time()-t0:.0f} s")
