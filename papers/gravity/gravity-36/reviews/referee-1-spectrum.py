"""Own check of the masses, written from the 11D equations before opening the other codes. numpy only.
Sections are H-invariants of V tensor (tensors on R^6); nabla_a = rho(e_a) + Levi-Civita connection in an
orthonormal left-invariant frame. No commutation of derivatives and no Lichnerowicz formula is assumed.
Usage: python3 referee-1-spectrum.py"""
import numpy as np, itertools as it
np.set_printoptions(linewidth=170, precision=5, suppress=True)

def E(i, j):
    m = np.zeros((3, 3), complex); m[i, j] = 1; return m
def pair(i, j): return [E(i, j) - E(j, i), 1j*(E(i, j) + E(j, i))]
root = pair(0, 1) + pair(1, 2) + pair(2, 0)                 # equal Killing norm: tr(X X^+) = 2
car = [1j*np.diag([1, -1, 0]).astype(complex), 1j*np.diag([1, 1, -2]).astype(complex)/3**.5]
gens = root + car
ip = lambda X, Y: np.trace(X @ Y.conj().T).real/2
C = np.array([[[ip(X@Y - Y@X, Z) for Z in gens] for Y in gens] for X in gens])      # [X,Y] = C[x,y,z] Z

def rep(name):
    fund = gens
    if name == "1": return [np.zeros((1, 1), complex)]*8
    if name == "8": return [C[a].T.astype(complex) for a in range(8)]
    I = np.eye(3)
    if name == "10":                                           # Sym^3 of the 3
        T = [np.kron(np.kron(g, I), I) + np.kron(np.kron(I, g), I) + np.kron(np.kron(I, I), g) for g in fund]
        P = sum(np.eye(27).reshape([3]*6).transpose([*p, 3, 4, 5]).reshape(27, 27) for p in it.permutations(range(3)))/6
    if name == "27":                                           # top part of 8 x 8, by the Casimir
        A = rep("8"); J = np.eye(8)
        T = [np.kron(a, J) + np.kron(J, a) for a in A]
        cas = -sum(t@t for t in T); w, v = np.linalg.eigh(cas)
        v = v[:, w > w.max() - 1e-6]; return [v.conj().T@t@v for t in T]
    w, v = np.linalg.eigh(P); v = v[:, w > .5]
    return [v.conj().T@t@v for t in T]

def null(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M); r = (s > tol*max(1, s[0] if len(s) else 1)).sum(); return vh[r:].conj().T

class Space:
    """K/L with K-invariant metric diag(A) on m (first six generators) and two-form w; G = *w. C: structure constants, rho: rep matrices."""
    def __init__(s, C, rho, A, w):
        s.A = np.array(A, float); q = s.A**-.5; s.nh = len(rho) - 6
        s.rho = np.array(rho); s.d = s.rho.shape[1]
        s.e = np.array([q[a]*s.rho[a] for a in range(6)])
        c = np.einsum('abc,a,b,c->abc', C[:6, :6, :6], q, q, 1/q)                    # orthonormal structure constants
        # Koszul for left-invariant fields: 2<nabla_a e_b, e_c> = c_abc - c_bca + c_cab
        s.G = .5*(c - np.einsum('bca->abc', c) + np.einsum('cab->abc', c))           # nabla_a e_b = G[a,b,c] e_c
        s.adH = C[6:, :6, :6]; s.c = c; s.ch = np.einsum('abi,a,b->abi', C[:6, :6, 6:], q, q)
        eps = np.zeros([6]*6)
        for p in it.permutations(range(6)): eps[p] = np.linalg.det(np.eye(6)[list(p)])
        J = np.array(w, float); s.w = J
        s.F = .5*np.einsum('mn,mnabcd->abcd', J, eps); s.L2 = 4/(np.sum(J**2)/2/6)
    def nab(s, T):                                                    # T[v, i1..ik, basis] -> [v, a, i1..ik, basis]
        k = T.ndim - 2
        out = np.einsum('avw,w...->va...', s.e, T)
        for i in range(k):                                                           # (nabla_a T)_{..b..} -= G[a,b,c] T_{..c..}
            t = np.tensordot(s.G, T, axes=(2, 1 + i)); t = np.moveaxis(t, 2, 0)      # [v,a,b,rest]
            out -= np.moveaxis(t, 2, 2 + i)
        return out
    def inv(s, proj):                                                                # H-invariants, proj = basis tensors [idx..., n]
        n = proj.shape[-1]; k = proj.ndim - 1; B = proj.reshape(-1, n); Bp = np.linalg.pinv(B); rows = []
        for h in range(s.nh):
            act = np.zeros_like(proj)
            for i in range(k): act -= np.moveaxis(np.tensordot(s.adH[h], proj, axes=(1, i)), 0, i)
            m = Bp@act.reshape(-1, n)
            rows.append(np.kron(s.rho[6+h], np.eye(n)) + np.kron(np.eye(s.d), m))
        N = null(np.vstack(rows)).reshape(s.d, n, -1)
        return np.einsum('vnb,...n->v...b', N, proj)
def sym():
    o = []
    for i in range(6):
        for j in range(i, 6): t = np.zeros((6, 6)); t[i, j] += 1; t[j, i] = t[i, j] = max(t[i, j], 1) if i == j else 2**-.5; o.append(t)
    return np.stack(o, -1)
def alt(k):
    o = []
    for c in it.combinations(range(6), k):
        t = np.zeros([6]*k)
        for p in it.permutations(range(k)): t[tuple(c[i] for i in p)] = np.linalg.det(np.eye(k)[list(p)]) if k else 1
        o.append(t)
    return np.stack(o, -1)

def planes(x):
    J = np.zeros((6, 6))
    for k in range(3): J[2*k, 2*k+1] = x[k]; J[2*k+1, 2*k] = -x[k]
    return J
def Flag(A, f, R): return Space(C, rep(R), np.repeat(np.array(A, float), 2), planes([f[k]/A[k] for k in range(3)]))
def spectrum(A, f, R, info=False): return modes(Flag(A, f, R), info)
def modes(s, info=False):
    F = s.F
    H, Ct = s.inv(sym()), s.inv(alt(3)); nh, nc = H.shape[-1], Ct.shape[-1]; N = nh + nc
    h = np.concatenate([H, np.zeros(H.shape[:-1] + (nc,))], -1); c = np.concatenate([np.zeros(Ct.shape[:-1] + (nh,)), Ct], -1)
    tr = np.einsum('vmmb->vb', h); d1 = np.eye(6)
    Dh = s.nab(h); DDh = s.nab(Dh); Dt = s.nab(tr); DDt = s.nab(Dt)
    Dc = s.nab(c)                                                                    # dc_{mnpq} = 4 nabla_[m c_npq]
    dc = Dc - np.moveaxis(Dc, 1, 2) + np.moveaxis(Dc, 1, 3) - np.moveaxis(Dc, 1, 4)
    FF = np.einsum('mpqr,npqr->mn', F, F); F2 = np.trace(FF)
    dcF = np.einsum('vmpqrb,npqr->vmnb', dc, F); dcF = dcF + np.swapaxes(dcF, 1, 2)
    dS = (dcF - 3*np.einsum('vklb,mkqr,nlqr->vmnb', h, F, F))/12
    dF2 = 2*np.einsum('vpqrsb,pqrs->vb', dc, F) - 4*np.einsum('vklb,kl->vb', h, FF)
    dS -= (F2*h + np.einsum('mn,vb->vmnb', d1, dF2))/144
    lap = np.einsum('vaamnb->vmnb', DDh)
    dd = np.einsum('vpmnpb->vmnb', DDh); dd = dd + np.swapaxes(dd, 1, 2)             # nabla^p nabla_m h_np + (m<->n)
    eh = -lap + dd + 2/3*DDt - 2*dS
    hF = sum(np.moveaxis(np.einsum('vmkb,k...->vm...b', h, np.moveaxis(F, i, 0)), 1, 1+i) for i in range(4))
    X = dc - np.einsum('vb,mnpq->vmnpqb', tr, F)/3 - hF
    ec = -np.einsum('vmmnpqb->vnpqb', s.nab(X))
    con1 = np.einsum('vmmnb->vnb', Dh) + Dt/3 - np.einsum('vpqrb,npqr->vnb', c, F)/6
    con2 = np.einsum('vmmnpb->vnpb', Dc)
    proj = lambda T, B: np.tensordot(B.conj(), T, axes=(range(B.ndim-1), range(B.ndim-1)))
    nrm = lambda B: np.diag(1/(abs(B)**2).sum(tuple(range(B.ndim-1))))
    M = np.vstack([nrm(H)@proj(eh, H), nrm(Ct)@proj(ec, Ct)])
    full = np.concatenate([eh.reshape(-1, N), ec.reshape(-1, N)]); back = np.concatenate([h.reshape(-1, N), c.reshape(-1, N)])@M
    unused = np.einsum('vmmb->vb', np.tensordot(np.concatenate([H, np.zeros(H.shape[:-1] + (nc,))], -1), M, axes=(-1, 0))) + np.einsum('vaab->vb', DDt) - (F2*tr/3 - dF2)/24   # external Einstein equation
    CC = np.vstack([con1.reshape(-1, N), con2.reshape(-1, N)]); K = null(CC)
    MK = K.conj().T@M@K; leak = abs(M@K - K@MK).max(); w = np.linalg.eigvals(MK)*s.L2
    norm = np.einsum('vmna,vmnb->ab', h.conj(), h) + np.einsum('va,vb->ab', tr.conj(), tr)/3 + np.einsum('vmnpa,vmnpb->ab', c.conj(), c)/3
    n2 = K.conj().T@norm@K; asym = abs(n2@MK - (n2@MK).conj().T).max()
    s.K = K
    if info:
        ks = null(con2.reshape(-1, N)[:, nh:]).shape[1]
        r1 = nh + ks - K.shape[1]
        print("   tensors %d, 3-forms %d, co-closed %d, constraint rank %d, modes %d; leak %.1e; asymmetry %.1e; operator closes %.1e; imag %.1e; min norm %.3f; unused external equation %.1e"
              % (nh, nc, ks, r1, K.shape[1], leak, asym, abs(full-back).max(), abs(w.imag).max(), np.linalg.eigvalsh(n2).min(), abs(unused@K).max()))
    return np.sort(w.real)

def ricci(s):
    G = s.G
    # R(a,b)c = nabla_a nabla_b c - nabla_b nabla_a c - nabla_[a,b] c, the part of [a,b] in L acts by ad
    Rm = np.einsum('bce,aed->abcd', G, G) - np.einsum('ace,bed->abcd', G, G) - np.einsum('abe,ecd->abcd', s.c, G) - np.einsum('abi,icd->abcd', s.ch, s.adH)
    return np.einsum('abca->bc', Rm)
def einstein_gap(s):
    return abs(ricci(s) - (np.eye(6)*np.sum(s.w**2)/6 - s.w@s.w.T/2)).max()          # Ric - S, S = |w|^2 g/3 - w^2/2

def fluxes(A):
    """Solve R_mn = S_mn for f1^2, f1f2, f2^2 using curvature computed from the connection."""
    s = Flag(A, (1., 1., -2.), "1"); Ric = ricci(s); ric = np.diag(Ric).real
    # S_mm for G = *(f.j) with x_k = (f_k/A_k)^2: (1/12)*6*(sum of x not in plane k) - (1/6) sum x = sum x/3 - x_k/2
    a = np.array(A, float); rows = []
    for k in range(3):
        x = np.array([[1/a[0]**2, 0, 0], [0, 0, 1/a[1]**2], [1/a[2]**2, 2/a[2]**2, 1/a[2]**2]])   # columns f1^2, f1f2, f2^2
        rows.append(x.sum(0)/3 - x[k]/2)
    v = np.linalg.solve(np.array(rows), ric[::2]); offd = abs(Ric - np.diag(ric)).max()
    X, Z, Y = v; sq = [X, Y, X+2*Z+Y]; k = int(np.argmax(sq)); r = sq[k]**.5
    f1, f2 = [(X/r, Z/r), (Z/r, Y/r), ((X+Z)/r, (Z+Y)/r)][k]          # divide by the largest flux, one may vanish
    return (f1, f2, -f1-f2), v[0]*v[2]-v[1]**2, offd, np.linalg.det(np.array(rows))

def shape(u):
    if np.isinf(u): return np.array([1, 1, 4.])/6
    e2 = (u*u-8*u+720)/4/(u*u+512); e3 = (u-26)*(u*u-88*u+2800)/54/(u-48)/(u*u+512)
    return np.sort(np.roots([1, -1, e2, -e3]).real)

if __name__ == "__main__":
    pts = [("K-E", 8.), ("end 1", 36-4*31**.5), ("end 2", 36+4*31**.5), ("p2", 59.2867), ("p1", 385.968), ("(4,4)", np.inf), ("random", 9.37), ("random", 12.2), ("random", 71.3), ("random", 1234.5), ("closest", 9.6002)]
    rho1 = {"K-E8.0": -17107200, "random9.37": -14361443, "random12.2": -12114896, "random71.3": -1.0289877e10, "random1234.5": -6.5685182e9}   # from referee-1-proof.py
    for n, u in pts:
        A = shape(u)
        f, res, off, det = fluxes(A)
        lam8 = spectrum(A, f, "8", info=True)
        best = min((abs(np.prod(np.delete(1 + lam8/4, t))/rho1[n + str(u)] - 1), t) for t in it.combinations(range(15), 3)) if n + str(u) in rho1 else None
        if best: print("   dropping modes", lam8[list(best[1])], "gives the paper's rho_1 to relative accuracy %.0e" % best[0])
        print("%-8s u=%-8s A/A1=%s Sigma residual %.1e, det of flux system %.3f\n   8: %s" % (n, u, A/A[0], res, det, lam8))
        if n in ("K-E", "end 1", "end 2", "p1", "p2", "(4,4)"):
            print("   1:", spectrum(A, f, "1")[:5], " 10:", spectrum(A, f, "10")[:2], " 27:", spectrum(A, f, "27")[:2])
