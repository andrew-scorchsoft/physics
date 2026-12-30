"""D269 breaker. What the 4D equal-step symmetry does and doesn't forbid.
(1) hypercubic-invariant two-derivative quadratic forms, versus SO(4)-invariant ones, by spin;
(2) smallest dimension of a rotation-breaking hypercubic singlet allowed by CFT unitarity bounds."""
import numpy as np, itertools
np.set_printoptions(linewidth=150)
G = []
for p in itertools.permutations(range(4)):
    for s in itertools.product((1, -1), repeat=4):
        g = np.zeros((4, 4)); g[range(4), p] = s; G.append(g)
G = np.array(G); rng = np.random.default_rng(1)
def so4(n):
    Q = []
    for _ in range(n):
        q, r = np.linalg.qr(rng.normal(size=(4, 4))); q = q*np.sign(np.diag(r)); Q.append(q)
    return np.array(Q)
sym = [(a, b) for a in range(4) for b in range(a, 4)]
def basis_sym():
    B = np.zeros((10, 16))
    for i, (a, b) in enumerate(sym):
        m = np.zeros((4, 4)); m[a, b] = m[b, a] = 1; B[i] = (m/np.linalg.norm(m)).ravel()
    return B
S = basis_sym()
Rep = {"scalar": lambda g: np.eye(1), "vector (no gauge rule)": lambda g: g,
       "spin 2, h_mn (no gauge rule)": lambda g: S @ np.kron(g, g) @ S.T}
def quad_forms(rep, gens):
    """symmetric K[(field,field),(deriv,deriv)] fixed by gens"""
    n = rep(np.eye(4)).shape[0]; iu = [(a, b) for a in range(n) for b in range(a, n)]
    B = np.zeros((len(iu), n*n))
    for i, (a, b) in enumerate(iu):
        m = np.zeros((n, n)); m[a, b] = m[b, a] = 1; B[i] = (m/np.linalg.norm(m)).ravel()
    A = 0
    for g in gens:
        f = B @ np.kron(rep(g), rep(g)) @ B.T; d = S @ np.kron(g, g) @ S.T
        M = np.kron(f, d) - np.eye(len(iu)*10); A = A + M.T @ M
    w, v = np.linalg.eigh(A); null = v[:, w < 1e-8]
    return null, B
gens = [G[i] for i in rng.choice(len(G), 7)]
cont = list(so4(5))
for name, rep in Rep.items():
    nh, B = quad_forms(rep, gens); nc, _ = quad_forms(rep, cont)
    print(f"{name:32s} hypercubic {nh.shape[1]}  full rotation {nc.shape[1]}")
    if name.startswith("vector") or name.startswith("spin"):
        # impose invariance under A->A+p x, or h->h+p x+x p: K(q)_{field,field} * gauge(q) = 0
        for lab, null in (("hypercubic", nh), ("full", nc)):
            rows = []
            for _ in range(12):
                q = rng.normal(size=4); qq = S @ np.outer(q, q).ravel()
                n = rep(np.eye(4)).shape[0]
                if n == 4: gv = q[:, None]
                else:
                    gv = np.stack([S @ (np.outer(q, e)+np.outer(e, q)).ravel() for e in np.eye(4)], 1)
                cols = [ (((null[:, j].reshape(len(B), 10) @ qq) @ B).reshape(n, n) @ gv).ravel() for j in range(null.shape[1])]
                rows.append(np.stack(cols, 1))
            R = np.concatenate(rows); sv = np.linalg.svd(R, compute_uv=False)
            print(f"      with gauge rule, {lab}: {int((sv < 1e-9*sv[0]).sum())}")
# Part 2: characters. Double cover: SO(4) angles (t1,t2) -> SU(2)xSU(2) angles t1+t2, t1-t2
def ang(g):
    # angles only up to orientation; fix with self-dual/anti-self-dual action traces
    L = [np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,s],[0,0,-s,0]], float) for s in (1,-1)]
    L2 = [np.array([[0,0,1,0],[0,0,0,-s],[-1,0,0,0],[0,s,0,0]], float) for s in (1,-1)]
    L3 = [np.array([[0,0,0,1],[0,0,s,0],[0,-s,0,0],[-1,0,0,0]], float) for s in (1,-1)]
    out = []
    for i in (0, 1):
        t = sum(np.sum(X*(g @ X @ g.T))/4 for X in (L[i], L2[i], L3[i]))
        out.append(np.arccos(np.clip((t-1)/2, -1, 1)))
    return out
R = [g for g in G if np.linalg.det(g) > 0]; A = np.array([ang(g) for g in R])
chi = lambda j, t: 1+2*sum(np.cos(m*t) for m in range(1, j+1))
res = []
for j1 in range(0, 7):
    for j2 in range(0, j1+1):
        n = np.mean(chi(j1, A[:, 0])*chi(j2, A[:, 1]))
        if n > 0.5 and (j1, j2) != (0, 0):
            res.append(((j1+j2+2) if j2 else j1+1, (j1, j2), round(n)))
print("group order", len(R), "; lowest-dimension rotation-breaking singlets (bound, (j1,j2), count):", sorted(res)[:5])
