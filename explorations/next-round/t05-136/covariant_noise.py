"""Which noise can look the same to every observer AND be a genuine (non-negative) noise?
At a spacelike k = (0,0,0,1), the boosts and rotations that keep k fixed are SO(1,2), acting on (t,x,y).
A noise kernel at that k must be a non-negative matrix that SO(1,2) leaves alone. Find them all by linear algebra:
 (a) a vector field such as light's, tested on conserved currents j_t, j_x, j_y
 (b) a metric field, tested on conserved stresses T_ab with a, b in (t,x,y)."""
import numpy as np, itertools
eta = np.diag([1., -1, -1])
gens = [np.array(m, float) for m in ([[0,1,0],[1,0,0],[0,0,0]], [[0,0,1],[0,0,0],[1,0,0]], [[0,0,0],[0,0,-1],[0,1,0]])]
def invariant_forms(G):                      # symmetric N with G^T N + N G = 0 for every generator
    n = G[0].shape[0]; idx = [(i, j) for i in range(n) for j in range(i, n)]; rows = []
    B = []
    for i, j in idx:
        S = np.zeros((n, n)); S[i, j] = S[j, i] = 1; B.append(S)
    A = np.array([np.concatenate([(g.T @ S + S @ g).ravel() for g in G]) for S in B]).T
    u, s, vt = np.linalg.svd(A); null = vt[np.sum(s > 1e-10):]
    return [sum(c * S for c, S in zip(v, B)) for v in null]
print("(a) vector:"); F = invariant_forms(gens)
for f in F: print("   number of forms:", len(F), " signs:", np.sign(np.round(np.linalg.eigvalsh(f), 9)))
pairs = [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def rep(g):                                  # action on T^{ab}: dT = g T + T g^T
    R = np.zeros((6, 6))
    for c, (a, b) in enumerate(pairs):
        T = np.zeros((3, 3)); T[a, b] = T[b, a] = 1; d = g @ T + T @ g.T
        for r, (i, j) in enumerate(pairs): R[r, c] = d[i, j]
    return R
G6 = [rep(g) for g in gens]; F = invariant_forms(G6); print("(b) metric: number of invariant forms:", len(F))
vec = lambda T: np.array([T[a, b] for a, b in pairs])
tr = np.array([1., -1, -1, 0, 0, 0]); trtr = np.outer(tr, tr)
TT = np.diag([1., 1, 1, -2, -2, 2])          # T_ab T^ab
print("   both are combinations of (trace)^2 and T_ab T^ab:",
      all(np.linalg.lstsq(np.c_[trtr.ravel(), TT.ravel()], f.ravel(), rcond=None)[1].sum() < 1e-18 for f in F))
ok = [(float(round(a, 3)), float(round(b, 3))) for a, b in ((np.cos(t), np.sin(t)) for t in np.linspace(0, 2*np.pi, 721)[:-1])
      if np.linalg.eigvalsh(a*trtr + b*TT).min() > -1e-9]
print("   directions a*(trace)^2 + b*T_ab T^ab that are non-negative (a,b):", ok)
# What does trace noise do to slow masses, spinning masses and light? Exchange = T.T' - (1/2) tr T tr T' (general relativity).
def T(tt=0, xx=0, yy=0, tx=0, ty=0, xy=0): return np.array([tt, xx, yy, tx, ty, xy], float)
exch = lambda a, b: a @ TT @ b - .5 * (a @ tr) * (b @ tr)
S = {"mass at rest (difference of two places)": T(tt=1), "body spun one way or the other": T(tx=1), "light moving along x": T(1, 1, 0, 1)}
print("source pair -> static pull, sqrt(noise_A noise_B) for unit trace noise")
for (n1, a), (n2, b) in itertools.combinations_with_replacement(S.items(), 2):
    print(f"   {n1} + {n2}: pull {exch(a,b):+.2f}, noise {abs(a@tr)*abs(b@tr):.2f}")
