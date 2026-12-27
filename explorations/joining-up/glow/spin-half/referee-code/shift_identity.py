import numpy as np, sys
from kicks import *
rng = np.random.default_rng(5)
def kick(M):
    while 1:
        p1 = np.r_[rng.normal() * M, rng.normal(size=3) * M]; p2 = np.array([M, 0, 0, 0]) - p1
        if dot(p1, p1) < -.05 and dot(p2, p2) < -.05: return p1, p2
print("1. Coordinate-shift identity: X(shift xi, h2) + T(P).L_xi h2 = 0 on shell (relative error)")
for name, mat in [('Dirac', Dirac(1.)), ('light', Vector(0.)), ('Proca', Vector(1.))]:
    for leg in (1, 2):
        M = 3.1; p1, p2 = kick(M); n = rng.normal(size=(1, 3)); n /= np.linalg.norm(n)
        xi = rng.normal(size=4); h = rng.normal(size=(4, 4)); h = h + h.T
        pa, pb = (p1, p2) if leg == 1 else (p2, p1)
        ga = shift(pa, xi)[None]
        def tot(**k):
            return (amp(mat, n, M, pa, pb, ga, h[None], **k))[0, :, :, 0, 0]
        E = M/2; kk = np.sqrt(E*E - mat.m**2); q = np.r_[E, kk*n[0]]; qp = np.r_[E, -kk*n[0]]
        T = mat.out1(q) @ mat.S1(lie(pa, xi, pb, h)[None], q, -qp)[0] @ mat.in2(qp)
        X = tot()
        s = f"  {name} leg {leg}: {abs(X + T).max()/abs(X).max():.1e}"
        if name == 'Dirac': Y = tot(spin=False); s += f"   no spin connection: {abs(Y+T).max()/abs(X).max():.2f}"
        print(s)
