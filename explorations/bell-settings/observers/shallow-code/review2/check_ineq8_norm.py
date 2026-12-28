"""Sharper test of (8): the best constant lies between n8/sqrt2 and n8, where
n8 = max over unit xi of || (Jbar_xi - X_xi) (A+B)^{-1} ||, A=(nu+1), B=j^{-1/2}(nu+1)^{3/2}.
Truncation: columns restricted to levels < L-1 so that q's act exactly."""
import numpy as np
from check_ineq8 import ops
rng = np.random.default_rng(2)
for j in [5, 20, 50, 100, 200]:   # larger j: see check_ineq8_sparse.py
    L = int(4*j) + 60
    nu, q1, q2, Ju, J1, J2 = ops(j, L)
    W = 1.0/((nu+1) + (nu+1)**1.5/np.sqrt(j))
    best = 0
    dirs = [np.array([1,0,0.]), np.array([0,1,0.]), np.array([0,0,1.])] + [v/np.linalg.norm(v) for v in rng.normal(size=(20,3))]
    for xi in dirs:
        D = xi[0]*(Ju - j*np.eye(L)) + xi[1]*(J1-q1) + xi[2]*(J2-q2)
        M = (D*W[None,:])[:, :L-1]
        best = max(best, np.linalg.norm(M, 2))
    print(f"j={j}: n8 = {best:.3f}")
