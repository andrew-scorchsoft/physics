"""Referee checks for C3 (one-stuff, route C). Single thread, a few seconds.
1 finite S_rel, infinite Delta<K>: infinite product of identical qubits (Powers type III factor)
2 displaced thermal mode mixed with the thermal state: Donald, the o(eps) limit, and the e^{-S_rel} window
3 the displaced thermal state is not dominated by the thermal state (so no two-sided variation)
4 number-truncated displaced states are dominated and approach it
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, mpmath as mp
from scipy.linalg import expm, eigh

print("1. qubits, first at p, then at p+d_n, d_n = 0.1/n")
p = 0.25; k = np.log((1-p)/p)
for N in (10**2, 10**4, 10**6):
    n = np.arange(1, N+1); q = p + 0.1/n
    S = np.sum(q*np.log(q/p) + (1-q)*np.log((1-q)/(1-p))); K = np.sum((q-p)*k)
    print(f"   N={N:8d}  S_rel={S:.5f}  Delta<K>={K:.4f}")

bw, D = 1.0, 60                       # beta*omega, cutoff
def rel(a, lb):                       # S(a||b) given log b
    w, v = eigh(a); w = w[w > 1e-300]
    return float(np.sum(w*np.log(w)) - np.trace(a@lb).real)
n = np.arange(D); r0 = np.exp(-bw*n); r0 /= r0.sum(); R0 = np.diag(r0); L0 = np.diag(np.log(r0))
a = np.diag(np.sqrt(n[1:]), 1)
def disp(al, pad=60):
    M = D + pad; A = np.diag(np.sqrt(np.arange(1, M)), 1)
    U = expm(al*(A.T - A)); m = np.exp(-bw*np.arange(M)); m /= m.sum()
    X = (U*m)@U.T; X = X[:D, :D]; return X/np.trace(X)
def ent(x):
    w = eigh(x, eigvals_only=True); w = w[w > 1e-300]; return float(-np.sum(w*np.log(w)))

print("2. displaced thermal mode, K = beta*omega*n. Ratio (Delta S of mixture)/(eps Delta<K>)")
for al in (1.0, 2.0, 3.0):
    R = disp(al); dK = bw*np.trace((R-R0)@np.diag(n)).real; Srel = rel(R, L0)
    print(f"   Delta<K>={dK:.4f}  S_rel={Srel:.4f}  Delta S={ent(R)-ent(R0):+.1e}  e^-S={np.exp(-Srel):.1e}")
    for e in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
        M = (1-e)*R0 + e*R; s = rel(M, L0)
        low = Srel - np.log(1/e) - 1
        print(f"     eps={e:.0e}  ratio={1-s/(e*dK):.4f}  S(mix||vac)/eps={s/e:.4f}  bound>={low:.3f}")

print("3/4. largest eigenvalue of r0^-1/2 R r0^-1/2 on n<N, and energy of truncated state (alpha=1)")
R = disp(1.0); dK = bw*np.trace((R-R0)@np.diag(n)).real
for N in (5, 10, 20, 30, 40):
    X = R[:N, :N]/np.sqrt(np.outer(r0[:N], r0[:N])); T = R[:N, :N]/np.trace(R[:N, :N])
    print(f"   N={N:3d}  lambda_max={eigh(X, eigvals_only=True)[-1]:.3e}  Delta<K>_trunc={bw*(np.trace(T@np.diag(n[:N]))-np.sum(r0*n)):.6f} (full {dK:.6f})")
