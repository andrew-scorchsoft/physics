"""Check inequality (8) of SHALLOW.md, Proposition T, step T3, on all of Fock space.

Spin j, basis |j,m>_u -> |nu=j-m>.  Jbar_xi = S J_xi S^dagger (zero on levels nu>2j).
X_xi = xi_u * j + xi_1 q1 + xi_2 q2, q1 = sqrt(j) x, q2 = sqrt(j) p, [x,p]=i.
Claim: ||(Jbar - X) phi|| <= C ||(nu+1) phi|| + C ||j^{-1/2} (nu+1)^{3/2} phi||  for every phi.
We report the largest ratio LHS / (||(nu+1)phi|| + ||j^{-1/2}(nu+1)^{3/2}phi||)
over basis vectors, random vectors, and random unit xi.  A ratio bounded in j supports (8).
"""
import numpy as np

rng = np.random.default_rng(1)

def ops(j, L):
    # Fock space levels 0..L-1
    nu = np.arange(L)
    a = np.diag(np.sqrt(nu[1:]), 1)          # a|nu> = sqrt(nu)|nu-1>
    ad = a.T
    x = (a + ad) / np.sqrt(2)
    p = (a - ad) / (1j * np.sqrt(2))
    q1, q2 = np.sqrt(j) * x, np.sqrt(j) * p
    # spin operators on levels nu<=2j
    d = int(round(2 * j)) + 1
    Jbar = {}
    m = j - np.arange(d)
    Jp = np.zeros((d, d))
    for k in range(1, d):  # J+ |m> = sqrt((j-m)(j+m+1)) |m+1>, m=j-k -> level k-1
        mm = j - k
        Jp[k - 1, k] = np.sqrt((j - mm) * (j + mm + 1))
    Ju = np.diag(m)
    J1 = (Jp + Jp.T) / 2
    J2 = (Jp - Jp.T) / (2j)
    def emb(M):
        Z = np.zeros((L, L), complex)
        Z[:d, :d] = M
        return Z
    return nu, q1, q2, emb(Ju), emb(J1), emb(J2)

def worst(j, trials=300):
    L = int(4 * j) + 60
    nu, q1, q2, Ju, J1, J2 = ops(j, L)
    keep = L - 2  # vectors supported below the top level so q's act exactly
    best = 0.0
    for t in range(trials):
        xi = rng.normal(size=3); xi /= np.linalg.norm(xi)
        D = xi[0] * (Ju - j * np.eye(L)) + xi[1] * (J1 - q1) + xi[2] * (J2 - q2)
        if t < keep:
            phi = np.zeros(L, complex); phi[t % keep] = 1
        else:
            phi = np.zeros(L, complex)
            k = rng.integers(1, keep)
            phi[:k] = rng.normal(size=k) + 1j * rng.normal(size=k)
            phi /= np.linalg.norm(phi)
        lhs = np.linalg.norm(D @ phi)
        rhs = np.linalg.norm((nu + 1) * phi) + np.linalg.norm((nu + 1) ** 1.5 * phi) / np.sqrt(j)
        best = max(best, lhs / rhs)
    return best

for j in [2, 5, 10.5, 20, 50, 100]:
    print(f"j={j:6}: max ratio LHS/RHS = {worst(j):.3f}")
