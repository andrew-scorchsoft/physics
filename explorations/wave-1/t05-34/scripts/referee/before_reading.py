"""Referee's own checks for T05-34, written before opening PROOF.md.

A. Most general Poincare-invariant sesquilinear form on conserved symmetric
   tensors at fixed p (solved as a linear algebra problem, not assumed),
   and its signature for spacelike, timelike and null p.
B. A physical witness: two mass-distribution branches against two spin branches.
C. Does an exactly massless scalar response survive joint positivity at the cone?
"""
import itertools, numpy as np, sympy as sp

eta = np.diag([1., -1., -1., -1.])

def gens():
    out = []
    for a, b in itertools.combinations(range(4), 2):
        M = np.zeros((4, 4)); M[a, b] = 1.; M[b, a] = -1.
        out.append(M @ eta)            # M^mu_nu, preserves eta
    return out

def null(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A); r = int((s > tol * max(1, s[0])).sum())
    return vh[r:].T

def analyse(p, name):
    p = np.array(p, float); pl = eta @ p
    G = np.array([(g @ p) for g in gens()]).T      # little algebra: combos killing p
    little = [sum(c * g for c, g in zip(v, gens())) for v in null(G).T]
    # Conserved symmetric upper tensors T^{mu nu} p_nu = 0
    S = []
    for a in range(4):
        for b in range(a, 4):
            E = np.zeros((4, 4)); E[a, b] = E[b, a] = 1; S.append(E)
    B = null(np.array([(E @ pl) for E in S]).T)
    T = [sum(c * E for c, E in zip(v, S)) for v in B.T]
    n = len(T); M = np.array([t.ravel() for t in T]).T
    act = [np.linalg.lstsq(M, np.array([(L @ t + t @ L.T).ravel() for t in T]).T, rcond=None)[0] for L in little]
    # complex Hermitian = real symmetric + i real antisymmetric; solve both
    res = {}
    for kind in ("sym", "anti"):
        basis = []
        for a in range(n):
            for b in range(a if kind == "sym" else a + 1, n):
                E = np.zeros((n, n)); E[a, b] = 1; E[b, a] = 1 if kind == "sym" else -1; basis.append(E)
        A = np.array([np.concatenate([(X.T @ E + E @ X).ravel() for X in act]) for E in basis]).T
        sol = null(A); res[kind] = [sum(c * E for c, E in zip(v, basis)) for v in sol.T]
    print(f"{name}: conserved dim {n}, invariant forms sym {len(res['sym'])}, antisym {len(res['anti'])}")
    q2 = np.array([[np.trace(eta @ s @ eta @ t) for t in T] for s in T])
    tr = np.array([np.trace(eta @ t) for t in T]); q0 = np.outer(tr, tr)
    span = np.array([m.ravel() for m in res['sym']])
    for m in (q2, q0):
        assert np.linalg.matrix_rank(np.vstack([span, m.ravel()]), 1e-8) == len(span)
    # scan all invariant symmetric forms a*q2 + b*q0 for positivity
    good = []
    for th in np.linspace(0, 2 * np.pi, 7201)[:-1]:
        a, b = np.cos(th), np.sin(th)
        w = np.linalg.eigvalsh(a * q2 + b * q0)
        if w[0] > -1e-9: good.append(round(np.degrees(th), 2))
    print("   angles (a,b) giving a positive form:", (min(good), max(good), len(good)) if good else None)

analyse([0, 0, 0, 1], "spacelike")
analyse([1, 0, 0, 0], "timelike ")
analyse([1, 0, 0, 1], "null     ")

print("B. witness at static p=(0,0,0,k): form Q = T.T* - |tr T|^2/3")
Q = lambda T: np.trace(eta @ T @ eta @ T) - np.trace(eta @ T) ** 2 / 3
m = np.zeros((4, 4)); m[0, 0] = 1
s = np.zeros((4, 4)); s[0, 1] = s[1, 0] = 1
print("   different mass distributions:", Q(m), "  same density, different spin:", Q(s))

print("C. |G| for an exactly massless G=1/s near the cone, must be locally integrable")
e = sp.symbols('e', positive=True); x = sp.symbols('x', positive=True)
print("   int_e^1 ds/s =", sp.integrate(1 / x, (x, e, 1)), " -> diverges as e->0")
print("   int_e^1 ds/(s (1-log s)^2) ->", sp.limit(1 - 1 / (1 - sp.log(e)), e, 0), " converges (softened)")
